#include "pip/engine/polygon_join.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string>
#include <thread>

#include "pip/core/parallel.hpp"
#include "pip/dggs/h3_encoder.hpp"

namespace pip {
namespace {

double now_s() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

// Miền hợp lệ của điểm truy vấn; NaN cho false ở mọi phép so sánh nên cũng bị loại.
inline bool valid_lonlat(double x, double y) { return x >= -180.0 && x <= 180.0 && y >= -90.0 && y <= 90.0; }

void validate(const Polygon& p, std::size_t i) {
  const std::string who = "đa giác " + std::to_string(i) + ": ";
  if (p.rings.empty()) throw std::invalid_argument(who + "không có vòng nào");
  for (const auto& r : p.rings) {
    if (r.size() < 3) throw std::invalid_argument(who + "mỗi vòng cần ít nhất 3 đỉnh");
    for (const Point& q : r)
      if (!valid_lonlat(q.x, q.y)) throw std::invalid_argument(who + "đỉnh NaN hoặc ngoài miền lon [-180, 180] × lat [-90, 90]");
  }
}

}  // namespace

PolygonJoin::PolygonJoin(std::vector<Polygon> polygons, int res, const Options& opt) : res_(res), opt_(opt) {
  if (res < 0 || res > 15) throw std::invalid_argument("res phải trong [0, 15]");
  if (!(opt_.grid_deg > 0.0)) throw std::invalid_argument("grid_deg phải > 0");
  if (opt_.chunk == 0) opt_.chunk = std::size_t{1} << 13;
  if (opt_.chunk > std::numeric_limits<std::uint32_t>::max()) opt_.chunk = std::numeric_limits<std::uint32_t>::max();
  if (polygons.size() > static_cast<std::size_t>(std::numeric_limits<std::int32_t>::max()))
    throw std::invalid_argument("quá nhiều đa giác (tối đa 2^31 - 1)");
  polys_.reserve(polygons.size());
  for (std::size_t i = 0; i < polygons.size(); ++i) {
    validate(polygons[i], i);
    polys_.push_back(std::make_unique<Polygon>(std::move(polygons[i])));
    boxes_.push_back(polys_.back()->bbox());
  }

  TriStateOptions to;
  to.layout = opt_.layout;
  to.fast.simd = opt_.simd;
  to.fast.stage1 = opt_.stage1;
  to.store.simd = opt_.simd;
  to.store.stage1 = opt_.stage1 != Stage1Mode::Off;
  to.succinct.simd = opt_.simd;
  to.succinct.stage1 = opt_.stage1 != Stage1Mode::Off;

  // Các đa giác độc lập: dựng song song bằng hàng đợi chỉ số nguyên tử (bộ dựng không có trạng thái toàn cục khả biến).
  idx_.resize(polys_.size());
  const unsigned hw = std::max(1U, std::thread::hardware_concurrency());
  const unsigned want = opt_.build_threads != 0 ? opt_.build_threads : hw;
  const unsigned nt = static_cast<unsigned>(std::max<std::size_t>(1, std::min<std::size_t>(want, polys_.size())));
  std::atomic<std::size_t> next{0};
  std::vector<std::exception_ptr> errs(nt);
  auto worker = [&](unsigned w) {
    try {
      for (std::size_t i; (i = next.fetch_add(1)) < polys_.size();)
        idx_[i] = std::make_unique<TriStateIndex>(TriStateIndex::build(*polys_[i], res_, to));
    } catch (...) {
      errs[w] = std::current_exception();
      next = polys_.size();  // dừng các luồng còn lại sớm
    }
  };
  const double t0 = now_s();
  if (nt <= 1) {
    worker(0);
  } else {
    std::vector<std::thread> th;
    th.reserve(nt);
    for (unsigned w = 0; w < nt; ++w) th.emplace_back(worker, w);
    for (auto& t : th) t.join();
  }
  build_seconds_ = now_s() - t0;
  for (const auto& e : errs)
    if (e) std::rethrow_exception(e);

  enc_ = std::make_unique<H3VecEncoder>(res_);
  juh_.resize(polys_.size());
  build_grid();
}

void PolygonJoin::build_grid() {
  const double g = opt_.grid_deg;
  nx_ = static_cast<std::size_t>(std::ceil(360.0 / g));
  ny_ = static_cast<std::size_t>(std::ceil(180.0 / g));
  auto cx = [&](double x) { return std::min(nx_ - 1, static_cast<std::size_t>(std::max(0.0, std::floor((x + 180.0) / g)))); };
  auto cy = [&](double y) { return std::min(ny_ - 1, static_cast<std::size_t>(std::max(0.0, std::floor((y + 90.0) / g)))); };
  std::vector<std::uint32_t> cnt(nx_ * ny_ + 1, 0);
  for (const BBox& b : boxes_)
    for (std::size_t iy = cy(b.ymin); iy <= cy(b.ymax); ++iy)
      for (std::size_t ix = cx(b.xmin); ix <= cx(b.xmax); ++ix) ++cnt[iy * nx_ + ix + 1];
  for (std::size_t k = 1; k < cnt.size(); ++k) cnt[k] += cnt[k - 1];
  grid_start_ = cnt;
  grid_polys_.assign(grid_start_.back(), 0);
  for (std::size_t p = 0; p < boxes_.size(); ++p) {
    const BBox& b = boxes_[p];
    for (std::size_t iy = cy(b.ymin); iy <= cy(b.ymax); ++iy)
      for (std::size_t ix = cx(b.xmin); ix <= cx(b.xmax); ++ix) grid_polys_[cnt[iy * nx_ + ix]++] = static_cast<std::int32_t>(p);
  }
}

std::size_t PolygonJoin::bucket_of(double lon, double lat) const {
  const double g = opt_.grid_deg;
  const std::size_t ix = std::min(nx_ - 1, static_cast<std::size_t>((lon + 180.0) / g));
  const std::size_t iy = std::min(ny_ - 1, static_cast<std::size_t>((lat + 90.0) / g));
  return iy * nx_ + ix;
}

std::size_t PolygonJoin::memory_bytes() const {
  std::size_t b = grid_start_.size() * sizeof(std::uint32_t) + grid_polys_.size() * sizeof(std::int32_t) + boxes_.size() * sizeof(BBox);
  for (const auto& i : idx_) b += i->memory_report().total();
  return b;
}

// Bộ đệm làm việc của MỘT luồng trong join, dùng lại qua các khúc (cấp phát một lần cho mỗi lời gọi).
struct PolygonJoin::Scratch {
  std::vector<std::vector<std::uint32_t>> cand;  // ứng viên của từng đa giác (chỉ số trong khúc)
  std::vector<std::int32_t> touched;             // đa giác có ứng viên trong khúc, theo thứ tự chạm đầu tiên
  std::vector<std::uint32_t> enc_list;           // điểm có >= 1 ứng viên (cần mã hóa)
  std::vector<double> elon, elat, glon, glat, slon, slat;
  std::vector<CellId> ecell, cell_of, gcell, scell;
  std::vector<std::uint8_t> gout, sout;
  std::vector<QueryPath> spath;
};

void PolygonJoin::init_scratch(Scratch& s, std::size_t chunk) const {
  s.cand.resize(polys_.size());
  s.cell_of.resize(chunk);
  s.touched.reserve(polys_.size());
}

void PolygonJoin::join(const double* lon, const double* lat, std::size_t n, Pairs& out, JoinMetrics* metrics,
                       std::optional<unsigned> threads, const CellId* cells) const {
  JoinMetrics m;
  m.calls = 1;
  m.points = n;
  const double t_start = now_s();
  const std::size_t C = std::min(opt_.chunk, std::max<std::size_t>(n, 1));
  const std::size_t K = n == 0 ? 0 : (n - 1) / C + 1;  // số khúc
  const unsigned T =
      static_cast<unsigned>(std::min<std::size_t>(resolve_threads(threads.value_or(opt_.query_threads)), std::max<std::size_t>(K, 1)));
  if (T <= 1) {
    Scratch s;
    init_scratch(s, C);
    for (std::size_t b = 0; b < n; b += C) join_chunk(lon, lat, cells, b, std::min(n, b + C) - b, s, out, m);
  } else {
    // Mỗi khúc ghi vào phần riêng của nó; ghép theo thứ tự khúc => đầu ra giống hệt bản một luồng.
    std::vector<Pairs> parts(K);
    std::vector<Scratch> ws(T);
    std::vector<JoinMetrics> wm(T);
    parallel_chunks(n, C, T, [&](unsigned w, std::size_t a, std::size_t e) {
      if (ws[w].cell_of.size() < C) init_scratch(ws[w], C);
      join_chunk(lon, lat, cells, a, e - a, ws[w], parts[a / C], wm[w]);
    });
    std::size_t total = 0;
    for (const Pairs& q : parts) total += q.point.size();
    out.point.reserve(out.point.size() + total);
    out.poly.reserve(out.poly.size() + total);
    for (const Pairs& q : parts) {
      out.point.insert(out.point.end(), q.point.begin(), q.point.end());
      out.poly.insert(out.poly.end(), q.poly.begin(), q.poly.end());
    }
    for (const JoinMetrics& x : wm) m.merge(x);  // các trường seconds_* thành tổng thời gian của các luồng
  }
  m.seconds_total = now_s() - t_start;
  if (metrics != nullptr) metrics->merge(m);
}

void PolygonJoin::join_chunk(const double* lon, const double* lat, const CellId* pre, std::size_t b, std::size_t mc, Scratch& s,
                             Pairs& out, JoinMetrics& m) const {
  const unsigned every = opt_.stats_sample_every;
  const double t0 = now_s();
  s.touched.clear();
  s.enc_list.clear();
  for (std::size_t i = 0; i < mc; ++i) {
    const double x = lon[b + i], y = lat[b + i];
    if (!valid_lonlat(x, y)) {
      ++m.points_invalid;
      continue;
    }
    const std::size_t k = bucket_of(x, y);
    bool any = false;
    for (std::uint32_t j = grid_start_[k]; j < grid_start_[k + 1]; ++j) {
      const std::int32_t p = grid_polys_[j];
      if (!boxes_[static_cast<std::size_t>(p)].contains({x, y})) continue;
      auto& cl = s.cand[static_cast<std::size_t>(p)];
      if (cl.empty()) s.touched.push_back(p);
      cl.push_back(static_cast<std::uint32_t>(i));
      any = true;
    }
    if (any) s.enc_list.push_back(static_cast<std::uint32_t>(i));
  }
  const double t1 = now_s();
  m.seconds_filter += t1 - t0;

  // Mã hóa H3 một lần cho mỗi điểm cần (gom liên tục để encoder vector chạy đủ lane); có `pre` (mã sẵn) thì chỉ chép ra.
  const std::size_t ne = s.enc_list.size();
  if (pre != nullptr) {
    for (std::size_t k = 0; k < ne; ++k) s.cell_of[s.enc_list[k]] = pre[b + s.enc_list[k]];
  }
  s.elon.resize(ne);
  s.elat.resize(ne);
  s.ecell.resize(ne);
  for (std::size_t k = 0; k < ne; ++k) {
    s.elon[k] = lon[b + s.enc_list[k]];
    s.elat[k] = lat[b + s.enc_list[k]];
  }
  EncodeStats es;
  if (pre == nullptr) {
    if (ne != 0) enc_->encode(s.elon.data(), s.elat.data(), ne, s.ecell.data(), &es);
    for (std::size_t k = 0; k < ne; ++k) s.cell_of[s.enc_list[k]] = s.ecell[k];
    m.encoded += ne;
    m.encode_fallback += es.fb_total;
  }
  const double t2 = now_s();
  m.seconds_encode += t2 - t1;

  double t_sample = 0.0;
  for (const std::int32_t p : s.touched) {
    auto& cl = s.cand[static_cast<std::size_t>(p)];
    const std::size_t q = cl.size();
    s.glon.resize(q);
    s.glat.resize(q);
    s.gcell.resize(q);
    s.gout.resize(q);
    for (std::size_t k = 0; k < q; ++k) {
      s.glon[k] = lon[b + cl[k]];
      s.glat[k] = lat[b + cl[k]];
      s.gcell[k] = s.cell_of[cl[k]];
    }
    const TriStateIndex& idx = *idx_[static_cast<std::size_t>(p)];
    idx.contains_batch_cells(s.glon.data(), s.glat.data(), s.gcell.data(), q, s.gout.data());
    for (std::size_t k = 0; k < q; ++k)
      if (s.gout[k] != 0) {
        out.point.push_back(static_cast<std::int64_t>(b + cl[k]));
        out.poly.push_back(p);
        ++m.pairs;
      }
    m.candidates += q;
    if (every != 0) {  // mẫu 1/every chạy lại qua đường có QueryPath: thống kê Stage 1 / fallback và tự kiểm tra kết quả
      const double s0 = now_s();
      const std::size_t ns = (q + every - 1) / every;
      s.slon.resize(ns);
      s.slat.resize(ns);
      s.scell.resize(ns);
      s.sout.resize(ns);
      s.spath.resize(ns);
      for (std::size_t j = 0, k = 0; j < ns; ++j, k += every) {
        s.slon[j] = s.glon[k];
        s.slat[j] = s.glat[k];
        s.scell[j] = s.gcell[k];
      }
      idx.contains_batch_cells(s.slon.data(), s.slat.data(), s.scell.data(), ns, s.sout.data(), s.spath.data());
      for (std::size_t j = 0; j < ns; ++j) {
        ++m.path[static_cast<std::size_t>(s.spath[j])];
        m.sample_mismatch += s.sout[j] != s.gout[j * every];
      }
      m.sampled += ns;
      t_sample += now_s() - s0;
    }
    cl.clear();
  }
  m.seconds_sample += t_sample;
  m.seconds_query += now_s() - t2 - t_sample;
}

const JuhaszBaseline& PolygonJoin::juhasz(std::size_t i) const {
  std::lock_guard<std::mutex> lk(juh_mu_);
  if (!juh_[i]) juh_[i] = std::make_unique<JuhaszBaseline>(*idx_[i], res_);
  return *juh_[i];
}

void PolygonJoin::contains(std::size_t poly, const double* lon, const double* lat, std::size_t n, std::uint8_t* out,
                           Method method, std::optional<unsigned> threads) const {
  if (poly >= polys_.size()) throw std::out_of_range("chỉ số đa giác ngoài phạm vi");
  const BBox& bb = boxes_[poly];
  std::vector<std::size_t> sel;
  for (std::size_t i = 0; i < n; ++i) {
    out[i] = 0;
    if (valid_lonlat(lon[i], lat[i]) && bb.contains({lon[i], lat[i]})) sel.push_back(i);
  }
  const std::size_t q = sel.size();
  std::vector<double> glon(q), glat(q);
  std::vector<std::uint8_t> gout(q);
  for (std::size_t k = 0; k < q; ++k) {
    glon[k] = lon[sel[k]];
    glat[k] = lat[sel[k]];
  }
  const TriStateIndex& idx = *idx_[poly];
  const unsigned T = threads.value_or(opt_.query_threads);  // 0 = mọi luồng phần cứng
  switch (method) {
    case Method::TriState:
      idx.contains_batch_mt(glon.data(), glat.data(), q, gout.data(), T);
      break;
    case Method::Exact:
      parallel_chunks(q, kParallelChunk, T, [&](unsigned, std::size_t a, std::size_t e) {
        for (std::size_t k = a; k < e; ++k) gout[k] = idx.exact().contains({glon[k], glat[k]}) ? 1 : 0;
      });
      break;
    case Method::Juhasz: {
      const JuhaszBaseline& jb = juhasz(poly);
      parallel_chunks(q, kParallelChunk, T, [&](unsigned, std::size_t a, std::size_t e) {
        jb.contains_batch(glon.data() + a, glat.data() + a, e - a, gout.data() + a, true);
      });
      break;
    }
  }
  for (std::size_t k = 0; k < q; ++k) out[sel[k]] = gout[k];
}

}  // namespace pip
