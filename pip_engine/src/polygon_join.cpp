#include "pip/engine/polygon_join.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <exception>
#include <limits>
#include <map>
#include <stdexcept>
#include <string>
#include <thread>

#include "pip/core/parallel.hpp"
#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/resolution_advisor.hpp"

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
  if (res < -1 || res > 15) throw std::invalid_argument("res phải là -1 (tự chọn) hoặc trong [0, 15]");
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
  if (res_ == -1) {  // §27 (2D): một res chung cho mọi đa giác, theo mô hình chi phí
    std::vector<PolygonShape> shapes;
    shapes.reserve(polys_.size());
    for (const auto& p : polys_) shapes.push_back(measure_shape(*p));
    AdvisorOptions ao;
    ao.expected_points = opt_.auto_expected_points;
    ao.build_threads = opt_.build_threads;
    ao.query_threads = opt_.query_threads;
    ao.ram_budget_bytes = opt_.auto_ram_budget_bytes;
    res_ = shapes.empty() ? 7 : advise_resolution(shapes, ao).res;
  }

  codec_ = CellBlockCodec(res_);  // cả hai đường: §29 lấy tổ tiên của `cells` bằng codec_.ancestor
  TriStateOptions to;
  to.layout = opt_.layout;
  to.fast.simd = opt_.simd;
  to.fast.stage1 = opt_.stage1;
  to.store.simd = opt_.simd;
  to.store.stage1 = opt_.stage1 != Stage1Mode::Off;
  to.succinct.simd = opt_.simd;
  to.succinct.stage1 = opt_.stage1 != Stage1Mode::Off;
  to.bbox_filter = false;  // join / contains đã lọc theo hộp bao từng đa giác trước khi gọi chỉ mục (§27)
  to.prefix_cells = opt_.prefix_cells;
  const bool want_shared = opt_.shared && opt_.layout == StoreLayout::Succinct;
  if (want_shared) to.coarse = false;  // §28: truy vấn đi qua bảng chung, lưới thô riêng từng đa giác không bao giờ được dùng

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
  if (want_shared) {
    build_shared();
    build_seconds_ += shared_build_seconds_;
  }
}

// §28: gộp chỉ mục của mọi đa giác thành MỘT bảng ô. Mỗi chỉ mục con đã exact; bảng chung chỉ hợp trạng thái theo ô — với mỗi ô, danh sách
// mọi đa giác có mặt ở ô (Cin / ô biên k / Fallback). Ô vắng ở mọi chỉ mục con là Cout của mọi đa giác ⇒ không cặp, đúng như đường cũ.
void PolygonJoin::build_shared() {
  const double t0 = now_s();
  codec_ = CellBlockCodec(res_);
  struct Item {
    CellId c;
    std::uint32_t poly, k;
  };
  const unsigned T = resolve_threads(opt_.build_threads);
  std::vector<std::vector<Item>> parts(T);
  parallel_chunks(polys_.size(), 64, T, [&](unsigned w, std::size_t a, std::size_t e) {
    std::vector<Item>& v = parts[w];
    for (std::size_t i = a; i < e; ++i) {
      const TriStateIndex& ix = *idx_[i];
      const auto p = static_cast<std::uint32_t>(i);
      ix.for_each_interior_cell([&](CellId c) { v.push_back({c, p, kCellIn}); });
      ix.for_each_boundary_cell([&](CellId c, std::size_t k) {
        if (k >= kCellFallback) throw std::length_error("PolygonJoin: quá nhiều ô biên trong một đa giác");
        v.push_back({c, p, static_cast<std::uint32_t>(k)});
      });
      ix.for_each_fallback_cell([&](CellId c) { v.push_back({c, p, kCellFallback}); });
    }
  });
  std::vector<Item> items;
  {
    std::size_t total = 0;
    for (const auto& v : parts) total += v.size();
    items.reserve(total);
    for (auto& v : parts) {
      items.insert(items.end(), v.begin(), v.end());
      std::vector<Item>().swap(v);
    }
  }
  // Thứ tự id ô = thứ tự (khối, ô con) (chữ số của ô con là các bit thấp nhất của id), nên sắp theo id cho đúng thứ tự rank trong khối.
  std::sort(items.begin(), items.end(), [](const Item& l, const Item& r) {
    return l.c != r.c ? l.c < r.c : (l.poly != r.poly ? l.poly < r.poly : l.k < r.k);
  });
  cells_ = CellBlockTable(items.size() / 32 + 16);
  words_.clear();
  list_off_.assign(1, 0);
  list_.clear();
  // Theo từng khối: từ ô của các ô có mặt. Danh sách KHÔNG có ô biên (chỉ Cin / Fallback — vùng đa giác chồng nhau) giống hệt nhau thì dùng
  // chung một bản. Khối «đồng nhất» (mọi ô có mặt cùng MỘT từ ô — vùng trong của một đa giác lớn, hoặc vùng chồng của cùng các đa giác) không
  // lưu từ ô nào: Entry::bnd_mask = kUniformBlock, rank_base = từ ô chung. Nhờ vậy vùng trong vẫn ~0.7 byte/ô như bảng khối của một đa giác.
  std::uint32_t block_words[49];
  std::map<std::vector<std::uint64_t>, std::uint32_t> shared_lists;  // danh sách không có ô biên → chỉ số danh sách
  std::vector<std::uint64_t> lkey;
  for (std::size_t i = 0; i < items.size();) {
    const CellId key = codec_.key(items[i].c);
    CellBlockTable::Entry& e = cells_.get_or_insert(key);
    unsigned nb = 0;
    while (i < items.size() && codec_.key(items[i].c) == key) {
      std::size_t j = i;
      while (j < items.size() && items[j].c == items[i].c) ++j;
      e.in_mask |= std::uint64_t{1} << codec_.local(items[i].c);
      if (j - i == 1 && items[i].k == kCellIn) {
        block_words[nb++] = items[i].poly;
      } else {
        const bool no_boundary = std::all_of(items.begin() + static_cast<std::ptrdiff_t>(i), items.begin() + static_cast<std::ptrdiff_t>(j),
                                             [](const Item& it) { return it.k == kCellIn || it.k == kCellFallback; });
        std::uint32_t li = 0;
        bool fresh = true;
        if (no_boundary) {
          lkey.clear();
          for (std::size_t t = i; t < j; ++t) lkey.push_back((std::uint64_t{items[t].poly} << 32) | items[t].k);
          const auto [it, ins] = shared_lists.try_emplace(lkey, static_cast<std::uint32_t>(list_off_.size() - 1));
          li = it->second;
          fresh = ins;
        } else {
          li = static_cast<std::uint32_t>(list_off_.size() - 1);
        }
        if (fresh) {
          if (list_off_.size() > kListBit) throw std::length_error("PolygonJoin: quá nhiều ô có nhiều đa giác");
          for (std::size_t t = i; t < j; ++t) list_.push_back({items[t].poly, items[t].k});
          list_off_.push_back(static_cast<std::uint32_t>(list_.size()));
        }
        block_words[nb++] = kListBit | li;
      }
      i = j;
    }
    // mọi ô có mặt cùng một từ ô (từ ô đơn, hoặc danh sách dùng chung; khối chỉ một ô cũng đúng) ⇒ đúng nghĩa của từ ô với mọi ô của khối
    const bool uniform = std::all_of(block_words, block_words + nb, [&](std::uint32_t w) { return w == block_words[0]; });
    if (uniform) {
      e.bnd_mask = kUniformBlock;
      e.rank_base = block_words[0];
    } else {
      e.rank_base = static_cast<std::uint32_t>(words_.size());
      words_.insert(words_.end(), block_words, block_words + nb);
    }
  }
  if (words_.size() > std::numeric_limits<std::uint32_t>::max()) throw std::length_error("PolygonJoin: quá nhiều ô trong bảng chung");
  cells_.compact();
  words_.shrink_to_fit();
  list_off_.shrink_to_fit();
  list_.shrink_to_fit();
  std::vector<Item>().swap(items);
  // Chỉ mục riêng không còn được dùng (truy vấn đi qua bảng chung): giữ kho ô biên, vị từ exact và thống kê của từng đa giác, hủy phần còn lại
  // (bảng khối, tập Fallback, encoder, và bản thân đối tượng ~1.6 KB — với 38 797 đa giác census là ~100 MB).
  stores_.resize(idx_.size());
  pips_.resize(idx_.size());
  stats_.resize(idx_.size());
  parallel_chunks(idx_.size(), 256, T, [&](unsigned, std::size_t a, std::size_t e2) {
    for (std::size_t i = a; i < e2; ++i) {
      TriStateIndex::Parts parts = std::move(*idx_[i]).into_parts();
      stores_[i] = std::move(parts.store);
      pips_[i] = std::move(parts.exact);
      stats_[i] = parts.stats;
      idx_[i].reset();
    }
  });
  std::vector<std::unique_ptr<TriStateIndex>>().swap(idx_);
  shared_on_ = true;
  shared_build_seconds_ = now_s() - t0;
}

void PolygonJoin::build_grid() {
  // §27 (2C): lưới chỉ phủ hộp bao hợp của mọi đa giác (trước đây phủ cả miền 360° × 180°: grid_deg = 0.02° tốn 648 MB cho riêng mảng offset dù
  // dữ liệu chỉ rộng vài phần mười độ). Điểm ngoài hộp hợp bị loại trước khi tính ô lưới (join_chunk).
  const double g = opt_.grid_deg;
  ubox_ = BBox{1e300, 1e300, -1e300, -1e300};
  for (const BBox& b : boxes_) {
    ubox_.xmin = std::min(ubox_.xmin, b.xmin);
    ubox_.ymin = std::min(ubox_.ymin, b.ymin);
    ubox_.xmax = std::max(ubox_.xmax, b.xmax);
    ubox_.ymax = std::max(ubox_.ymax, b.ymax);
  }
  if (boxes_.empty()) ubox_ = BBox{0.0, 0.0, -1.0, -1.0};  // rỗng: contains() luôn false
  const double w = std::max(0.0, ubox_.xmax - ubox_.xmin), h = std::max(0.0, ubox_.ymax - ubox_.ymin);
  nx_ = std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(w / g)));
  ny_ = std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(h / g)));
  if (static_cast<double>(nx_) * static_cast<double>(ny_) > 1e9) throw std::invalid_argument("grid_deg quá nhỏ so với hộp bao hợp của các đa giác");
  auto cx = [&](double x) { return std::min(nx_ - 1, static_cast<std::size_t>(std::max(0.0, std::floor((x - ubox_.xmin) / g)))); };
  auto cy = [&](double y) { return std::min(ny_ - 1, static_cast<std::size_t>(std::max(0.0, std::floor((y - ubox_.ymin) / g)))); };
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

// Yêu cầu (lon, lat) nằm trong ubox_.
std::size_t PolygonJoin::bucket_of(double lon, double lat) const {
  const double g = opt_.grid_deg;
  const std::size_t ix = std::min(nx_ - 1, static_cast<std::size_t>((lon - ubox_.xmin) / g));
  const std::size_t iy = std::min(ny_ - 1, static_cast<std::size_t>((lat - ubox_.ymin) / g));
  return iy * nx_ + ix;
}

std::size_t PolygonJoin::memory_bytes() const {
  std::size_t b = grid_start_.size() * sizeof(std::uint32_t) + grid_polys_.size() * sizeof(std::int32_t) + boxes_.size() * sizeof(BBox);
  b += cells_.bytes() + words_.capacity() * sizeof(std::uint32_t) + list_off_.capacity() * sizeof(std::uint32_t) + list_.capacity() * sizeof(CellRef);
  for (std::size_t i = 0; i < polys_.size(); ++i) b += index_bytes(i);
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
  struct Pend {  // §28: kiểm ô biên k của đa giác poly cho điểm i (trong khúc con)
    std::uint32_t i, poly, k;
  };
  std::vector<Pend> pend;
  std::vector<std::uint8_t> hit;                     // kết quả của từng phần tử hàng chờ
  std::vector<SuccinctBoundaryStore::Scan> scan;      // lát cắt của từng phần tử
  std::vector<std::uint32_t> q2, q3, q4;              // chỉ số hàng chờ: cần bản ghi phụ / cặp cạnh / quét lát cắt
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
  if (shared_on_) return join_chunk_shared(lon, lat, pre, b, mc, s, out, m);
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
    if (!ubox_.contains({x, y})) continue;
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
    for (std::size_t k = 0; k < ne; ++k)
      s.cell_of[s.enc_list[k]] = opt_.prefix_cells ? codec_.ancestor(pre[b + s.enc_list[k]]) : pre[b + s.enc_list[k]];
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

std::size_t PolygonJoin::exact_all(std::size_t i, double x, double y, Pairs& out) const {
  if (!ubox_.contains({x, y})) return 0;
  const std::size_t k = bucket_of(x, y);
  std::size_t added = 0;
  for (std::uint32_t j = grid_start_[k]; j < grid_start_[k + 1]; ++j) {
    const std::int32_t p = grid_polys_[j];
    if (!boxes_[static_cast<std::size_t>(p)].contains({x, y}) || !exact(static_cast<std::size_t>(p)).contains({x, y})) continue;
    out.point.push_back(static_cast<std::int64_t>(i));
    out.poly.push_back(p);
    ++added;
  }
  return added;
}

// §28: khúc con 256 điểm: mã hóa (hoặc mã sẵn) → băm + prefetch bảng ô → tra (ô vắng: xong) + prefetch từ ô → từ ô đơn: cặp ngay; danh
// sách: cặp Cin, Fallback kiểm exact, ô biên vào hàng chờ + prefetch bản ghi → kiểm ô biên. Đầu ra theo khúc con: cặp Cin / Fallback theo thứ
// tự điểm, rồi cặp ô biên theo thứ tự điểm — tất định, không phụ thuộc số luồng.
void PolygonJoin::join_chunk_shared(const double* lon, const double* lat, const CellId* pre, std::size_t b, std::size_t mc, Scratch& s,
                                    Pairs& out, JoinMetrics& m) const {
  constexpr std::size_t kC = 256;
  const unsigned every = opt_.stats_sample_every;
  CellId cells[kC];
  CellBlockTable::Probe probes[kC];
  constexpr std::uint32_t kNoWord = 0xFFFFFFFFU;
  std::uint32_t widx[kC], wval[kC], wpt[kC];
  std::uint64_t seen = 0;  // số cặp (điểm, đa giác) đã xét: chọn mẫu 1/every
  double t_enc = 0.0, t_sample = 0.0;
  const double t_start = now_s();
  auto emit = [&](std::size_t i, std::uint32_t poly) {
    out.point.push_back(static_cast<std::int64_t>(i));
    out.poly.push_back(static_cast<std::int32_t>(poly));
    ++m.pairs;
  };
  auto sample = [&](std::uint32_t poly, Point p, bool got, QueryPath path) {  // tự kiểm với vị từ exact của đa giác
    const double s0 = now_s();
    ++m.sampled;
    ++m.path[static_cast<std::size_t>(path)];
    m.sample_mismatch += got != exact(poly).contains(p);
    t_sample += now_s() - s0;
  };
  for (std::size_t base = 0; base < mc; base += kC) {
    const std::size_t n = std::min(kC, mc - base);
    const double* x = lon + b + base;
    const double* y = lat + b + base;
    const double t0 = now_s();
    if (pre != nullptr && opt_.prefix_cells) {
      for (std::size_t j = 0; j < n; ++j) cells[j] = codec_.ancestor(pre[b + base + j]);  // §29: mã ở res mịn hơn → tổ tiên
    } else if (pre != nullptr) {
      for (std::size_t j = 0; j < n; ++j) cells[j] = pre[b + base + j];
    } else {
      EncodeStats es;
      enc_->encode(x, y, n, cells, &es);
      m.encode_fallback += es.fb_total;
    }
    t_enc += now_s() - t0;
    for (std::size_t j = 0; j < n; ++j) {
      probes[j] = cells_.probe_of(codec_.key(cells[j]));
      cells_.prefetch(probes[j]);
    }
    std::size_t nw = 0, inv = 0;
    for (std::size_t j = 0; j < n; ++j) {
      if (!valid_lonlat(x[j], y[j])) {
        ++inv;
        continue;
      }
      const CellId c = cells[j];
      if (__builtin_expect(c == 0, 0)) {  // điểm hợp lệ không có ô (encoder không cho 0 với điểm hợp lệ; giữ cho cell id cho sẵn bất thường)
        m.pairs += exact_all(b + base + j, x[j], y[j], out);
        continue;
      }
      const CellBlockTable::Entry* e = cells_.find(probes[j], codec_.key(c));
      if (e == nullptr) continue;
      const std::uint64_t bit = std::uint64_t{1} << codec_.local(c);
      if ((e->in_mask & bit) == 0) continue;
      if (e->bnd_mask == kUniformBlock) {  // khối đồng nhất: rank_base là từ ô
        wval[nw] = e->rank_base;
        widx[nw] = kNoWord;
      } else {
        const std::uint32_t k = e->rank_base + static_cast<std::uint32_t>(__builtin_popcountll(e->in_mask & (bit - 1)));
        __builtin_prefetch(words_.data() + k, 0, 3);
        widx[nw] = k;
      }
      wpt[nw++] = static_cast<std::uint32_t>(j);
    }
    m.points_invalid += inv;
    if (pre == nullptr) m.encoded += n - inv;  // như đường cũ: chỉ đếm điểm hợp lệ
    s.pend.clear();
    for (std::size_t t = 0; t < nw; ++t) {
      const std::uint32_t j = wpt[t], w = widx[t] == kNoWord ? wval[t] : words_[widx[t]];
      const std::size_t i = b + base + j;
      if ((w & kListBit) == 0) {
        ++m.candidates;
        emit(i, w);
        if (every != 0 && ++seen % every == 0) sample(w, {x[j], y[j]}, true, QueryPath::Interior);
        continue;
      }
      const std::uint32_t li = w & ~kListBit;
      for (std::uint32_t q = list_off_[li]; q < list_off_[li + 1]; ++q) {
        const CellRef r = list_[q];
        ++m.candidates;
        if (r.k == kCellIn) {
          emit(i, r.poly);
          if (every != 0 && ++seen % every == 0) sample(r.poly, {x[j], y[j]}, true, QueryPath::Interior);
        } else if (r.k == kCellFallback) {
          const bool in = exact(r.poly).contains({x[j], y[j]});
          if (in) emit(i, r.poly);
          if (every != 0 && ++seen % every == 0) sample(r.poly, {x[j], y[j]}, in, QueryPath::Fallback);
        } else {
          stores_[r.poly].prefetch(r.k);
          s.pend.push_back({j, r.poly, r.k});
        }
      }
    }
    // Ô biên theo tầng như batch_staged (§21): C đọc bản ghi 32 byte (đã prefetch) → prefetch cặp cạnh hoặc bản ghi phụ; C2 bản ghi phụ (mặt
    // nạ Stage 1, lưới con) → prefetch lát cắt; D cặp cạnh; D2 quét lát cắt. Kết quả ghi vào s.hit theo thứ tự hàng chờ rồi mới phát cặp.
    using St = SuccinctBoundaryStore::Step;
    const std::size_t np = s.pend.size();
    s.hit.assign(np, 0);
    s.scan.resize(np);
    s.q2.clear();
    s.q3.clear();
    s.q4.clear();
    for (std::size_t t = 0; t < np; ++t) {
      const Scratch::Pend& pd = s.pend[t];
      const SuccinctBoundaryStore& st = stores_[pd.poly];
      const Point p{x[pd.i], y[pd.i]};
      const St r = st.head(pd.k, p, &s.scan[t]);
      if (r == St::Out || r == St::In) {
        s.hit[t] = static_cast<std::uint8_t>(r);
      } else if (__builtin_expect(r == St::BoxViolation, 0)) {
        s.hit[t] = exact(pd.poly).contains(p) ? 1 : 0;
      } else {
        const bool many = r == St::NeedMany;
        st.prefetch_next(pd.k, s.scan[t], many);
        (many ? s.q2 : s.q3).push_back(static_cast<std::uint32_t>(t));
      }
    }
    for (const std::uint32_t t : s.q2) {
      const Scratch::Pend& pd = s.pend[t];
      const SuccinctBoundaryStore& st = stores_[pd.poly];
      const Point p{x[pd.i], y[pd.i]};
      const St r = st.head_many(pd.k, p, &s.scan[t]);
      if (static_cast<unsigned>(r) < 2U) {
        s.hit[t] = static_cast<std::uint8_t>(r);
      } else if (r == St::BoxViolation) {
        s.hit[t] = exact(pd.poly).contains(p) ? 1 : 0;
      } else {
        st.prefetch_scan(s.scan[t]);
        s.q4.push_back(t);
      }
    }
    for (const std::uint32_t t : s.q3) {
      const Scratch::Pend& pd = s.pend[t];
      s.hit[t] = stores_[pd.poly].pair(s.scan[t], {x[pd.i], y[pd.i]}) ? 1 : 0;
    }
    for (const std::uint32_t t : s.q4) {
      const Scratch::Pend& pd = s.pend[t];
      s.hit[t] = stores_[pd.poly].scan(s.scan[t], {x[pd.i], y[pd.i]}) ? 1 : 0;
    }
    for (std::size_t t = 0; t < np; ++t) {
      const Scratch::Pend& pd = s.pend[t];
      const bool in = s.hit[t] != 0;
      if (in) emit(b + base + pd.i, pd.poly);
      if (every != 0 && ++seen % every == 0) {
        const Point p{x[pd.i], y[pd.i]};
        QueryPath path = QueryPath::Stage2;
        const auto ref = stores_[pd.poly].query(pd.k, p, &path);  // đường không theo tầng: phải cho cùng đáp án
        m.sample_mismatch += ref != BoundaryStore::Result::BoxViolation && (ref == BoundaryStore::Result::In) != in;
        sample(pd.poly, p, in, path);
      }
    }
  }
  m.seconds_encode += t_enc;
  m.seconds_sample += t_sample;
  m.seconds_query += now_s() - t_start - t_enc - t_sample;
}

const JuhaszBaseline& PolygonJoin::juhasz(std::size_t i) const {
  std::lock_guard<std::mutex> lk(juh_mu_);
  if (!juh_[i]) {
    if (shared_on_)  // §28: chỉ mục riêng đã gộp rồi hủy; phủ libh3 cho cùng tập ô (§15: lệch 0 ô)
      juh_[i] = std::make_unique<JuhaszBaseline>(res_, JuhaszBaseline::h3_cover(*polys_[i], res_));
    else
      juh_[i] = std::make_unique<JuhaszBaseline>(*idx_[i], res_);
  }
  return *juh_[i];
}

const TriStateIndex& PolygonJoin::index(std::size_t i) const {
  if (shared_on_) throw std::logic_error("PolygonJoin::index: với bảng ô chung (§28) không còn chỉ mục riêng; dùng stats(i) / exact(i)");
  return *idx_[i];
}

std::size_t PolygonJoin::index_bytes(std::size_t i) const {
  return shared_on_ ? stores_[i].memory().total() : idx_[i]->memory_report().total();
}

bool PolygonJoin::shared_contains(std::uint32_t poly, Point p, CellId c) const {
  const AcceleratedPip& ex = exact(poly);
  if (c == 0) return ex.contains(p);
  const CellBlockTable::Entry* e = cells_.find(codec_.key(c));
  if (e == nullptr) return false;
  const std::uint64_t bit = std::uint64_t{1} << codec_.local(c);
  if ((e->in_mask & bit) == 0) return false;
  const std::uint32_t w =
      e->bnd_mask == kUniformBlock ? e->rank_base : words_[e->rank_base + static_cast<std::uint32_t>(__builtin_popcountll(e->in_mask & (bit - 1)))];
  if ((w & kListBit) == 0) return w == poly;
  for (std::uint32_t q = list_off_[w & ~kListBit]; q < list_off_[(w & ~kListBit) + 1]; ++q) {
    const CellRef r = list_[q];
    if (r.poly != poly) continue;
    if (r.k == kCellIn) return true;
    if (r.k == kCellFallback) return ex.contains(p);
    const auto res = stores_[poly].query(r.k, p);
    return res == BoundaryStore::Result::In || (res == BoundaryStore::Result::BoxViolation && ex.contains(p));
  }
  return false;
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
  const unsigned T = threads.value_or(opt_.query_threads);  // 0 = mọi luồng phần cứng
  const AcceleratedPip& ex = exact(poly);
  switch (method) {
    case Method::TriState:
      if (shared_on_) {  // §28: qua bảng chung (chỉ mục riêng đã gộp rồi hủy)
        parallel_chunks(q, kParallelChunk, T, [&](unsigned, std::size_t a, std::size_t e) {
          constexpr std::size_t kC = 256;
          CellId cb[kC];
          for (std::size_t s0 = a; s0 < e; s0 += kC) {
            const std::size_t m = std::min(kC, e - s0);
            enc_->encode(glon.data() + s0, glat.data() + s0, m, cb);
            for (std::size_t j = 0; j < m; ++j)
              gout[s0 + j] = shared_contains(static_cast<std::uint32_t>(poly), {glon[s0 + j], glat[s0 + j]}, cb[j]) ? 1 : 0;
          }
        });
      } else {
        idx_[poly]->contains_batch_mt(glon.data(), glat.data(), q, gout.data(), T);
      }
      break;
    case Method::Exact:
      parallel_chunks(q, kParallelChunk, T, [&](unsigned, std::size_t a, std::size_t e) {
        for (std::size_t k = a; k < e; ++k) gout[k] = ex.contains({glon[k], glat[k]}) ? 1 : 0;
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
