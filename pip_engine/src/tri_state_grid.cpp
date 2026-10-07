#include "pip/dggs/tri_state_grid.hpp"

#include <h3api.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include "pip/core/exact_predicates.hpp"
#include "pip/core/stage_profile.hpp"
#include "pip/dggs/delta_bound.hpp"

namespace pip {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDeg2Rad = kPi / 180.0;
constexpr double kRad2Deg = 180.0 / kPi;

bool encode(Point p, int res, CellId& out) {
  LatLng ll{p.y * kDeg2Rad, p.x * kDeg2Rad};
  H3Index c = 0;
  if (latLngToCell(&ll, res, &c) != E_SUCCESS || c == 0) return false;
  out = c;
  return true;
}

struct CellInfo {
  BBox box{};
  bool wrap = false;  // hộp phẳng không hợp lệ (cắt antimeridian/cực)
};

CellInfo make_info(CellId c, double delta) {
  CellInfo info;
  CellBoundary cb;
  if (cellToBoundary(c, &cb) != E_SUCCESS || cb.numVerts < 3) {
    info.wrap = true;
    return info;
  }
  BBox b{1e300, 1e300, -1e300, -1e300};
  for (int i = 0; i < cb.numVerts; ++i) {
    const double x = cb.verts[i].lng * kRad2Deg, y = cb.verts[i].lat * kRad2Deg;
    b.xmin = std::min(b.xmin, x);
    b.xmax = std::max(b.xmax, x);
    b.ymin = std::min(b.ymin, y);
    b.ymax = std::max(b.ymax, y);
  }
  if (b.xmax - b.xmin > 180.0 || std::fabs(b.ymax) > 89.0 || std::fabs(b.ymin) > 89.0) {
    info.wrap = true;
    return info;
  }
  info.box = {b.xmin - delta, b.ymin - delta, b.xmax + delta, b.ymax + delta};
  return info;
}

Point cell_center(CellId c) {
  LatLng ll;
  cellToLatLng(c, &ll);
  return {ll.lng * kRad2Deg, ll.lat * kRad2Deg};
}

// Các ô láng giềng (khoảng cách lưới 1) của c, không cấp phát heap: tối đa 6 ô (5 với ô ngũ giác).
struct Ring {
  CellId c[7];
  int n = 0;
};
Ring neighbors1(CellId c) {
  CellId buf[7] = {0, 0, 0, 0, 0, 0, 0};
  Ring r;
  if (gridDisk(c, 1, buf) != E_SUCCESS) return r;
  for (CellId x : buf)
    if (x != 0 && x != c) r.c[r.n++] = x;
  return r;
}

// Stage 1: mặt nạ 8×8 trên hộp ô. Tiểu ô được nới về phía các tiểu ô láng giềng một biên
// an toàn m để chịu được sai số làm tròn của chỉ số u,v (xem docs/spec.md §3); phía biên
// ngoài của hộp không nới (không có láng giềng, và điểm luôn nằm trong hộp).
void compute_masks(BoundaryCell& bc) {
  const BBox& B = bc.set.box;
  const double w = (B.xmax - B.xmin) / 8.0, h = (B.ymax - B.ymin) / 8.0;
  const double m = std::max(1e-9 * std::max(B.xmax - B.xmin, B.ymax - B.ymin), 1e-12);
  for (int v = 0; v < 8; ++v)
    for (int u = 0; u < 8; ++u) {
      BBox r{B.xmin + u * w, B.ymin + v * h, B.xmin + (u + 1) * w, B.ymin + (v + 1) * h};
      const BBox center_box = r;
      r.xmin = (u == 0) ? B.xmin : r.xmin - m;
      r.xmax = (u == 7) ? B.xmax : r.xmax + m;
      r.ymin = (v == 0) ? B.ymin : r.ymin - m;
      r.ymax = (v == 7) ? B.ymax : r.ymax + m;
      bool touched = false;
      for (const Edge& e : bc.set.edges)
        if (segment_intersects_rect({e.x0, e.y0}, {e.x1, e.y1}, r)) {
          touched = true;
          break;
        }
      if (touched) continue;
      const Point c{(center_box.xmin + center_box.xmax) / 2.0, (center_box.ymin + center_box.ymax) / 2.0};
      const std::uint64_t bit = std::uint64_t{1} << (v * 8 + u);
      if (bc.set.contains(c)) bc.m_in |= bit;
      else bc.m_out |= bit;
    }
}

}  // namespace

TriStateIndex TriStateIndex::build(const Polygon& poly, int res, double delta_deg) {
  TriStateOptions opt;
  opt.delta_deg = delta_deg;
  return build(poly, res, opt);
}

TriStateIndex TriStateIndex::build(const Polygon& poly, int res, const TriStateOptions& opt) {
  const auto t0 = std::chrono::steady_clock::now();
  TriStateIndex idx;
  idx.poly_ = &poly;
  idx.res_ = res;
  idx.pip_ = std::make_unique<AcceleratedPip>(poly);
  idx.enc_ = std::make_unique<H3VecEncoder>(res, opt.encoder_backend, opt.encoder_digits);
  idx.opts_ = opt;
  idx.layout_ = opt.layout;
  idx.codec_ = CellBlockCodec(res);
  const CellBlockCodec& codec = idx.codec_;
  const AcceleratedPip& pip = *idx.pip_;
  const double delta = opt.delta_deg >= 0.0 ? opt.delta_deg : estimate_delta_deg(res);
  idx.stats_.res = res;
  idx.stats_.delta_deg = delta;

  double edge_km = 0.0;
  getHexagonEdgeLengthAvgKm(res, &edge_km);
  const double step_km = 0.25 * edge_km;

  std::unordered_map<CellId, CellInfo> info_cache;
  auto info_of = [&](CellId c) -> const CellInfo& {
    auto it = info_cache.find(c);
    if (it == info_cache.end()) it = info_cache.emplace(c, make_info(c, delta)).first;
    return it->second;
  };

  // ---- 1. Rasterization bảo toàn: mọi ô mà cạnh đa giác chạm tới (hộp ô nới δ) ----------
  CellHash boundary_set(1024), fallback_set(16);
  for_each_edge(poly, [&](const Edge& e) {
    const Point a{e.x0, e.y0}, b{e.x1, e.y1};
    const double mid_lat = 0.5 * (a.y + b.y) * kDeg2Rad;
    const double dx_km = (b.x - a.x) * 111.32 * std::cos(mid_lat), dy_km = (b.y - a.y) * 111.32;
    const double len_km = std::hypot(dx_km, dy_km);
    const int n = std::max(1, static_cast<int>(std::ceil(len_km / std::max(step_km, 1e-9))));
    CellId last = 0;
    for (int i = 0; i <= n; ++i) {
      const double t = static_cast<double>(i) / n;
      const Point s{a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)};
      CellId c;
      if (!encode(s, res, c) || c == last) continue;
      last = c;
      // Mọi ô mà cạnh chạm nằm trong vòng-1 quanh ô của mẫu gần nhất (khoảng cách mẫu ≪ bán kính trong ô).
      Ring ring = neighbors1(c);
      ring.c[ring.n++] = c;
      for (int r = 0; r < ring.n; ++r) {
        const CellId q = ring.c[r];
        if (boundary_set.contains(q) || fallback_set.contains(q)) continue;
        const CellInfo& info = info_of(q);
        if (info.wrap) {
          fallback_set.insert(q, 1);
          continue;
        }
        if (segment_intersects_rect(a, b, info.box)) boundary_set.insert(q, 1);
      }
    }
  });

  // ---- 2. Ô biên: danh sách cạnh, breakpoints, mặt nạ Stage 1 (dạng AoS lúc dựng) ----------------
  const EdgeXIndex& xi = pip.index();
  std::vector<CellId> bids;
  boundary_set.for_each([&](CellId c, std::uint32_t) { bids.push_back(c); });
  std::sort(bids.begin(), bids.end());  // thứ tự id = thứ tự (khối, ô con): nền của chỉ số k
  std::vector<BoundaryCell> bcells;
  bcells.reserve(bids.size());
  for (CellId c : bids) {
    BoundaryCell bc;
    bc.id = c;
    bc.set = BBoxEdgeSet(info_of(c).box);
    xi.query(bc.set.box.xmin, bc.set.box.xmax, [&](const Edge& e) { bc.set.add_edge(e); });
    bc.set.finalize();
    bc.center_in = pip.contains(cell_center(c));
    compute_masks(bc);
    bcells.push_back(std::move(bc));
  }
  std::unordered_map<CellId, CellInfo>().swap(info_cache);  // giải phóng trước khi lan truyền vùng trong

  // ---- 3. Phân loại phần còn lại theo thành phần liên thông: ghi thẳng vào bảng khối -----------------
  CellBlockTable& T = idx.blocks_;
  T = CellBlockTable(1024);
  CellHash outside_seen(1 << 12);  // ô ngoài đã kiểm tra tại biên (vắng mặt = Cout); không lan truyền vùng ngoài
  auto is_special = [&](CellId c) { return boundary_set.contains(c) || fallback_set.contains(c); };
  auto is_in = [&](CellId c) {
    const CellBlockTable::Entry* e = T.find(codec.key(c));
    return e != nullptr && ((e->in_mask >> codec.local(c)) & 1U) != 0;
  };
  auto mark_in = [&](CellId c) { T.get_or_insert(codec.key(c)).in_mask |= std::uint64_t{1} << codec.local(c); };

  std::vector<CellId> frontier;
  frontier.reserve(bids.size() + fallback_set.size());
  frontier.insert(frontier.end(), bids.begin(), bids.end());
  fallback_set.for_each([&](CellId c, std::uint32_t) { frontier.push_back(c); });

  std::vector<CellId> stack;
  std::size_t n_in = 0;
  for (CellId c : frontier) {
    const Ring nb = neighbors1(c);
    for (int i = 0; i < nb.n; ++i) {
      const CellId n = nb.c[i];
      if (is_special(n) || is_in(n) || outside_seen.contains(n)) continue;
      // n không phải ô biên => cả thành phần liên thông của n cùng trạng thái => một PiP exact ở tâm.
      if (!pip.contains(cell_center(n))) {
        outside_seen.insert(n, 0);  // ngoài: không cần lưu
        continue;
      }
      mark_in(n);
      stack.push_back(n);
      while (!stack.empty()) {
        const CellId x = stack.back();
        stack.pop_back();
        ++n_in;
        const Ring around = neighbors1(x);
        for (int j = 0; j < around.n; ++j) {
          const CellId m = around.c[j];
          if (is_special(m) || is_in(m) || outside_seen.contains(m)) continue;
          mark_in(m);
          stack.push_back(m);
        }
      }
    }
  }
  std::vector<CellId>().swap(frontier);

  // ---- 4. Bit ô biên + rank_base (số ô biên ở các khối trước) và cờ Fallback ----------------------
  for (std::size_t i = 0; i < bcells.size();) {
    const CellId key = codec.key(bcells[i].id);
    CellBlockTable::Entry& e = T.get_or_insert(key);
    e.rank_base = static_cast<std::uint32_t>(i);
    std::size_t j = i;
    while (j < bcells.size() && codec.key(bcells[j].id) == key) {
      e.bnd_mask |= std::uint64_t{1} << codec.local(bcells[j].id);
      ++j;
    }
    i = j;
  }
  fallback_set.for_each([&](CellId c, std::uint32_t) {
    idx.fallback_.insert(c, 1);
    T.get_or_insert(codec.key(c)).in_mask |= CellBlockTable::kFallbackBit;
  });
  T.compact();

  // ---- 5. Dẹt hóa ô biên vào kho phẳng -----------------------------------------------------------------
  if (opt.layout == StoreLayout::Fast) idx.fast_ = FastBoundaryStore::build(bcells, opt.fast);
  else idx.store_ = BoundaryStore::build(bcells, opt.store);

  idx.stats_.n_interior = n_in;
  idx.stats_.n_boundary = bcells.size();
  idx.stats_.n_fallback = fallback_set.size();
  idx.stats_.n_blocks = T.size();
  if (opt.retain_reference) idx.reference_ = std::move(bcells);
  idx.stats_.build_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return idx;
}

void TriStateIndex::reflatten(const BoundaryStore::Options& opt) {
  if (reference_.empty() && stats_.n_boundary != 0)
    throw std::logic_error("TriStateIndex::reflatten cần dựng với retain_reference = true");
  store_ = BoundaryStore::build(reference_, opt);
  fast_ = FastBoundaryStore();
  opts_.layout = layout_ = StoreLayout::Compact;
  opts_.store = opt;
}

void TriStateIndex::reflatten(const FastBoundaryStore::Options& opt) {
  if (reference_.empty() && stats_.n_boundary != 0)
    throw std::logic_error("TriStateIndex::reflatten cần dựng với retain_reference = true");
  fast_ = FastBoundaryStore::build(reference_, opt);
  store_ = BoundaryStore();
  opts_.layout = layout_ = StoreLayout::Fast;
  opts_.fast = opt;
}

TriStateMemory TriStateIndex::memory_report() const {
  TriStateMemory m;
  m.blocks = blocks_.bytes();
  m.fallback = fallback_.bytes();
  if (layout_ == StoreLayout::Fast) {
    m.fast = fast_.memory();
    m.store.recs = m.fast.recs;
    m.store.edges = m.fast.edges;
    m.store.cells = m.fast.cells;
    m.store.slots = m.fast.ext_slots;
    m.store.real_edges = m.fast.real_edges;
    m.store.bp_count = m.fast.pseudo_edges;
  } else {
    m.store = store_.memory();
  }
  return m;
}

CellState TriStateIndex::state_of(CellId c) const {
  const CellBlockTable::Entry* e = blocks_.find(codec_.key(c));
  if (!e) return CellState::Out;
  const std::uint64_t bit = std::uint64_t{1} << codec_.local(c);
  if ((e->in_mask & bit) != 0) return CellState::In;
  if ((e->bnd_mask & bit) != 0) return CellState::Boundary;
  if ((e->in_mask & CellBlockTable::kFallbackBit) != 0 && fallback_.contains(c)) return CellState::Fallback;
  return CellState::Out;
}

std::size_t TriStateIndex::boundary_index_of(CellId c) const {
  const CellBlockTable::Entry* e = blocks_.find(codec_.key(c));
  if (!e) return kNoBoundary;
  const std::uint64_t bit = std::uint64_t{1} << codec_.local(c);
  if ((e->bnd_mask & bit) == 0) return kNoBoundary;
  return e->rank_base + static_cast<std::size_t>(__builtin_popcountll(e->bnd_mask & (bit - 1)));
}

bool TriStateIndex::boundary_box(CellId c, BBox& out) const {
  const std::size_t k = boundary_index_of(c);
  if (k == kNoBoundary) return false;
  if (layout_ == StoreLayout::Fast) {
    const FastBoundaryStore::Rec& r = fast_.rec(k);
    out = {r.xmin, r.ymin, r.xmax, r.ymax};
  } else {
    const BoundaryRec& r = store_.rec(k);
    out = {r.xmin, r.ymin, r.xmax, r.ymax};
  }
  return true;
}

bool TriStateIndex::contains(Point p, QueryPath* path) const {
  CellId c = 0;
  if (!encode(p, res_, c)) c = 0;
  return contains_cell(p, c, path);
}

void TriStateIndex::contains_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out,
                                   QueryPath* paths, bool use_vec_encoder, EncodeStats* stats) const {
  dispatch_batch(lon, lat, n, out, paths, use_vec_encoder, stats, nullptr);
}

void TriStateIndex::contains_batch_cells(const double* lon, const double* lat, const CellId* cells, std::size_t n,
                                         std::uint8_t* out, QueryPath* paths) const {
  dispatch_batch(lon, lat, n, out, paths, true, nullptr, cells);
}

void TriStateIndex::contains_batch_mt(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, unsigned threads,
                                      std::size_t chunk) const {
  parallel_chunks(n, chunk, threads, [&](unsigned, std::size_t a, std::size_t b) {
    dispatch_batch(lon + a, lat + a, b - a, out + a, nullptr, true, nullptr, nullptr);
  });
}

void TriStateIndex::dispatch_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, QueryPath* paths,
                                   bool use_vec_encoder, EncodeStats* stats, const CellId* pre) const {
  if (opts_.batch == BatchMode::Simple) return batch_simple(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
  if (layout_ == StoreLayout::Fast) {
    switch (fast_.options().head) {
      case HeadPath::Lean:
        if (paths == nullptr) return batch_staged<true, false, HeadPath::Lean>(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
        break;  // thống kê QueryPath: qua query_head
      case HeadPath::Call: return batch_staged<true, false, HeadPath::Call>(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
      case HeadPath::Inline: break;
    }
    return batch_staged<true, false, HeadPath::Inline>(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
  }
  return batch_staged<false>(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
}

// Pha 3: từng điểm một, prefetch bảng khối trước 12 điểm.
void TriStateIndex::batch_simple(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, QueryPath* paths,
                                 bool use_vec_encoder, EncodeStats* stats, const CellId* pre) const {
  constexpr std::size_t kBlock = 1024;
  constexpr std::size_t kAhead = 12;  // khoảng cách prefetch (điểm) cho bảng khối
  CellId cells_buf[kBlock];
  for (std::size_t base = 0; base < n; base += kBlock) {
    const std::size_t m = std::min(kBlock, n - base);
    const CellId* cells = cells_buf;
    if (pre != nullptr) {
      cells = pre + base;
    } else if (use_vec_encoder) {
      enc_->encode(lon + base, lat + base, m, cells_buf, stats);
    } else {
      for (std::size_t k = 0; k < m; ++k) {
        CellId c = 0;
        if (!encode({lon[base + k], lat[base + k]}, res_, c)) c = 0;
        cells_buf[k] = c;
      }
    }
    for (std::size_t k = 0; k < std::min(kAhead, m); ++k)
      if (cells[k] != 0) blocks_.prefetch(codec_.key(cells[k]));
    for (std::size_t k = 0; k < m; ++k) {
      if (k + kAhead < m && cells[k + kAhead] != 0) blocks_.prefetch(codec_.key(cells[k + kAhead]));
      out[base + k] = contains_cell({lon[base + k], lat[base + k]}, cells[k], paths ? &paths[base + k] : nullptr);
    }
  }
}

// Pha 4: pipeline nhiều tầng theo khúc. Mỗi tầng chạy hết khúc rồi mới sang tầng sau, nên mọi yêu cầu prefetch của tầng
// trước đã được phát ra liên tiếp (độ song song bộ nhớ cao) và dữ liệu về kịp khi tầng sau cần:
//   0 encode cả khúc  ->  A prefetch bảng khối  ->  B tra bảng (Cin/Cout xong; ô biên: prefetch bản ghi)
//   ->  C đầu truy vấn ô biên (hộp, Stage 1, Stage 2 cho ô <= 2 cạnh; ô nhiều cạnh: prefetch SoA)  ->  D Stage 2 SIMD.
// Trên dữ liệu ngẫu nhiên, chi phí chính là dự đoán nhánh sai (mỗi lần ~20 chu kỳ), nên tầng B và C không rẽ nhánh theo
// dữ liệu: ô không có trong bảng trả về một entry rỗng thay vì nullptr, danh sách ô biên được nén bằng `np += is_boundary`,
// và kết quả Out/In được dùng trực tiếp làm giá trị 0/1; chỉ các trường hợp hiếm (encode lỗi, ô Fallback, vi phạm hộp,
// ô nhiều cạnh) mới rẽ nhánh — và chúng gần như luôn không xảy ra nên được dự đoán đúng.
//
// kProf (chỉ dùng để đo, §12.3): đọc bộ đếm ở ranh giới mỗi tầng và cộng dồn vào *prof; bản thường (kProf = false) không đổi.
// kHead (§12.4): đường của tầng C — Call = query_head_call (lời gọi hàm thật, như §12.3), Inline = query_head, Lean = head_lean (chỉ khi
// paths == nullptr).
template <bool kFast, bool kProf, HeadPath kHead>
void TriStateIndex::batch_staged(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, QueryPath* paths,
                                 bool use_vec_encoder, EncodeStats* stats, const CellId* pre, StageProfile* prof) const {
  constexpr std::size_t kChunk = 256;
  struct Pend {
    std::uint32_t i, k;
  };
  struct PendScan {  // ô nhiều cạnh: lát cắt SoA phải quét (danh sách đầy đủ của ô hoặc của ô con chứa p)
    std::uint32_t i;
    FastBoundaryStore::Scan s;
  };
  static const CellBlockTable::Entry kEmpty{};
  CellId cells_buf[kChunk];
  CellBlockTable::Probe probes[kChunk];
  Pend pend[kChunk];
  PendScan pend2[kChunk];
  [[maybe_unused]] std::uint64_t mark[StageProfile::kCounters] = {};
  for (std::size_t base = 0; base < n; base += kChunk) {
    const std::size_t m = std::min(kChunk, n - base);
    if constexpr (kProf) stage_mark(prof, mark);
    const CellId* cells = cells_buf;
    if (pre != nullptr) {
      cells = pre + base;
    } else if (use_vec_encoder) {
      enc_->encode(lon + base, lat + base, m, cells_buf, stats);
    } else {
      for (std::size_t i = 0; i < m; ++i) {
        CellId c = 0;
        if (!encode({lon[base + i], lat[base + i]}, res_, c)) c = 0;
        cells_buf[i] = c;
      }
    }
    if constexpr (kProf) stage_lap(prof, mark, StageProfile::kEnc);
    // A: băm một lần và prefetch nhóm điều khiển của bảng khối cho cả khúc
    for (std::size_t i = 0; i < m; ++i) {
      probes[i] = blocks_.probe_of(codec_.key(cells[i]));  // id 0 -> khóa 0: vô hại
      blocks_.prefetch(probes[i]);
    }
    if constexpr (kProf) stage_lap(prof, mark, StageProfile::kProbe);
    // (Đã thử thêm tầng A2: quét nhóm điều khiển rồi prefetch dòng Entry trước khi xác nhận khóa. Không có lợi: chậm hơn 12% ở
    //  VNM res 9, hòa ở CAN res 8, vì thêm một lượt duyệt khúc và dữ liệu trung gian; truy vấn trực tiếp ở tầng B tốt hơn.)

    // B: tra bảng khối
    std::size_t np = 0;
    if (paths == nullptr) {
      for (std::size_t i = 0; i < m; ++i) {
        const CellId c = cells[i];
        const CellBlockTable::Entry* e = blocks_.find(probes[i], codec_.key(c));  // id 0 -> khóa 0 -> không thấy
        e = e != nullptr ? e : &kEmpty;
        const std::uint64_t bit = std::uint64_t{1} << codec_.local(c);
        const bool in = (e->in_mask & bit) != 0, bnd = (e->bnd_mask & bit) != 0;
        const std::size_t k = e->rank_base + static_cast<std::size_t>(__builtin_popcountll(e->bnd_mask & (bit - 1)));
        out[base + i] = in ? 1 : 0;
        const std::size_t kk = bnd ? k : 0;  // ô không biên: prefetch bản ghi 0 (luôn nằm trong cache)
        if constexpr (kFast) fast_.prefetch(kk);
        else store_.prefetch(kk);
        pend[np] = {static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(k)};
        np += bnd ? 1 : 0;
        if (__builtin_expect(c == 0 || (e->in_mask & CellBlockTable::kFallbackBit) != 0, 0)) {  // hiếm
          const Point p{lon[base + i], lat[base + i]};
          if (c == 0 || (!in && !bnd && fallback_.contains(c))) out[base + i] = pip_->contains(p) ? 1 : 0;
        }
      }
    } else {  // đường có thống kê QueryPath: giữ dạng rẽ nhánh cho dễ đọc (không dùng khi đo tốc độ)
      for (std::size_t i = 0; i < m; ++i) {
        const Point p{lon[base + i], lat[base + i]};
        QueryPath* path = &paths[base + i];
        const CellId c = cells[i];
        if (c == 0) {
          *path = QueryPath::Fallback;
          out[base + i] = pip_->contains(p) ? 1 : 0;
          continue;
        }
        const CellBlockTable::Entry* e = blocks_.find(probes[i], codec_.key(c));
        if (e == nullptr) {
          *path = QueryPath::Miss;
          out[base + i] = 0;
          continue;
        }
        const std::uint64_t bit = std::uint64_t{1} << codec_.local(c);
        if ((e->in_mask & bit) != 0) {
          *path = QueryPath::Interior;
          out[base + i] = 1;
          continue;
        }
        if ((e->bnd_mask & bit) != 0) {
          const std::size_t k = e->rank_base + static_cast<std::size_t>(__builtin_popcountll(e->bnd_mask & (bit - 1)));
          if constexpr (kFast) fast_.prefetch(k);
          else store_.prefetch(k);
          pend[np++] = {static_cast<std::uint32_t>(i), static_cast<std::uint32_t>(k)};
          continue;
        }
        if ((e->in_mask & CellBlockTable::kFallbackBit) != 0 && fallback_.contains(c)) {
          *path = QueryPath::Fallback;
          out[base + i] = pip_->contains(p) ? 1 : 0;
          continue;
        }
        *path = QueryPath::Miss;
        out[base + i] = 0;
      }
    }
    if constexpr (kProf) stage_lap(prof, mark, StageProfile::kTable);

    // C: đầu truy vấn ô biên. Kết quả 0/1 dùng trực tiếp; >= 2 là trường hợp hiếm.
    std::size_t n2 = 0;
    for (std::size_t j = 0; j < np; ++j) {
      const std::size_t i = pend[j].i, k = pend[j].k;
      const Point p{lon[base + i], lat[base + i]};
      QueryPath* path = paths ? &paths[base + i] : nullptr;
      if constexpr (kFast) {
        FastBoundaryStore::Scan sc;
        FastBoundaryStore::Step step;
        if constexpr (kHead == HeadPath::Lean) step = fast_.head_lean(k, p, &sc);
        else if constexpr (kHead == HeadPath::Call) step = fast_.query_head_call(k, p, path, &sc);
        else step = fast_.query_head(k, p, path, &sc);
        const unsigned s = static_cast<unsigned>(step);
        if (__builtin_expect(s < 2U, 1)) {
          out[base + i] = static_cast<std::uint8_t>(s);
        } else if (step == FastBoundaryStore::Step::BoxViolation) {
          out[base + i] = pip_->contains(p) ? 1 : 0;
        } else {  // NeedExt: ô nhiều cạnh
          fast_.prefetch_scan(sc);
          pend2[n2++] = {static_cast<std::uint32_t>(i), sc};
        }
      } else {
        const auto res = store_.query(k, p, path);
        const unsigned s = static_cast<unsigned>(res);
        out[base + i] = __builtin_expect(s < 2U, 1) ? static_cast<std::uint8_t>(s) : (pip_->contains(p) ? 1 : 0);
      }
    }
    if constexpr (kProf) stage_lap(prof, mark, StageProfile::kHead);

    // D: Stage 2 SIMD cho các ô nhiều cạnh (lát cắt đã chọn ở C)
    if constexpr (kFast) {
      for (std::size_t j = 0; j < n2; ++j) {
        const std::size_t i = pend2[j].i;
        out[base + i] = fast_.stage2_scan(pend2[j].s, {lon[base + i], lat[base + i]}) ? 1 : 0;
      }
    }
    if constexpr (kProf) {
      stage_lap(prof, mark, StageProfile::kScan);
      prof->points += m;  // phần đếm dưới đây nằm ngoài mọi tầng (không tính vào thời gian)
      prof->boundary += np;
      prof->ext += n2;
      for (std::size_t j = 0; j < n2; ++j) prof->ext_slots += pend2[j].s.n;
    }
  }
}

void TriStateIndex::contains_batch_profiled(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, StageProfile& prof,
                                            const CellId* cells) const {
  if (layout_ != StoreLayout::Fast) throw std::logic_error("contains_batch_profiled: chỉ hỗ trợ layout Fast");
  switch (fast_.options().head) {
    case HeadPath::Call: batch_staged<true, true, HeadPath::Call>(lon, lat, n, out, nullptr, true, nullptr, cells, &prof); break;
    case HeadPath::Inline: batch_staged<true, true, HeadPath::Inline>(lon, lat, n, out, nullptr, true, nullptr, cells, &prof); break;
    case HeadPath::Lean: batch_staged<true, true, HeadPath::Lean>(lon, lat, n, out, nullptr, true, nullptr, cells, &prof); break;
  }
}

void TriStateIndex::contains_batch(const Point* pts, std::size_t n, std::uint8_t* out, QueryPath* paths,
                                   bool use_vec_encoder, EncodeStats* stats) const {
  constexpr std::size_t kBlock = 1024;
  double lon[kBlock], lat[kBlock];
  for (std::size_t base = 0; base < n; base += kBlock) {
    const std::size_t m = std::min(kBlock, n - base);
    for (std::size_t k = 0; k < m; ++k) {
      lon[k] = pts[base + k].x;
      lat[k] = pts[base + k].y;
    }
    contains_batch(lon, lat, m, out + base, paths ? paths + base : nullptr, use_vec_encoder, stats);
  }
}

bool TriStateIndex::contains_cell(Point p, CellId c, QueryPath* path) const {
  auto set_path = [&](QueryPath q) {
    if (path) *path = q;
  };
  if (c == 0) {
    set_path(QueryPath::Fallback);
    return pip_->contains(p);
  }
  const CellBlockTable::Entry* e = blocks_.find(codec_.key(c));
  if (e == nullptr) {
    set_path(QueryPath::Miss);
    return false;
  }
  const std::uint64_t bit = std::uint64_t{1} << codec_.local(c);
  if ((e->in_mask & bit) != 0) {
    set_path(QueryPath::Interior);
    return true;
  }
  if ((e->bnd_mask & bit) != 0) {
    const std::size_t k = e->rank_base + static_cast<std::size_t>(__builtin_popcountll(e->bnd_mask & (bit - 1)));
    switch (query_boundary(k, p, path)) {
      case BoundaryStore::Result::In: return true;
      case BoundaryStore::Result::Out: return false;
      case BoundaryStore::Result::BoxViolation: return pip_->contains(p);  // δ không đủ: rơi về exact toàn đa giác
    }
  }
  if ((e->in_mask & CellBlockTable::kFallbackBit) != 0 && fallback_.contains(c)) {
    set_path(QueryPath::Fallback);
    return pip_->contains(p);
  }
  set_path(QueryPath::Miss);
  return false;
}

}  // namespace pip
