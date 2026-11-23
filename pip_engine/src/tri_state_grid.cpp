#include "pip/dggs/tri_state_grid.hpp"

#include <h3api.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <vector>

#include "pip/core/exact_predicates.hpp"
#include "pip/core/stage_profile.hpp"
#include "pip/dggs/delta_bound.hpp"
#include "pip/dggs/edge_sampling.hpp"
#include "pip/dggs/interior_flood.hpp"
#include "pip/dggs/resolution_advisor.hpp"

namespace pip {
namespace {

constexpr double kPi = 3.14159265358979323846;
constexpr double kDeg2Rad = kPi / 180.0;
constexpr double kRad2Deg = 180.0 / kPi;

constexpr std::size_t kStagedChunk = 256;  // khúc của batch_staged
constexpr std::array<std::uint32_t, kStagedChunk> kIota = [] {
  std::array<std::uint32_t, kStagedChunk> a{};
  for (std::uint32_t i = 0; i < kStagedChunk; ++i) a[i] = i;
  return a;
}();
// Lưới thô (§17): khúc nào giải quyết dưới 20% số điểm thì bỏ lưới thô trong vài khúc kế (nó chỉ tốn thêm ~25 chu kỳ / điểm khi điểm hầu hết
// sát biên) rồi thử lại một khúc; mỗi lần thử lại vẫn thất bại thì khoảng bỏ gấp đôi (kCoarseSkipMin → kCoarseSkipMax khúc), thành công thì về
// kCoarseSkipMin. Hết quãng bỏ qua, chi phí thăm dò dưới 0.1% với dữ liệu hoàn toàn sát biên.
constexpr std::size_t kCoarseSkipMin = 16, kCoarseSkipMax = 256;
// Bộ lọc hộp bao (§27, 2A): khúc đầy có ≥ 75% điểm trong hộp bao (dữ liệu dày: nén không lợi) thì bỏ bộ lọc kBoxSkipMin → kBoxSkipMax khúc
// (gấp đôi mỗi lần thử lại vẫn dày), khúc thưa đưa khoảng bỏ về kBoxSkipMin.
constexpr std::size_t kBoxSkipMin = 16, kBoxSkipMax = 256;

// §19: miền tọa độ của đường ô. Ngoài miền (kinh độ ngoài [-180, 180], vĩ độ ngoài [-90, 90], NaN) H3 vẫn mã hóa được nhưng cho ô của
// MỘT ĐIỂM KHÁC (kinh độ bị quấn: 196° thành -164°), trong khi vị từ exact, GEOS và PolygonJoin xét điểm phẳng (lon, lat) gốc. Vì vậy mọi
// đường mã hóa trả ô 0 cho điểm ngoài miền (encoder vector: cờ miền trong kernel, không tốn thêm lệnh; libh3: hàm encode dưới đây), và ô 0
// đi đường exact toàn đa giác trên tọa độ gốc — đáp án không phụ thuộc đường đi.
inline bool valid_lonlat(double x, double y) { return x >= -180.0 && x <= 180.0 && y >= -90.0 && y <= 90.0; }

bool encode(Point p, int res, CellId& out) {
  if (!valid_lonlat(p.x, p.y)) return false;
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

// delta < 0 (mặc định, §19): hộp cung chính xác của vùng ô (cell_box_deg). delta >= 0: cách của §1–§18 — hộp các đỉnh nới đều δ.
// Mọi bố cục dùng cùng hộp đã nới tới dạng biểu diễn được của bản ghi Succinct (§21: góc double + bề rộng float, nới ≤ 1 ulp float của
// bề rộng), nên ba bố cục có cùng ô biên, cùng tập cạnh.
CellInfo make_info_raw(CellId c, double delta, bool prefix);
CellInfo make_info(CellId c, double delta, bool prefix) {
  CellInfo info = make_info_raw(c, delta, prefix);
  if (!info.wrap) info.box = SuccinctBoundaryStore::representable(info.box);
  return info;
}
CellInfo make_info_raw(CellId c, double delta, bool prefix) {
  CellInfo info;
  if (delta < 0.0) {
    info.wrap = prefix ? !prefix_box_deg(c, info.box) : !cell_box_deg(c, info.box);  // §29: vùng tiền tố
    return info;
  }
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
//
// §16.6: (a) chỉ thử các tiểu ô mà hộp bao của cạnh (± m) có thể chạm — tiểu ô khác chắc chắn không giao cạnh, đúng như phép thử đầy
// đủ trước đây; (b) các tiểu ô KHÔNG chạm cạnh nào và kề nhau (4 hướng) chồng lên nhau một dải rộng 2m nên hợp của chúng là một vùng liên
// thông không giao biên đa giác ⇒ cùng trạng thái: mỗi thành phần liên thông chỉ cần MỘT phép contains thay vì một phép cho mỗi tiểu ô.
constexpr std::uint64_t kCol0 = 0x0101010101010101ULL, kCol7 = 0x8080808080808080ULL;

std::uint64_t grow4(std::uint64_t m) {
  return m | ((m << 1) & ~kCol0) | ((m >> 1) & ~kCol7) | (m << 8) | (m >> 8);
}

void compute_masks(BoundaryCell& bc) {
  const BBox& B = bc.set.box;
  const double w = (B.xmax - B.xmin) / 8.0, h = (B.ymax - B.ymin) / 8.0;
  const double m = std::max(1e-9 * std::max(B.xmax - B.xmin, B.ymax - B.ymin), 1e-12);
  auto sub_rect = [&](int u, int v) {
    BBox r{B.xmin + u * w, B.ymin + v * h, B.xmin + (u + 1) * w, B.ymin + (v + 1) * h};
    r.xmin = (u == 0) ? B.xmin : r.xmin - m;
    r.xmax = (u == 7) ? B.xmax : r.xmax + m;
    r.ymin = (v == 0) ? B.ymin : r.ymin - m;
    r.ymax = (v == 7) ? B.ymax : r.ymax + m;
    return r;
  };
  auto range = [](double lo, double hi, double o, double step, int& i0, int& i1) {  // chỉ số tiểu ô (±1 cho sai số làm tròn), kẹp 0..7
    i0 = std::clamp(static_cast<int>(std::floor((lo - o) / step)) - 1, 0, 7);
    i1 = std::clamp(static_cast<int>(std::floor((hi - o) / step)) + 1, 0, 7);
  };
  std::uint64_t touched = 0;
  for (const Edge& e : bc.set.edges) {
    int u0, u1, v0, v1;
    range(e.x0 - m, e.x1 + m, B.xmin, w, u0, u1);
    range(std::min(e.y0, e.y1) - m, std::max(e.y0, e.y1) + m, B.ymin, h, v0, v1);
    for (int v = v0; v <= v1; ++v)
      for (int u = u0; u <= u1; ++u) {
        const std::uint64_t bit = std::uint64_t{1} << (v * 8 + u);
        if ((touched & bit) == 0 && segment_intersects_rect({e.x0, e.y0}, {e.x1, e.y1}, sub_rect(u, v))) touched |= bit;
      }
  }
  std::uint64_t remaining = ~touched;
  while (remaining != 0) {
    const int seed = __builtin_ctzll(remaining);
    std::uint64_t comp = std::uint64_t{1} << seed;
    for (;;) {
      const std::uint64_t next = grow4(comp) & remaining;
      if (next == comp) break;
      comp = next;
    }
    remaining &= ~comp;
    const int u = seed & 7, v = seed >> 3;
    const Point c{((B.xmin + u * w) + (B.xmin + (u + 1) * w)) / 2.0, ((B.ymin + v * h) + (B.ymin + (v + 1) * h)) / 2.0};  // như trước: tâm ô con chưa nới
    (bc.set.contains(c) ? bc.m_in : bc.m_out) |= comp;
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
  auto lap_t = t0;
  auto lap = [&lap_t](double& acc) {
    const auto t = std::chrono::steady_clock::now();
    acc = std::chrono::duration<double>(t - lap_t).count();
    lap_t = t;
  };
  if (res == -1) {
    AdvisorOptions ao;
    ao.expected_points = opt.auto_expected_points;
    ao.build_threads = opt.build_threads;
    ao.query_threads = opt.auto_query_threads;
    ao.ram_budget_bytes = opt.auto_ram_budget_bytes;
    res = advise_resolution(measure_shape(poly), ao).res;
  }
  if (res < 0 || res > 15) throw std::invalid_argument("TriStateIndex::build: res phải là -1 (tự chọn) hoặc trong [0, 15]");
  TriStateIndex idx;
  idx.poly_ = &poly;
  idx.res_ = res;
  idx.pip_ = std::make_unique<AcceleratedPip>(poly);
  idx.enc_ = std::make_unique<H3VecEncoder>(res, opt.encoder_backend, opt.encoder_digits);
  idx.opts_ = opt;
  idx.layout_ = opt.layout;
  idx.codec_ = CellBlockCodec(res);
  idx.poly_box_ = poly.bbox();
  idx.bbox_on_ = opt.bbox_filter;
  const CellBlockCodec& codec = idx.codec_;
  const AcceleratedPip& pip = *idx.pip_;
  BuildStats::Phases& ph = idx.stats_.phase;
  const double delta = opt.delta_deg >= 0.0 ? opt.delta_deg : -1.0;  // < 0: hộp cung chính xác (§19)
  if (opt.prefix_cells && delta >= 0.0) throw std::invalid_argument("TriStateIndex::build: prefix_cells cần delta_deg < 0 (hộp chứng minh được)");
  const bool prefix = opt.prefix_cells;
  lap(ph.init);
  idx.stats_.res = res;
  idx.stats_.delta_deg = delta;

  double edge_km = 0.0;
  getHexagonEdgeLengthAvgKm(res, &edge_km);
  // Tính đúng (§30) chỉ đòi tìm ĐỦ mọi ô mà cạnh đi qua VÙNG của ô — lục giác (cộng độ nới số học rất nhỏ), hoặc đa giác 12 cạnh bán kính
  // đỉnh ρR / cos 15° ≈ 1.09 R của vùng tiền tố §29. Ô không được thăm thì pha 3 gán In / Out bằng PiP exact tại tâm ô rồi lan qua ô kề không
  // phải ô biên: đúng khi vùng của nó không chạm cạnh. Ô chỉ có HỘP lon/lat chạm cạnh (góc hộp; hộp rất rộng ở vĩ độ cao) mà bị bỏ sót vẫn cho
  // đáp án đúng. Cạnh đi vào vùng của ô q tại x; mẫu gần x nhất cách x ≤ nửa bước (edge_sample_segments: khoảng cách mẫu ≤ bước trên mặt
  // cầu); tâm ô của mẫu cách mẫu ≤ R. Tâm ô ngoài vòng 1 cách ≥ 3 R (vòng 2 gần nhất), nên đủ khi 1.09 R + nửa bước + R < 3 R, tức bước
  // < 1.8 R: bước 0.25 / 0.125 cạnh trung bình dư ≥ 5 lần kể cả ở ô H3 nhỏ hơn trung bình ~1.4 lần. Test BuilderCompleteness (cạnh dài ở vĩ
  // độ 60–88.8°): bước 2 cạnh trung bình vẫn 0 ô sót; 4 cạnh thì sót ô và sai đáp án. Vùng tiền tố giữ bước 0.125 (chỉ thêm chi phí dựng).
  const double step_km = (prefix ? 0.125 : 0.25) * edge_km;

  // ---- 1. Rasterization bảo toàn: mọi ô mà cạnh đa giác chạm tới (hộp ô nới δ) ----------
  // §16.6: mẫu của mỗi cạnh được mã hóa MỘT lượt bằng encoder vector (cho id giống hệt latLngToCell), và mỗi cạnh nhớ các ô đã xét
  // (một ô đã xét với cùng đoạn cho cùng kết quả: hoặc đã là ô biên / Fallback, hoặc không giao ⇒ bỏ qua loại trừ chính xác).
  // §18: các cạnh độc lập nhau — tập ô biên / Fallback là HỢP của kết quả từng cạnh (một ô thuộc tập hay không chỉ phụ thuộc cạnh và ô đó,
  // không phụ thuộc thứ tự), nên chia cạnh cho các luồng, mỗi luồng giữ tập / bộ đệm hộp ô riêng rồi hợp lại: chỉ mục thu được giống hệt.
  constexpr std::size_t kSeen = 64;
  constexpr std::size_t kEdgeChunk = 64;  // cạnh mỗi khúc: ~1 ms việc, đủ lớn để chi phí lấy khúc không đáng kể
  constexpr std::size_t kCellChunk = 32;  // ô biên mỗi khúc ở pha 2
  // §27 (2B): bộ đệm hộp ô là bảng băm phẳng CellId → chỉ số trong `infos` (thay std::unordered_map: không cấp phát từng nút), và mẫu của cả
  // khúc kEdgeChunk cạnh được mã hóa trong MỘT lời gọi encoder (cạnh ngắn chỉ có 2–4 mẫu, gọi riêng từng cạnh thì lane SIMD bỏ trống).
  struct RasterWorker {
    CellHash bset{1024}, fset{16};
    std::vector<std::pair<CellId, BBox>> boxes;  // (ô biên, hộp nới δ), theo thứ tự chèn vào bset
    CellHash cache{1024};                        // ô → chỉ số trong infos
    std::vector<CellInfo> infos;
    std::vector<double> sx, sy;
    std::vector<CellId> scell;
    std::vector<std::size_t> off;  // mẫu của cạnh thứ t trong khúc: [off[t], off[t + 1])
    std::size_t samples = 0;
  };
  std::vector<Edge> edges;
  for_each_edge(poly, [&](const Edge& e) { edges.push_back(e); });
  std::vector<RasterWorker> workers(std::min<std::size_t>(resolve_threads(opt.build_threads), (edges.size() + kEdgeChunk - 1) / kEdgeChunk + 1));
  parallel_chunks(edges.size(), kEdgeChunk, opt.build_threads, [&](unsigned w, std::size_t e0, std::size_t e1) {
    RasterWorker& W = workers[w];
    auto info_of = [&](CellId c) -> const CellInfo& {
      if (const std::uint32_t* k = W.cache.find(c)) return W.infos[*k];
      W.cache.insert(c, static_cast<std::uint32_t>(W.infos.size()));
      W.infos.push_back(make_info(c, delta, prefix));
      return W.infos.back();
    };
    W.sx.clear();
    W.sy.clear();
    W.off.assign(1, 0);
    for (std::size_t ei = e0; ei < e1; ++ei) {
      const Edge& e = edges[ei];
      const Point a{e.x0, e.y0}, b{e.x1, e.y1};
      const int n = edge_sample_segments(a, b, step_km);
      for (int i = 0; i <= n; ++i) {
        const double t = static_cast<double>(i) / n;
        W.sx.push_back(a.x + t * (b.x - a.x));
        W.sy.push_back(a.y + t * (b.y - a.y));
      }
      W.off.push_back(W.sx.size());
    }
    W.scell.resize(W.sx.size());
    idx.enc_->encode(W.sx.data(), W.sy.data(), W.sx.size(), W.scell.data());
    W.samples += W.sx.size();
    for (std::size_t ei = e0; ei < e1; ++ei) {
      const Edge& e = edges[ei];
      const Point a{e.x0, e.y0}, b{e.x1, e.y1};
      CellId seen[kSeen] = {};
      std::size_t n_seen = 0;
      CellId last = 0;
      for (std::size_t s = W.off[ei - e0]; s < W.off[ei - e0 + 1]; ++s) {
        const CellId c = W.scell[s];
        if (c == 0 || c == last) continue;
        last = c;
        // Mọi ô mà cạnh chạm nằm trong vòng-1 quanh ô của mẫu gần nhất (khoảng cách mẫu ≪ bán kính trong ô).
        Ring ring = neighbors1(c);
        ring.c[ring.n++] = c;
        for (int r = 0; r < ring.n; ++r) {
          const CellId q = ring.c[r];
          if (std::find(seen, seen + std::min(n_seen, kSeen), q) != seen + std::min(n_seen, kSeen)) continue;
          seen[n_seen++ % kSeen] = q;
          if (W.bset.contains(q) || W.fset.contains(q)) continue;
          const CellInfo& info = info_of(q);
          if (info.wrap) {
            W.fset.insert(q, 1);
            continue;
          }
          if (segment_intersects_rect(a, b, info.box) && W.bset.insert(q, 1)) W.boxes.emplace_back(q, info.box);
        }
      }
    }
  });
  std::vector<Edge>().swap(edges);

  // Hợp kết quả các luồng. Một luồng: dùng thẳng tập của nó.
  CellHash boundary_set(1024), fallback_set(16);
  std::vector<std::pair<CellId, BBox>> bboxes;
  for (RasterWorker& W : workers) {
    idx.stats_.n_raster_samples += W.samples;
    idx.stats_.n_cell_infos += W.cache.size();  // nhiều luồng: tổng các bộ đệm riêng (một ô có thể được tính ở nhiều luồng)
    if (&W == &workers.front()) {
      boundary_set = std::move(W.bset);
      fallback_set = std::move(W.fset);
      bboxes = std::move(W.boxes);
    } else {
      W.bset.for_each([&](CellId c, std::uint32_t v) { boundary_set.insert(c, v); });
      W.fset.for_each([&](CellId c, std::uint32_t v) { fallback_set.insert(c, v); });
      bboxes.insert(bboxes.end(), W.boxes.begin(), W.boxes.end());
    }
    W.cache = CellHash();  // giải phóng bộ đệm hộp ô trước khi lan truyền vùng trong
    std::vector<CellInfo>().swap(W.infos);
  }
  std::sort(bboxes.begin(), bboxes.end(), [](const auto& l, const auto& r) { return l.first < r.first; });  // thứ tự id = thứ tự (khối, ô con): nền của chỉ số k
  bboxes.erase(std::unique(bboxes.begin(), bboxes.end(), [](const auto& l, const auto& r) { return l.first == r.first; }), bboxes.end());
  workers.clear();
  lap(ph.raster);

  // ---- 2. Ô biên: danh sách cạnh, breakpoints, mặt nạ Stage 1 (dạng AoS lúc dựng) ----------------
  // Mỗi ô biên độc lập (chỉ đọc chỉ mục cạnh theo x, ghi vào phần tử riêng), nên chia ô cho các luồng.
  const EdgeXIndex& xi = pip.index();
  std::vector<CellId> bids(bboxes.size());
  for (std::size_t i = 0; i < bboxes.size(); ++i) bids[i] = bboxes[i].first;
  std::vector<BoundaryCell> bcells(bboxes.size());
  // §27 (2B): mặt nạ Stage 1 chỉ tính khi bố cục đích đọc chúng (ô không dùng mặt nạ giữ 0 — không đường truy vấn nào đọc tới) hoặc khi giữ
  // bản tham chiếu (reflatten sang bố cục khác cần mặt nạ đầy đủ). Succinct chỉ đọc mặt nạ của ô > 2 khe; Fast (Stage1 != Off) và Compact
  // (stage1) đọc mặt nạ mọi ô.
  auto needs_masks = [&](const BoundaryCell& bc) {
    if (opt.retain_reference) return true;
    switch (opt.layout) {
      case StoreLayout::Succinct: return opt.succinct.stage1 && bc.set.edges.size() + bc.set.breakpoints.size() > 2;
      case StoreLayout::Fast: return opt.fast.stage1 != Stage1Mode::Off;
      case StoreLayout::Compact: return opt.store.stage1;
    }
    return true;
  };
  parallel_chunks(bboxes.size(), kCellChunk, opt.build_threads, [&](unsigned, std::size_t a, std::size_t b) {
    for (std::size_t i = a; i < b; ++i) {
      BoundaryCell& bc = bcells[i];
      bc.id = bboxes[i].first;
      bc.set = BBoxEdgeSet(bboxes[i].second);
      xi.query(bc.set.box.xmin, bc.set.box.xmax, [&](const Edge& e) { bc.set.add_edge(e); });
      bc.set.finalize();
      bc.center_in = bc.set.contains(cell_center(bc.id));  // §16.6: tập cạnh của hộp ô (tâm nằm trong hộp), không cần PiP toàn đa giác
      if (needs_masks(bc)) compute_masks(bc);
    }
  });
  std::vector<std::pair<CellId, BBox>>().swap(bboxes);
  lap(ph.bcells);

  // ---- 3. Phân loại phần còn lại theo thành phần liên thông: ghi thẳng vào bảng khối -----------------
  CellBlockTable& T = idx.blocks_;
  T = CellBlockTable(1024);
  std::size_t n_in = 0;
  // §28: loang theo khối có chi phí cố định ~0.25 ms mỗi lần dựng (bảng kề 49 ô, 12 khối tổ tiên ngũ giác luôn xử lý từng ô) — nhỏ với đa giác
  // cỡ quốc gia nhưng chiếm phần lớn khi dựng hàng chục nghìn đa giác nhỏ (khối phố NYC). Hộp bao chứa < kSmallFloodCells ô thì loang từng ô:
  // hai cách cho chỉ mục GIỐNG HỆT (§16.5, test InteriorFlood.BlocksEqualCells*), chỉ khác tốc độ.
  constexpr double kSmallFloodCells = 1024.0;
  const bool small_poly = [&] {
    const BBox bb = poly.bbox();
    double area = 0.0;
    getHexagonAreaAvgKm2(res, &area);
    const double box_km2 = (bb.xmax - bb.xmin) * 111.32 * (bb.ymax - bb.ymin) * 111.32 * std::cos(0.5 * (bb.ymin + bb.ymax) * kDeg2Rad);
    return box_km2 < kSmallFloodCells * area;
  }();
  if (opt.flood == FloodMode::Blocks && res >= 2 && !small_poly) {  // §16.5: loang theo khối 49 ô (giống hệt loang từng ô)
    n_in = flood_interior_blocks({pip, codec, res, bids, boundary_set, fallback_set, opt.build_threads}, T);
  } else {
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
  }
  lap(ph.flood);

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
  lap(ph.blocks);

  // ---- 5. Dẹt hóa ô biên vào kho phẳng -----------------------------------------------------------------
  if (opt.layout == StoreLayout::Fast) idx.fast_ = FastBoundaryStore::build(bcells, opt.fast);
  else if (opt.layout == StoreLayout::Succinct) idx.succ_ = SuccinctBoundaryStore::build(bcells, opt.succinct);
  else idx.store_ = BoundaryStore::build(bcells, opt.store);
  lap(ph.flatten);

  // ---- 6. Lưới thô: trạng thái ô res-2 của từng mặt, dựng từ bảng khối (§17) -------------------------------------------------
  if (opt.coarse && idx.enc_->coarse_supported()) {
    idx.coarse_ = CoarseRaster::build(T, res);
    idx.coarse_on_ = !idx.coarse_.empty();
  }
  lap(ph.coarse);

  idx.stats_.n_interior = n_in;
  idx.stats_.n_boundary = bcells.size();
  idx.stats_.n_fallback = fallback_set.size();
  idx.stats_.n_blocks = T.size();
  if (opt.retain_reference) idx.reference_ = std::move(bcells);
  idx.stats_.build_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  return idx;
}

TriStateIndex::Parts TriStateIndex::into_parts() && {
  if (layout_ != StoreLayout::Succinct) throw std::logic_error("TriStateIndex::into_parts: cần layout Succinct");
  return Parts{std::move(succ_), std::move(pip_), stats_};
}

void TriStateIndex::reflatten(const BoundaryStore::Options& opt) {
  if (reference_.empty() && stats_.n_boundary != 0)
    throw std::logic_error("TriStateIndex::reflatten cần dựng với retain_reference = true");
  store_ = BoundaryStore::build(reference_, opt);
  fast_ = FastBoundaryStore();
  succ_ = SuccinctBoundaryStore();
  opts_.layout = layout_ = StoreLayout::Compact;
  opts_.store = opt;
}

void TriStateIndex::reflatten(const FastBoundaryStore::Options& opt) {
  if (reference_.empty() && stats_.n_boundary != 0)
    throw std::logic_error("TriStateIndex::reflatten cần dựng với retain_reference = true");
  fast_ = FastBoundaryStore::build(reference_, opt);
  store_ = BoundaryStore();
  succ_ = SuccinctBoundaryStore();
  opts_.layout = layout_ = StoreLayout::Fast;
  opts_.fast = opt;
}

void TriStateIndex::reflatten(const SuccinctBoundaryStore::Options& opt) {
  if (reference_.empty() && stats_.n_boundary != 0)
    throw std::logic_error("TriStateIndex::reflatten cần dựng với retain_reference = true");
  succ_ = SuccinctBoundaryStore::build(reference_, opt);
  store_ = BoundaryStore();
  fast_ = FastBoundaryStore();
  opts_.layout = layout_ = StoreLayout::Succinct;
  opts_.succinct = opt;
}

TriStateMemory TriStateIndex::memory_report() const {
  TriStateMemory m;
  m.blocks = blocks_.bytes();
  m.fallback = fallback_.bytes();
  m.coarse = coarse_.bytes();
  if (layout_ == StoreLayout::Fast) {
    m.fast = fast_.memory();
    m.store.recs = m.fast.recs;
    m.store.edges = m.fast.edges;
    m.store.cells = m.fast.cells;
    m.store.slots = m.fast.ext_slots;
    m.store.real_edges = m.fast.real_edges;
    m.store.bp_count = m.fast.pseudo_edges;
  } else if (layout_ == StoreLayout::Succinct) {
    m.succinct = succ_.memory();
    m.store.recs = m.succinct.recs;
    m.store.edges = m.succinct.total() - m.succinct.recs;  // bảng cạnh dùng chung + khe chỉ số + bản ghi phụ + lưới con + center_in
    m.store.cells = m.succinct.cells;
    m.store.slots = m.succinct.slot_count;
    m.store.real_edges = m.succinct.real_refs;
    m.store.bp_count = m.succinct.pseudo_refs;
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
  } else if (layout_ == StoreLayout::Succinct) {
    out = SuccinctBoundaryStore::box_of(succ_.rec(k));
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
  constexpr StoreLayout F = StoreLayout::Fast;
  if (layout_ == F) {
    switch (fast_.options().head) {
      case HeadPath::Lean:
        if (paths == nullptr) return batch_staged<F, false, HeadPath::Lean>(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
        break;  // thống kê QueryPath: qua query_head
      case HeadPath::Call: return batch_staged<F, false, HeadPath::Call>(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
      case HeadPath::Inline: break;
    }
    return batch_staged<F, false, HeadPath::Inline>(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
  }
  if (layout_ == StoreLayout::Succinct) return batch_staged<StoreLayout::Succinct>(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
  return batch_staged<StoreLayout::Compact>(lon, lat, n, out, paths, use_vec_encoder, stats, pre);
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
//
// Succinct (§21): cạnh nằm ở bảng dùng chung nên tầng C chỉ đọc bản ghi 32 byte rồi prefetch cạnh (ô ≤ 2 khe) hoặc bản ghi phụ (ô nhiều
// khe); C2 xử lý bản ghi phụ (mặt nạ, lưới con), prefetch cạnh nếu danh sách nằm trong bản ghi phụ, hoặc dòng chỉ số nếu nằm ở slots;
// D kiểm cặp cạnh của ô ≤ 2 khe, D2 quét ô nhiều khe. (Đã thử thêm tầng C3 «đọc dòng chỉ số rồi prefetch cạnh» cho danh sách ở slots:
// chậm hơn — USA res 6 +3.7 ns mỗi điểm ở nhóm đó — vì bảng cạnh vốn nằm trong L2/L3 và một lượt duyệt thêm tốn hơn phần che được.)
template <StoreLayout kLayout, bool kProf, HeadPath kHead>
void TriStateIndex::batch_staged(const double* lon, const double* lat, std::size_t n, std::uint8_t* out, QueryPath* paths,
                                 bool use_vec_encoder, EncodeStats* stats, const CellId* pre, StageProfile* prof) const {
  constexpr bool kFast = kLayout == StoreLayout::Fast, kSucc = kLayout == StoreLayout::Succinct;
  constexpr std::size_t kChunk = kStagedChunk;
  struct Pend {
    std::uint32_t i, k;
  };
  struct PendScan {  // ô nhiều cạnh: lát cắt SoA phải quét (danh sách đầy đủ của ô hoặc của ô con chứa p)
    std::uint32_t i;
    FastBoundaryStore::Scan s;
  };
  struct PendSucc {  // Succinct: cặp cạnh / lát cắt chỉ số phải kiểm (pend3), hoặc ô nhiều khe chờ bản ghi phụ (pend: dùng lại Pend)
    std::uint32_t i;
    SuccinctBoundaryStore::Scan s;
  };
  [[maybe_unused]] PendSucc pend3[kSucc ? kChunk : 1];
  [[maybe_unused]] PendSucc pend4[kSucc ? kChunk : 1];
  [[maybe_unused]] Pend pendm[kSucc ? kChunk : 1];
  static const CellBlockTable::Entry kEmpty{};
  CellId cells_buf[kChunk];
  CellBlockTable::Probe probes[kChunk];
  Pend pend[kChunk];
  PendScan pend2[kChunk];
  [[maybe_unused]] std::uint64_t mark[StageProfile::kCounters] = {};
  // §17: lưới thô giải quyết sớm điểm ở ô thô chắc chắn trong / ngoài; chỉ ở đường thường (không thống kê, không cell id cho sẵn).
  // (kProf: bảng phân rã tầng §12.3 mô tả pipeline phẳng, nên không qua lưới thô.)
  const bool coarse_path = !kProf && coarse_on_ && pre == nullptr && use_vec_encoder && paths == nullptr && stats == nullptr;
  const CoarseView coarse_view = coarse_.view();
  std::uint32_t sel_buf[kChunk];
  std::size_t coarse_skip = 0, coarse_backoff = kCoarseSkipMin;
  // §27 (2A): bộ lọc hộp bao, chỉ ở đường thường. Khúc thưa: nén điểm trong hộp vào box_* rồi chạy pipeline trên phần nén (sel ánh xạ về
  // chỉ số trong khúc, như lưới thô), điểm ngoài hộp cho 0 — đúng đáp án exact vì đa giác đóng nằm trong hộp bao các đỉnh của nó.
  const bool box_path = !kProf && bbox_on_ && paths == nullptr && stats == nullptr;
  const double bx0 = poly_box_.xmin, bx1 = poly_box_.xmax, by0 = poly_box_.ymin, by1 = poly_box_.ymax;
  [[maybe_unused]] double box_lon[kChunk], box_lat[kChunk];
  [[maybe_unused]] std::uint32_t box_idx[kChunk];
  [[maybe_unused]] CellId box_pre[kChunk];
  [[maybe_unused]] std::uint8_t box_res[kChunk];
  std::size_t box_skip = 0, box_backoff = kBoxSkipMin;
  for (std::size_t base = 0; base < n; base += kChunk) {
    const std::size_t m = std::min(kChunk, n - base);
    if constexpr (kProf) stage_mark(prof, mark);
    const double* L = lon + base;      // đầu vào của tầng mã hóa: cả khúc, hoặc phần đã nén trong hộp bao
    const double* A = lat + base;
    const std::uint32_t* bsel = nullptr;  // != nullptr: điểm nén thứ j là điểm bsel[j] của khúc
    std::size_t mb = m;
    if (box_path) {
      if (box_skip != 0) {
        --box_skip;
      } else {
        std::size_t nb = 0;
        for (std::size_t i = 0; i < m; ++i) {  // không rẽ nhánh; NaN cho false ở mọi phép so sánh
          const double x = lon[base + i], y = lat[base + i];
          box_idx[nb] = static_cast<std::uint32_t>(i);
          nb += static_cast<std::size_t>((x >= bx0) & (x <= bx1) & (y >= by0) & (y <= by1));
        }
        if (nb * 4 >= m * 3) {  // dày: chạy cả khúc như thường, khúc đầy thì tắt bộ lọc một quãng
          if (m == kChunk) {
            box_skip = box_backoff;
            box_backoff = std::min(box_backoff * 2, kBoxSkipMax);
          }
        } else {
          if (m == kChunk) box_backoff = kBoxSkipMin;
          std::memset(out + base, 0, m);
          if (nb == 0) continue;
          for (std::size_t j = 0; j < nb; ++j) {
            box_lon[j] = lon[base + box_idx[j]];
            box_lat[j] = lat[base + box_idx[j]];
          }
          if (pre != nullptr)
            for (std::size_t j = 0; j < nb; ++j) box_pre[j] = pre[base + box_idx[j]];
          L = box_lon;
          A = box_lat;
          bsel = box_idx;
          mb = nb;
        }
      }
    }
    const CellId* cells = cells_buf;
    const std::uint32_t* sel = bsel != nullptr ? bsel : kIota.data();  // chỉ số trong khúc của điểm thứ j còn phải xử lý (cells[j], probes[j])
    std::size_t mu = mb;                                                 // số điểm còn lại sau bộ lọc hộp bao và lưới thô
    if (pre != nullptr) {
      cells = bsel != nullptr ? box_pre : pre + base;
    } else if (use_vec_encoder) {
      if (coarse_path && coarse_skip == 0) {
        if (bsel == nullptr) {
          mu = enc_->encode_coarse(L, A, mb, coarse_view, out + base, sel_buf, cells_buf);  // điểm đã giải quyết ghi thẳng vào out
        } else {
          mu = enc_->encode_coarse(L, A, mb, coarse_view, box_res, sel_buf, cells_buf);
          for (std::size_t j = 0; j < mb; ++j) out[base + bsel[j]] = box_res[j];  // điểm chưa giải quyết được ghi đè ở tầng sau
          for (std::size_t j = 0; j < mu; ++j) sel_buf[j] = bsel[sel_buf[j]];
        }
        sel = sel_buf;
        if (mb * 4 >= kChunk) {  // đủ mẫu để đánh giá (khúc đầy, hoặc phần nén ≥ 1/4 khúc)
          if (mu * 5 > mb * 4) {  // giải quyết dưới 20%: bỏ lưới thô một quãng, lần sau bỏ lâu hơn
            coarse_skip = coarse_backoff;
            coarse_backoff = std::min(coarse_backoff * 2, kCoarseSkipMax);
          } else {
            coarse_backoff = kCoarseSkipMin;
          }
        }
      } else {
        enc_->encode(L, A, mb, cells_buf, stats);
        if (coarse_skip != 0) --coarse_skip;
      }
    } else {
      for (std::size_t j = 0; j < mb; ++j) {
        CellId c = 0;
        if (!encode({L[j], A[j]}, res_, c)) c = 0;
        cells_buf[j] = c;
      }
    }
    if constexpr (kProf) stage_lap(prof, mark, StageProfile::kEnc);
    // A: băm một lần và prefetch nhóm điều khiển của bảng khối cho cả khúc
    for (std::size_t j = 0; j < mu; ++j) {
      probes[j] = blocks_.probe_of(codec_.key(cells[j]));  // id 0 -> khóa 0: vô hại
      blocks_.prefetch(probes[j]);
    }
    if constexpr (kProf) stage_lap(prof, mark, StageProfile::kProbe);
    // (Đã thử thêm tầng A2: quét nhóm điều khiển rồi prefetch dòng Entry trước khi xác nhận khóa. Không có lợi: chậm hơn 12% ở
    //  VNM res 9, hòa ở CAN res 8, vì thêm một lượt duyệt khúc và dữ liệu trung gian; truy vấn trực tiếp ở tầng B tốt hơn.)

    // B: tra bảng khối
    std::size_t np = 0;
    if (paths == nullptr) {
      for (std::size_t j = 0; j < mu; ++j) {
        const std::size_t i = sel[j];
        const CellId c = cells[j];
        const CellBlockTable::Entry* e = blocks_.find(probes[j], codec_.key(c));  // id 0 -> khóa 0 -> không thấy
        e = e != nullptr ? e : &kEmpty;
        const std::uint64_t bit = std::uint64_t{1} << codec_.local(c);
        const bool in = (e->in_mask & bit) != 0, bnd = (e->bnd_mask & bit) != 0;
        const std::size_t k = e->rank_base + static_cast<std::size_t>(__builtin_popcountll(e->bnd_mask & (bit - 1)));
        out[base + i] = in ? 1 : 0;
        const std::size_t kk = bnd ? k : 0;  // ô không biên: prefetch bản ghi 0 (luôn nằm trong cache)
        if constexpr (kFast) fast_.prefetch(kk);
        else if constexpr (kSucc) succ_.prefetch(kk);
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
          else if constexpr (kSucc) succ_.prefetch(k);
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
    [[maybe_unused]] std::size_t n3 = 0, n4 = 0, nm = 0;
    if constexpr (kSucc) {
      if (paths == nullptr) {
        using St = SuccinctBoundaryStore::Step;
        for (std::size_t j = 0; j < np; ++j) {  // C: bản ghi 32 byte → prefetch cặp cạnh hoặc bản ghi phụ
          const std::size_t i = pend[j].i, k = pend[j].k;
          SuccinctBoundaryStore::Scan sc{};
          const St st = succ_.head(k, {lon[base + i], lat[base + i]}, &sc);
          if (__builtin_expect(st == St::BoxViolation, 0)) {
            out[base + i] = pip_->contains({lon[base + i], lat[base + i]}) ? 1 : 0;
            continue;
          }
          const bool many = st == St::NeedMany;
          succ_.prefetch_next(k, sc, many);
          pend3[n3] = {static_cast<std::uint32_t>(i), sc};
          n3 += many ? 0 : 1;
          pendm[nm] = pend[j];
          nm += many ? 1 : 0;
        }
        for (std::size_t j = 0; j < nm; ++j) {  // C2: bản ghi phụ (mặt nạ Stage 1, lưới con) → prefetch lát cắt chỉ số
          const std::size_t i = pendm[j].i;
          const Point p{lon[base + i], lat[base + i]};
          SuccinctBoundaryStore::Scan sc{};
          const St st = succ_.head_many(pendm[j].k, p, &sc);
          const unsigned s = static_cast<unsigned>(st);
          if (s < 2U) {
            out[base + i] = static_cast<std::uint8_t>(s);
          } else if (st == St::BoxViolation) {
            out[base + i] = pip_->contains(p) ? 1 : 0;
          } else {
            succ_.prefetch_scan(sc);
            pend4[n4++] = {static_cast<std::uint32_t>(i), sc};
          }
        }
        for (std::size_t j = 0; j < n3; ++j) {  // D: cặp cạnh của ô ≤ 2 khe
          const std::size_t i = pend3[j].i;
          out[base + i] = succ_.pair(pend3[j].s, {lon[base + i], lat[base + i]}) ? 1 : 0;
        }
        for (std::size_t j = 0; j < n4; ++j) {  // D2: lát cắt chỉ số của ô nhiều khe
          const std::size_t i = pend4[j].i;
          out[base + i] = succ_.scan(pend4[j].s, {lon[base + i], lat[base + i]}) ? 1 : 0;
        }
        continue;
      }
    }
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
        const auto res = kSucc ? succ_.query(k, p, path) : store_.query(k, p, path);  // Succinct ở đây: chỉ đường có thống kê QueryPath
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
    case HeadPath::Call: batch_staged<StoreLayout::Fast, true, HeadPath::Call>(lon, lat, n, out, nullptr, true, nullptr, cells, &prof); break;
    case HeadPath::Inline: batch_staged<StoreLayout::Fast, true, HeadPath::Inline>(lon, lat, n, out, nullptr, true, nullptr, cells, &prof); break;
    case HeadPath::Lean: batch_staged<StoreLayout::Fast, true, HeadPath::Lean>(lon, lat, n, out, nullptr, true, nullptr, cells, &prof); break;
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
  if (c == 0 || !valid_lonlat(p.x, p.y)) {  // mã hóa lỗi / ngoài miền, hoặc cell id cho sẵn của điểm ngoài miền (§19): exact trên tọa độ gốc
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
