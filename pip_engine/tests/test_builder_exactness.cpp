// Bộ dựng chỉ mục (§16.6): các đường tắt được thêm vào bộ dựng phải cho kết quả GIỐNG HỆT cài đặt vét cạn trước đó.
//   - mặt nạ Stage 1 (m_in / m_out): so với cài đặt cũ (mọi tiểu ô × mọi cạnh, một phép contains cho MỖI tiểu ô không chạm);
//   - center_in của ô biên: so với PiP chính xác toàn đa giác;
//   - mã hóa mẫu cạnh bằng encoder vector + bộ nhớ đệm theo cạnh: tập ô biên / Fallback so với raster cũ (libh3 từng mẫu, kiểm lại mọi ô).
#include <gtest/gtest.h>

#include <h3api.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <set>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/exact_predicates.hpp"
#include "pip/dggs/delta_bound.hpp"
#include "pip/dggs/edge_sampling.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "test_util.hpp"

using namespace pip;

namespace {

constexpr double kPi = 3.14159265358979323846;

// ---- tham chiếu: compute_masks vét cạn của §1–§16.5 (nguyên văn) ---------------------------------------------------------------
void reference_masks(const BBoxEdgeSet& set, std::uint64_t& m_in, std::uint64_t& m_out) {
  m_in = m_out = 0;
  const BBox& B = set.box;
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
      for (const Edge& e : set.edges)
        if (segment_intersects_rect({e.x0, e.y0}, {e.x1, e.y1}, r)) {
          touched = true;
          break;
        }
      if (touched) continue;
      const Point c{(center_box.xmin + center_box.xmax) / 2.0, (center_box.ymin + center_box.ymax) / 2.0};
      const std::uint64_t bit = std::uint64_t{1} << (v * 8 + u);
      if (set.contains(c)) m_in |= bit;
      else m_out |= bit;
    }
}

Point center_of(CellId c) {
  LatLng ll;
  cellToLatLng(c, &ll);
  return {ll.lng * 180.0 / kPi, ll.lat * 180.0 / kPi};
}

void expect_builder_matches_reference(const Polygon& poly, int res, const char* what) {
  TriStateOptions opt;
  opt.retain_reference = true;
  const TriStateIndex idx = TriStateIndex::build(poly, res, opt);
  std::size_t bad_mask = 0, bad_center = 0, with_edges = 0;
  for (const BoundaryCell& bc : idx.boundary_cells()) {
    std::uint64_t mi, mo;
    reference_masks(bc.set, mi, mo);
    if (mi != bc.m_in || mo != bc.m_out) ++bad_mask;
    if (bc.center_in != idx.exact().contains(center_of(bc.id))) ++bad_center;
    with_edges += !bc.set.edges.empty();
  }
  EXPECT_EQ(bad_mask, 0u) << what << " res " << res;
  EXPECT_EQ(bad_center, 0u) << what << " res " << res;
  EXPECT_GT(idx.boundary_cells().size(), 0u);
  std::printf("[builder] %-20s res %d: %6zu ô biên (%zu có cạnh): mặt nạ và center_in trùng tham chiếu\n", what, res, idx.boundary_cells().size(), with_edges);
}

// ---- tham chiếu: raster của §1–§16.5 (libh3 từng mẫu, không bộ nhớ đệm theo cạnh) -----------------------------------------------
std::set<CellId> reference_boundary_cells(const Polygon& poly, int res, const TriStateIndex& idx) {
  const double delta = idx.stats().delta_deg;
  auto info_box = [&](CellId c, BBox& box) {  // như make_info
    if (delta < 0.0) return cell_box_deg(c, box);  // mặc định (§19): hộp cung chính xác
    CellBoundary cb;
    if (cellToBoundary(c, &cb) != E_SUCCESS || cb.numVerts < 3) return false;
    BBox b{1e300, 1e300, -1e300, -1e300};
    for (int i = 0; i < cb.numVerts; ++i) {
      const double x = cb.verts[i].lng * 180.0 / kPi, y = cb.verts[i].lat * 180.0 / kPi;
      b.xmin = std::min(b.xmin, x);
      b.xmax = std::max(b.xmax, x);
      b.ymin = std::min(b.ymin, y);
      b.ymax = std::max(b.ymax, y);
    }
    if (b.xmax - b.xmin > 180.0 || std::fabs(b.ymax) > 89.0 || std::fabs(b.ymin) > 89.0) return false;
    box = {b.xmin - delta, b.ymin - delta, b.xmax + delta, b.ymax + delta};
    return true;
  };
  double edge_km = 0.0;
  getHexagonEdgeLengthAvgKm(res, &edge_km);
  const double step_km = 0.25 * edge_km;
  std::set<CellId> boundary, fallback;
  for_each_edge(poly, [&](const Edge& e) {
    const Point a{e.x0, e.y0}, b{e.x1, e.y1};
    const int n = edge_sample_segments(a, b, step_km);
    CellId last = 0;
    for (int i = 0; i <= n; ++i) {
      const double t = static_cast<double>(i) / n;
      const Point s{a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)};
      LatLng ll{s.y * kPi / 180.0, s.x * kPi / 180.0};
      CellId c = 0;
      if (latLngToCell(&ll, res, &c) != E_SUCCESS || c == 0 || c == last) continue;
      last = c;
      CellId ring[7] = {};
      gridDisk(c, 1, ring);
      for (CellId q : ring) {
        if (q == 0) continue;
        if (boundary.count(q) != 0 || fallback.count(q) != 0) continue;
        BBox box;
        if (!info_box(q, box)) {
          fallback.insert(q);
          continue;
        }
        if (segment_intersects_rect(a, b, box)) boundary.insert(q);
      }
    }
  });
  return boundary;
}

}  // namespace

TEST(BuilderExactness, MasksAndCenterMatchBruteForce) {
  const Polygon star = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  for (int res : {7, 8, 9}) expect_builder_matches_reference(star, res, "sao + 3 lỗ");
  const Polygon coast = gen::make_fractal_polygon(pip_test::quick_mode() ? 800 : 4000, 7, 105.85, 21.03, 0.5, 0.12, 2, 200);
  for (int res : {8, 9, 10}) expect_builder_matches_reference(coast, res, "bờ biển fractal");
  expect_builder_matches_reference(Polygon{{{{179.4, -0.6}, {180.0, -0.6}, {180.0, 0.6}, {179.4, 0.6}}}}, 6, "sát antimeridian");
  expect_builder_matches_reference(Polygon{{{{2.30, 48.85}, {2.31, 48.85}, {2.31, 48.86}, {2.30, 48.86}}}}, 10, "đa giác bé res 10");
}

TEST(BuilderExactness, RasterBoundarySetMatchesLibh3PerSampleReference) {
  const Polygon star = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  const Polygon coast = gen::make_fractal_polygon(pip_test::quick_mode() ? 800 : 4000, 7, 105.85, 21.03, 0.5, 0.12, 2, 200);
  const struct {
    const Polygon* poly;
    int res;
  } cfg[] = {{&star, 7}, {&star, 9}, {&coast, 8}, {&coast, 10}};
  for (const auto& c : cfg) {
    const TriStateIndex idx = TriStateIndex::build(*c.poly, c.res);
    std::set<CellId> got;
    idx.for_each_boundary_cell([&](CellId id, std::size_t) { got.insert(id); });
    const std::set<CellId> want = reference_boundary_cells(*c.poly, c.res, idx);
    EXPECT_EQ(got.size(), want.size()) << "res " << c.res;
    EXPECT_TRUE(got == want) << "tập ô biên khác tham chiếu, res " << c.res;
  }
}

// §30: bộ dựng phải tìm ĐỦ mọi ô mà cạnh đa giác đi qua vùng của ô (vùng ô hình học, hoặc vùng tiền tố khi prefix_cells) — kể cả cạnh dài
// ở vĩ độ 60–88.8°, nơi hộp lon/lat của ô giãn theo sec φ và nơi ước lượng độ dài cạnh từng dùng cos(vĩ độ giữa). Điểm nằm trên cạnh thuộc
// vùng của ô khóa của nó, nên ô đó phải là ô biên hoặc Fallback (kiểm cấu trúc); điểm lệch khỏi cạnh 1e-2 … 1e-9° phải đúng vị từ exact.
TEST(BuilderCompleteness, EveryCellAnEdgeEntersIsBoundaryAtHighLatitude) {
  std::vector<Polygon> polys(4);
  polys[0].rings.push_back({{-150, 60}, {-20, 88.5}, {110, 62}, {40, 70}});
  polys[1].rings.emplace_back();
  for (int k = 0; k <= 17; ++k) polys[1].rings[0].push_back({-170.0 + 20.0 * k, (k % 2) ? 88.8 : 80.0});
  polys[1].rings[0].push_back({170, 75});
  polys[1].rings[0].push_back({-170, 75});
  polys[2].rings.push_back({{-150, -60}, {-20, -88.5}, {110, -62}, {40, -70}});
  polys[3].rings.push_back({{-60, -70}, {80, 75}, {100, 75}, {-40, -70}});  // cạnh cắt xích đạo, trải 145° vĩ độ
  std::mt19937_64 rng(30);
  std::uniform_real_distribution<double> u01(0.0, 1.0), lg(2.0, 9.0);
  const int max_res = pip_test::quick_mode() ? 5 : 7;
  for (bool prefix : {false, true}) {
    for (int res = 0; res <= max_res; ++res) {
      double edge_km = 0.0;
      getHexagonEdgeLengthAvgKm(res, &edge_km);
      std::uniform_int_distribution<int> fine(res + 1, 15);
      for (std::size_t pi = 0; pi < polys.size(); ++pi) {
        TriStateOptions o;
        o.prefix_cells = prefix;
        const TriStateIndex idx = TriStateIndex::build(polys[pi], res, o);
        const AcceleratedPip gt(polys[pi]);
        std::size_t on = 0, missed = 0;
        std::vector<double> lon, lat;
        std::vector<CellId> keys;
        auto key_of = [&](double x, double y) {
          LatLng ll{y * kPi / 180.0, x * kPi / 180.0};
          CellId c = 0;
          if (prefix) {
            CellId cf = 0;
            latLngToCell(&ll, fine(rng), &cf);
            cellToParent(cf, res, &c);
          } else {
            latLngToCell(&ll, res, &c);
          }
          return c;
        };
        for_each_edge(polys[pi], [&](const Edge& e) {
          const double len_km = 111.32 * std::hypot(e.x1 - e.x0, e.y1 - e.y0);  // chặn trên (cos ≤ 1): đủ để đặt số điểm thử
          const int m = std::clamp(static_cast<int>(3.0 * len_km / edge_km), 2000, pip_test::scaled(60000));
          const double nx = -(e.y1 - e.y0), ny = e.x1 - e.x0, nl = std::hypot(nx, ny);
          for (int i = 0; i < m; ++i) {
            const double t = u01(rng);
            const double x = e.x0 + t * (e.x1 - e.x0), y = e.y0 + t * (e.y1 - e.y0);
            const CellId c = key_of(x, y);
            ++on;
            const CellState s = idx.state_of(c);
            if (s != CellState::Boundary && s != CellState::Fallback) ++missed;
            const double d = (u01(rng) < 0.5 ? -1.0 : 1.0) * std::pow(10.0, -lg(rng));
            const double qx = x + d * nx / nl, qy = y + d * ny / nl;
            lon.push_back(qx);
            lat.push_back(qy);
            keys.push_back(key_of(qx, qy));
          }
        });
        std::vector<std::uint8_t> out(lon.size());
        if (prefix) idx.contains_batch_cells(lon.data(), lat.data(), keys.data(), lon.size(), out.data());
        else idx.contains_batch(lon.data(), lat.data(), lon.size(), out.data());
        std::size_t wrong = 0;
        for (std::size_t i = 0; i < lon.size(); ++i) wrong += (out[i] != 0) != gt.contains({lon[i], lat[i]});
        EXPECT_EQ(missed, 0u) << (prefix ? "prefix" : "cell") << " res " << res << " poly " << pi << ": " << missed << " / " << on
                              << " điểm trên cạnh rơi vào ô không phải ô biên";
        EXPECT_EQ(wrong, 0u) << (prefix ? "prefix" : "cell") << " res " << res << " poly " << pi << ": " << wrong << " / " << lon.size();
        if (missed != 0 || wrong != 0 || res == max_res)
          std::printf("[completeness] %s res %d poly %zu: %zu điểm trên cạnh, %zu ô không phải ô biên; %zu điểm lệch, %zu sai\n",
                      prefix ? "prefix" : "cell", res, pi, on, missed, lon.size(), wrong);
      }
    }
  }
}
