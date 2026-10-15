// Bộ dựng chỉ mục (§16.6): các đường tắt được thêm vào bộ dựng phải cho kết quả GIỐNG HỆT cài đặt vét cạn trước đó.
//   - mặt nạ Stage 1 (m_in / m_out): so với cài đặt cũ (mọi tiểu ô × mọi cạnh, một phép contains cho MỖI tiểu ô không chạm);
//   - center_in của ô biên: so với PiP chính xác toàn đa giác;
//   - mã hóa mẫu cạnh bằng encoder vector + bộ nhớ đệm theo cạnh: tập ô biên / Fallback so với raster cũ (libh3 từng mẫu, kiểm lại mọi ô).
#include <gtest/gtest.h>

#include <h3api.h>

#include <algorithm>
#include <cmath>
#include <set>
#include <vector>

#include "data_generator.hpp"
#include "pip/core/exact_predicates.hpp"
#include "pip/dggs/delta_bound.hpp"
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
    const double mid_lat = 0.5 * (a.y + b.y) * kPi / 180.0;
    const double dx_km = (b.x - a.x) * 111.32 * std::cos(mid_lat), dy_km = (b.y - a.y) * 111.32;
    const int n = std::max(1, static_cast<int>(std::ceil(std::hypot(dx_km, dy_km) / std::max(step_km, 1e-9))));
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
