// Hộp ô dùng lúc dựng chỉ mục (§19): cell_box_deg = hộp lon/lat chính xác của vùng ô H3 (cạnh là cung tròn lớn), nới kCellBoxMarginDeg.
//   CellBox.ContainsCellRegion : mọi điểm mà latLngToCell gán cho ô nằm trong hộp của ô — toàn cầu, sát biên mặt icosahedron, quanh
//                                12 đỉnh (ô ngũ giác) và dải 80–89° (nơi cung phồng nhiều nhất trong (lon, lat)); res 0..15.
//   CellBox.ContainsArcSamples : điểm lấy dày trên từng cung tròn lớn giữa hai đỉnh liên tiếp (kiểm riêng công thức cực trị vĩ độ, không qua
//                                latLngToCell) nằm trong hộp.
//   DeltaBound                 : δ(res) thực nghiệm của §1–§18 (chỉ còn để đối chứng).
#include <gtest/gtest.h>

#include <h3api.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "coarse_util.hpp"
#include "pip/dggs/delta_bound.hpp"
#include "test_util.hpp"

using namespace pip;

namespace {

constexpr double kR2D = 180.0 / coarse_test::kPi;

bool inside(const BBox& b, double x, double y) { return x >= b.xmin && x <= b.xmax && y >= b.ymin && y <= b.ymax; }

coarse_test::Pts test_points(std::mt19937_64& rng, int n) {
  coarse_test::Pts p = coarse_test::global_points(rng, n);
  const coarse_test::Pts s = coarse_test::seam_points(rng, n / 4), v = coarse_test::vertex_points(rng, n / 8);
  for (std::size_t i = 0; i < s.size(); ++i) p.add(s.lon[i], s.lat[i]);
  for (std::size_t i = 0; i < v.size(); ++i) p.add(v.lon[i], v.lat[i]);
  std::uniform_real_distribution<double> u(0.0, 1.0);
  for (int i = 0; i < n / 4; ++i) p.add(360.0 * u(rng) - 180.0, (u(rng) < 0.5 ? 1.0 : -1.0) * (80.0 + 9.0 * u(rng)));
  return p;
}

}  // namespace

TEST(CellBox, ContainsCellRegion) {
  std::mt19937_64 rng(19);
  const int n = pip_test::scaled(80000);  // × 1.625 (biên mặt, đỉnh, dải cực) × 16 res ≈ 2.1M điểm; PIP_EXHAUSTIVE để chạy dày hơn
  for (int res = 0; res <= 15; ++res) {
    const coarse_test::Pts p = test_points(rng, n);
    std::size_t checked = 0, outside = 0, wrap = 0;
    double worst = 0.0;
    for (std::size_t i = 0; i < p.size(); ++i) {
      LatLng ll{p.lat[i] / kR2D, p.lon[i] / kR2D};
      CellId c = 0;
      ASSERT_EQ(latLngToCell(&ll, res, &c), E_SUCCESS);
      BBox b;
      if (!cell_box_deg(c, b)) {
        ++wrap;
        continue;
      }
      ++checked;
      if (!inside(b, p.lon[i], p.lat[i])) {
        ++outside;
        worst = std::max({worst, b.xmin - p.lon[i], p.lon[i] - b.xmax, b.ymin - p.lat[i], p.lat[i] - b.ymax});
      }
    }
    EXPECT_EQ(outside, 0u) << "res " << res << ": " << outside << " điểm nằm ngoài hộp ô của chính nó (vượt tối đa " << worst << "°)";
    std::printf("[cellbox] res %2d: %zu điểm trong hộp ô của mình, %zu điểm ở ô Fallback (antimeridian / > 89°)\n", res, checked, wrap);
  }
}

TEST(CellBox, ContainsArcSamples) {
  std::mt19937_64 rng(23);
  const int n_cells = pip_test::scaled(8000);
  for (int res : {0, 1, 2, 3, 4, 5, 7, 9, 12, 15}) {
    const coarse_test::Pts p = test_points(rng, n_cells);
    std::size_t bad = 0, bulged = 0;
    double max_bulge = 0.0;
    for (std::size_t i = 0; i < p.size(); ++i) {
      LatLng ll{p.lat[i] / kR2D, p.lon[i] / kR2D};
      CellId c = 0;
      ASSERT_EQ(latLngToCell(&ll, res, &c), E_SUCCESS);
      BBox b;
      if (!cell_box_deg(c, b)) continue;
      CellBoundary cb;
      ASSERT_EQ(cellToBoundary(c, &cb), E_SUCCESS);
      double vymin = 1e300, vymax = -1e300;
      for (int k = 0; k < cb.numVerts; ++k) {
        vymin = std::min(vymin, cb.verts[k].lat * kR2D);
        vymax = std::max(vymax, cb.verts[k].lat * kR2D);
      }
      for (int k = 0; k < cb.numVerts; ++k) {  // 64 điểm trên cung tròn lớn (nội suy cầu) giữa đỉnh k và k+1
        const LatLng& a = cb.verts[k];
        const LatLng& e = cb.verts[(k + 1) % cb.numVerts];
        const coarse_test::V3 va{std::cos(a.lat) * std::cos(a.lng), std::cos(a.lat) * std::sin(a.lng), std::sin(a.lat)};
        const coarse_test::V3 ve{std::cos(e.lat) * std::cos(e.lng), std::cos(e.lat) * std::sin(e.lng), std::sin(e.lat)};
        for (int s = 1; s < 64; ++s) {
          double x, y;
          coarse_test::to_deg(va * (1.0 - s / 64.0) + ve * (s / 64.0), x, y);
          bad += !inside(b, x, y);
          const double bulge = std::max(vymin - y, y - vymax);
          if (bulge > 0) ++bulged, max_bulge = std::max(max_bulge, bulge);
        }
      }
    }
    EXPECT_EQ(bad, 0u) << "res " << res << ": điểm trên cạnh ô nằm ngoài hộp ô";
    std::printf("[cellbox] res %2d: cung phồng ra ngoài hộp các đỉnh ở %zu mẫu, tối đa %.3g° — hộp cung đã bao\n", res, bulged, max_bulge);
  }
}

TEST(DeltaBound, PositiveAndShrinksWithResolution) {
  double prev = 1e9;
  for (int res = 6; res <= 10; ++res) {
    const double d = pip::estimate_delta_deg(res, 3000, 1);
    std::printf("[delta] res=%d delta=%.3e deg (~%.3f m)\n", res, d, d * 111320.0);
    EXPECT_GT(d, 0.0);
    EXPECT_LT(d, prev);  // ô nhỏ hơn => độ lệch nhỏ hơn
    prev = d;
  }
}
