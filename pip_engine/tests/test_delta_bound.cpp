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

extern "C" {
#include "coordijk.h"
}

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

// §19.6: _hex2dToCoordIJK của libh3 (hàm thật, mọi góc phần tư — gồm cả phép gập theo dấu x, y) trả tâm lục giác GẦN NHẤT. Chứng minh
// chính xác cho cây so sánh ở góc phần tư thứ nhất: tools/verify_hex_rounding.py; ở đây kiểm mã C thật, kể cả phép gập, so với tâm gần nhất
// tìm vét cạn (bỏ điểm cách đều hai tâm trong 1e-9, nơi hai câu trả lời đều đúng).
TEST(H3Geometry, Hex2dRoundingIsNearestCenter) {
  std::mt19937_64 rng(31);
  std::uniform_real_distribution<double> u(-50.0, 50.0);
  const double s60 = std::sqrt(3.0) / 2.0;
  std::size_t checked = 0, bad = 0;
  auto check = [&](double x, double y) {
    Vec2d v{x, y};
    CoordIJK h;
    _hex2dToCoordIJK(&v, &h);
    const double gi = h.i - h.k, gj = h.j - h.k;  // tâm (i - j/2, j·sin60) với k = 0
    // vét cạn quanh điểm: các tâm có |j·sin60 - y| ≤ 2, |i - j/2 - x| ≤ 2
    double best = 1e300, second = 1e300, bi = 0, bj = 0;
    const int j0 = static_cast<int>(std::floor(y / s60)) - 2;
    for (int j = j0; j <= j0 + 4; ++j) {
      const int i0 = static_cast<int>(std::floor(x + 0.5 * j)) - 2;
      for (int i = i0; i <= i0 + 4; ++i) {
        const double dx = i - 0.5 * j - x, dy = j * s60 - y, d = dx * dx + dy * dy;
        if (d < best) second = best, best = d, bi = i, bj = j;
        else if (d < second) second = d;
      }
    }
    if (second - best < 1e-9) return;  // gần như cách đều: cả hai tâm đều là "gần nhất"
    ++checked;
    if (gi != bi || gj != bj) {
      if (bad < 5) ADD_FAILURE() << "(" << x << ", " << y << "): libh3 (" << gi << ", " << gj << "), gần nhất (" << bi << ", " << bj << ")";
      ++bad;
    }
  };
  for (int k = 0; k < pip_test::scaled(400000); ++k) check(u(rng), u(rng));
  for (int a = -256; a <= 256; ++a)  // lưới nhị phân 1/64 quanh gốc (mọi góc phần tư, gồm các trục x = 0, y = 0)
    for (int b = -256; b <= 256; ++b) check(a / 64.0, b / 64.0);
  EXPECT_EQ(bad, 0u);
  EXPECT_GT(checked, 500000u);
}

// §19.6: MỌI ô ở res 0..2 (PIP_EXHAUSTIVE: 0..4), gồm 12 ngũ giác và mọi ô vắt qua cạnh mặt icosahedron. Lấy điểm sát từng cạnh ô (trên cung và
// lệch hai phía theo pháp tuyến cung, ở ba thang 1e-9 / 1e-6 / 1e-3 độ dài cạnh) và quanh từng đỉnh; mỗi điểm phải nằm trong hộp của ô mà
// latLngToCell gán cho nó — tức là kiểm vùng ô ở đúng chỗ dễ sai nhất (biên), không chỉ ở điểm ngẫu nhiên.
TEST(CellBox, EveryCellCoarseResBoundaryNeighbourhood) {
  const int max_res = pip_test::exhaustive_factor() > 1 ? 4 : 2;
  using coarse_test::V3;
  auto vec = [](const LatLng& g) { return V3{std::cos(g.lat) * std::cos(g.lng), std::cos(g.lat) * std::sin(g.lng), std::sin(g.lat)}; };
  auto cross = [](V3 a, V3 b) { return V3{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x}; };
  for (int res = 0; res <= max_res; ++res) {
    std::int64_t n_cells = 0;
    ASSERT_EQ(getNumCells(res, &n_cells), E_SUCCESS);
    std::vector<H3Index> res0(122), cells;
    ASSERT_EQ(getRes0Cells(res0.data()), E_SUCCESS);
    for (H3Index r0 : res0) {
      std::int64_t nk = 0;
      ASSERT_EQ(cellToChildrenSize(r0, res, &nk), E_SUCCESS);
      std::vector<H3Index> kids(static_cast<std::size_t>(nk));
      ASSERT_EQ(cellToChildren(r0, res, kids.data()), E_SUCCESS);
      for (H3Index k : kids)
        if (k != 0) cells.push_back(k);
    }
    ASSERT_EQ(static_cast<std::int64_t>(cells.size()), n_cells);
    std::size_t samples = 0, in_box = 0, fallback = 0, outside = 0;
    double worst = 0.0;
    auto probe = [&](V3 p) {
      double x, y;
      coarse_test::to_deg(p, x, y);
      LatLng ll{y / kR2D, x / kR2D};
      CellId c = 0;
      if (latLngToCell(&ll, res, &c) != E_SUCCESS) return;
      ++samples;
      BBox b;
      if (!cell_box_deg(c, b)) {
        ++fallback;
        return;
      }
      if (inside(b, x, y)) {
        ++in_box;
      } else {
        ++outside;
        worst = std::max({worst, b.xmin - x, x - b.xmax, b.ymin - y, y - b.ymax});
      }
    };
    for (H3Index c : cells) {
      CellBoundary cb;
      ASSERT_EQ(cellToBoundary(c, &cb), E_SUCCESS);
      for (int k = 0; k < cb.numVerts; ++k) {
        const V3 a = vec(cb.verts[k]), e = vec(cb.verts[(k + 1) % cb.numVerts]);
        V3 nrm = cross(a, e);
        const double len = std::sqrt(coarse_test::dot(nrm, nrm));  // ≈ góc của cạnh (rad)
        if (!(len > 0)) continue;
        nrm = nrm * (1.0 / len);
        for (int t = 1; t < 8; ++t) {
          const V3 on = coarse_test::normalize(a * (1.0 - t / 8.0) + e * (t / 8.0));
          probe(on);
          for (double sc : {1e-9, 1e-6, 1e-3})
            for (double sg : {1.0, -1.0}) probe(coarse_test::normalize(on + nrm * (sg * sc * len)));
        }
        // quanh đỉnh a: 8 điểm trên vòng tròn nhỏ, ba bán kính
        const V3 t1 = coarse_test::normalize(cross(a, nrm)), t2 = nrm;
        for (double sc : {1e-9, 1e-6, 1e-3})
          for (int q = 0; q < 8; ++q) {
            const double ang = q * coarse_test::kPi / 4.0;
            probe(coarse_test::normalize(a + (t1 * std::cos(ang) + t2 * std::sin(ang)) * (sc * len)));
          }
      }
    }
    EXPECT_EQ(outside, 0u) << "res " << res << ": " << outside << " điểm sát biên nằm ngoài hộp ô của mình (vượt tối đa " << worst << "°)";
    std::printf("[cellbox-all] res %d: %zu ô, %zu điểm sát biên / đỉnh: %zu trong hộp, %zu ở ô Fallback, %zu ngoài hộp\n", res, cells.size(), samples,
                in_box, fallback, outside);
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
