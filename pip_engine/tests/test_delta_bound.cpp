// Hộp ô dùng lúc dựng chỉ mục (§19): cell_box_deg = hộp lon/lat chính xác của vùng ô H3 (cạnh là cung tròn lớn), nới kCellBoxMarginDeg.
//   CellBox.ContainsCellRegion : mọi điểm mà latLngToCell gán cho ô nằm trong hộp của ô — toàn cầu, sát biên mặt icosahedron, quanh
//                                12 đỉnh (ô ngũ giác) và dải 80–89° (nơi cung phồng nhiều nhất trong (lon, lat)); res 0..15.
//   CellBox.ContainsArcSamples : điểm lấy dày trên từng cung tròn lớn giữa hai đỉnh liên tiếp (kiểm riêng công thức cực trị vĩ độ, không qua
//                                latLngToCell) nằm trong hộp.
//   CellBox.FaceCentre… / IndexExactWhere… : §25, sai số acos của libh3 quanh tâm mặt icosahedron (số hạng nới thứ ba) và ca đầu-cuối.
//   DeltaBound                 : δ(res) thực nghiệm của §1–§18 (chỉ còn để đối chứng).
#include <gtest/gtest.h>

#include <h3api.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>

#include "coarse_util.hpp"
#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/core/exact_predicates.hpp"
#include "pip/dggs/delta_bound.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "test_util.hpp"

extern "C" {
#include "coordijk.h"
#include "faceijk.h"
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

// §25: quanh tâm mặt icosahedron libh3 tính góc tới tâm mặt bằng acos(1 − sqd/2), sai tới ~u / sin r, nên latLngToCell gán cho ô cả điểm nằm
// ngoài vùng cellToBoundary của ô (tools/exactness_probe tìm ra). Lấy ô quanh cả 20 tâm mặt (hai vòng quanh ô tâm và ô ở bán kính 1e-7 … 1e-4
// rad) ở res 9 / 12 / 15; quanh mỗi đỉnh và trung điểm cạnh lấy điểm lệch 1e-12 … 1e-6° theo 8 hướng. Mỗi điểm phải nằm trong hộp của ô mà
// latLngToCell gán cho nó. Test cũng đo phần điểm vượt ra ngoài hộp CHƯA nới: ở res 15 nó phải lớn hơn kCellBoxMarginDeg (tức là thiếu số hạng
// acos thì hộp sai — test này bắt đúng lỗi đó), và hằng số K = độ vượt theo cung × sin r / u phải nhỏ hơn kCellBoxAcosK với khoảng dư.
TEST(CellBox, FaceCentreNeighbourhoodNeedsAcosMargin) {
  using coarse_test::V3;
  constexpr double kU = 1.1102230246251565e-16;
  for (int res : {9, 12, 15}) {
    std::vector<H3Index> cells;
    auto add_at = [&](V3 v) {
      double x, y;
      coarse_test::to_deg(v, x, y);
      LatLng ll{y / kR2D, x / kR2D};
      H3Index c = 0;
      if (latLngToCell(&ll, res, &c) != E_SUCCESS) return;
      H3Index disk[19] = {};
      if (gridDisk(c, 2, disk) != E_SUCCESS) return;
      for (H3Index h : disk)
        if (h != 0) cells.push_back(h);
    };
    for (int f = 0; f < 20; ++f) {
      const LatLng& g = faceCenterGeo[f];
      const V3 c{std::cos(g.lat) * std::cos(g.lng), std::cos(g.lat) * std::sin(g.lng), std::sin(g.lat)};
      // cơ sở tiếp tuyến bất kỳ tại tâm mặt
      const V3 ax = std::fabs(c.z) < 0.9 ? V3{0, 0, 1} : V3{1, 0, 0};
      const V3 t1 = coarse_test::normalize(V3{c.y * ax.z - c.z * ax.y, c.z * ax.x - c.x * ax.z, c.x * ax.y - c.y * ax.x});
      const V3 t2{c.y * t1.z - c.z * t1.y, c.z * t1.x - c.x * t1.z, c.x * t1.y - c.y * t1.x};
      add_at(c);
      for (double r : {1e-7, 1e-6, 1e-5, 1e-4})
        for (int q = 0; q < 4; ++q) {
          const double ang = 0.3 + q * coarse_test::kPi / 2.0;
          add_at(coarse_test::normalize(c * std::cos(r) + (t1 * std::cos(ang) + t2 * std::sin(ang)) * std::sin(r)));
        }
    }
    std::sort(cells.begin(), cells.end());
    cells.erase(std::unique(cells.begin(), cells.end()), cells.end());
    std::size_t samples = 0, outside = 0;
    double worst = 0.0, max_excess = 0.0, max_k = 0.0;
    auto probe = [&](double x, double y) {
      LatLng ll{y / kR2D, x / kR2D};
      CellId c = 0;
      BBox b;
      double pad = 0.0;
      if (latLngToCell(&ll, res, &c) != E_SUCCESS || !cell_box_deg(c, b, &pad)) return;
      ++samples;
      if (!inside(b, x, y)) {
        ++outside;
        worst = std::max({worst, b.xmin - x, x - b.xmax, b.ymin - y, y - b.ymax});
      }
      const double excess = std::max({b.xmin + pad - x, x - (b.xmax - pad), b.ymin + pad - y, y - (b.ymax - pad)});
      if (excess > 0) {
        int face = 0;
        double sqd = 0;
        _geoToClosestFace(&ll, &face, &sqd);
        max_excess = std::max(max_excess, excess);
        const double cl = std::cos(ll.lat);  // theo cung: độ vượt trên trục kinh độ nhân cos(vĩ độ)
        const double arc = std::max({(b.xmin + pad - x) * cl, (x - (b.xmax - pad)) * cl, b.ymin + pad - y, y - (b.ymax - pad)});
        max_k = std::max(max_k, arc / kR2D * std::sqrt(sqd) / kU);  // dây cung ≈ sin r ở góc nhỏ
      }
    };
    for (H3Index c : cells) {
      CellBoundary cb;
      ASSERT_EQ(cellToBoundary(c, &cb), E_SUCCESS);
      for (int k = 0; k < cb.numVerts; ++k) {
        const LatLng& a = cb.verts[k];
        const LatLng& e = cb.verts[(k + 1) % cb.numVerts];
        for (double t : {0.0, 0.5}) {
          const double x = (a.lng * (1 - t) + e.lng * t) * kR2D, y = (a.lat * (1 - t) + e.lat * t) * kR2D;
          probe(x, y);
          for (int dx = -1; dx <= 1; ++dx)
            for (int dy = -1; dy <= 1; ++dy)
              if (dx != 0 || dy != 0)
                for (double d : {1e-12, 1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6}) probe(x + dx * d, y + dy * d);
        }
      }
    }
    EXPECT_EQ(outside, 0u) << "res " << res << ": " << outside << " điểm sát tâm mặt nằm ngoài hộp ô của mình (vượt tối đa " << worst << "°)";
    EXPECT_LT(max_k, kCellBoxAcosK / 4.0) << "res " << res << ": hằng số của luật u / sin r lớn hơn dự kiến";
    if (res == 15) {
      EXPECT_GT(max_excess, kCellBoxMarginDeg) << "không còn tái hiện được sai số acos của libh3: xem lại test";
    }
    std::printf("[cellbox-centre] res %2d: %zu ô, %zu điểm; vượt hộp chưa nới tối đa %.3g° (K = %.3g), ngoài hộp đã nới: %zu\n", res, cells.size(),
                samples, max_excess, max_k, outside);
  }
}

// §25, đầu-cuối: dựng đúng tình huống làm bản trước §25 trả SAI. Tìm điểm p mà latLngToCell gán cho ô c dù p nằm ngoài khoảng kinh độ của
// các đỉnh của c (dọc cung tròn lớn kinh độ đơn điệu nên p chắc chắn ngoài vùng của c), rồi đặt một cạnh đa giác vào giữa p và c: hộp của c
// (nới theo §19) không chạm cạnh nên c là Cin, và p được trả «trong» dù nằm ngoài đa giác. Với số hạng acos, hộp của c chạm cạnh đó, c thành
// ô biên và p được kiểm chính xác.
TEST(CellBox, IndexExactWherePolygonEdgeSeparatesMisplacedPointFromItsCell) {
  const int res = 15;
  std::size_t cases = 0, wrong = 0;
  for (int f = 0; f < 20 && cases < 60; ++f) {
    LatLng centre = faceCenterGeo[f];
    H3Index c0 = 0;
    ASSERT_EQ(latLngToCell(&centre, res, &c0), E_SUCCESS);
    H3Index disk[19] = {};
    ASSERT_EQ(gridDisk(c0, 2, disk), E_SUCCESS);
    for (H3Index c : disk) {
      if (c == 0) continue;
      CellBoundary cb;
      ASSERT_EQ(cellToBoundary(c, &cb), E_SUCCESS);
      double xmin = 1e300, xmax = -1e300, ymin = 1e300, ymax = -1e300, y_at_xmax = 0, y_at_xmin = 0;
      for (int k = 0; k < cb.numVerts; ++k) {
        const double x = cb.verts[k].lng * kR2D, y = cb.verts[k].lat * kR2D;
        if (x > xmax) xmax = x, y_at_xmax = y;
        if (x < xmin) xmin = x, y_at_xmin = y;
        ymin = std::min(ymin, y), ymax = std::max(ymax, y);
      }
      if (xmax - xmin > 1.0 || std::fabs(ymax) > 80.0) continue;  // antimeridian / sát cực: ngoài phạm vi của hộp phẳng
      for (int side : {+1, -1})
        for (double d : {4e-9, 1e-8, 2e-8, 4e-8})
          for (int j = -6; j <= 6; ++j) {
            const Point p{(side > 0 ? xmax : xmin) + side * d, (side > 0 ? y_at_xmax : y_at_xmin) + j * 2e-9};
            LatLng ll{p.y / kR2D, p.x / kR2D};
            CellId got = 0;
            if (latLngToCell(&ll, res, &got) != E_SUCCESS || got != c) continue;  // chỉ lấy điểm bị gán nhầm vào c
            const double xe = (side > 0 ? xmax : xmin) + side * 0.5 * d;        // cạnh đa giác nằm giữa c và p
            const double far = (side > 0 ? xmin : xmax) - side * 5e-5;
            Polygon poly;
            poly.rings.push_back({{std::min(xe, far), ymin - 5e-5}, {std::max(xe, far), ymin - 5e-5},
                                  {std::max(xe, far), ymax + 5e-5}, {std::min(xe, far), ymax + 5e-5}});
            const TriStateIndex idx = TriStateIndex::build(poly, res);
            std::uint8_t out = 2;
            idx.contains_batch(&p.x, &p.y, 1, &out);
            const bool truth = point_in_polygon_exact(poly, p);
            ASSERT_FALSE(truth);  // p nằm ngoài cạnh xe
            ++cases;
            if ((out != 0) != truth && wrong++ < 5)
              ADD_FAILURE() << "mặt " << f << ": p = (" << p.x << ", " << p.y << ") cách đỉnh của ô " << d << "° được trả «trong»";
          }
    }
  }
  EXPECT_GT(cases, 0u) << "không tìm được điểm bị libh3 gán nhầm ô: test không còn kiểm §25";
  EXPECT_EQ(wrong, 0u) << wrong << " / " << cases << " điểm bị gán nhầm ô cho kết quả sai";
  std::printf("[cellbox-centre] đầu-cuối res %d: %zu điểm bị gán nhầm ô có cạnh đa giác chen giữa, %zu kết quả sai\n", res, cases, wrong);
}

// §29: hộp vùng tiền tố chứa mọi điểm mà ô của nó ở một res mịn hơn bất kỳ có c làm tổ tiên theo mã, và chứa hộp ô hình học. Đếm cả phần
// điểm mà tổ tiên theo mã khác ô hình học (phân cấp H3 không lồng nhau) — đó là các điểm làm sai một chỉ mục dựng theo vùng ô hình học.
TEST(PrefixBox, ContainsEveryPointWhoseFineCellDescendsFromTheCell) {
  std::mt19937_64 rng(29);
  const int n = pip_test::scaled(40000);
  for (int res = 0; res <= 14; ++res) {
    const coarse_test::Pts p = test_points(rng, n);
    std::uniform_int_distribution<int> fine(res + 1, 15);
    std::size_t checked = 0, outside = 0, fb = 0, differ = 0, not_superset = 0;
    double worst = 0.0;
    for (std::size_t i = 0; i < p.size(); ++i) {
      LatLng ll{p.lat[i] / kR2D, p.lon[i] / kR2D};
      const int f = fine(rng);
      CellId cf = 0, c = 0, geo = 0;
      ASSERT_EQ(latLngToCell(&ll, f, &cf), E_SUCCESS);
      ASSERT_EQ(cellToParent(cf, res, &c), E_SUCCESS);
      ASSERT_EQ(latLngToCell(&ll, res, &geo), E_SUCCESS);
      differ += c != geo;
      BBox b, bc;
      if (!prefix_box_deg(c, b)) {
        ++fb;
        continue;
      }
      ++checked;
      if (cell_box_deg(c, bc) && (bc.xmin < b.xmin || bc.ymin < b.ymin || bc.xmax > b.xmax || bc.ymax > b.ymax)) ++not_superset;
      if (!inside(b, p.lon[i], p.lat[i])) {
        ++outside;
        worst = std::max({worst, b.xmin - p.lon[i], p.lon[i] - b.xmax, b.ymin - p.lat[i], p.lat[i] - b.ymax});
      }
    }
    EXPECT_EQ(outside, 0u) << "res " << res << ": " << outside << " điểm nằm ngoài hộp tiền tố của tổ tiên (vượt " << worst << "°)";
    EXPECT_EQ(not_superset, 0u) << "res " << res;
    // Ô sát cạnh mặt (≤ 2.5ρR) đi Fallback: ở res 0–2 đó là phần lớn mặt cầu (và 40% điểm thử nằm ở biên mặt / đỉnh / dải cực theo chủ đích).
    if (res >= 3) {
      EXPECT_GT(checked, p.size() / 2) << "res " << res << ": quá nhiều ô Fallback";
    }
    std::printf("[prefixbox] res %2d: %zu điểm trong hộp tiền tố, %zu ở ô Fallback; tổ tiên theo mã ≠ ô hình học ở %.2f%% điểm\n", res,
                checked, fb, 100.0 * static_cast<double>(differ) / static_cast<double>(p.size()));
  }
}

// §29: ca đầu-cuối. Chỉ mục dựng theo vùng tiền tố trả đúng vị từ exact khi tra bằng tổ tiên của ô res 15; chỉ mục dựng theo vùng ô hình
// học thì sai ở một số điểm (đó là cách làm phổ biến: lưu mã res 15 rồi cellToParent).
TEST(PrefixBox, IndexExactWhenQueriedWithAncestorsOfFineCells) {
  const Polygon poly = pip::gen::make_star_polygon(400, 7, 106.0, 16.0, 0.02, 0.4);  // ~2 km, cạnh ~30–300 m
  const AcceleratedPip gt(poly);
  std::mt19937_64 rng(291);
  std::normal_distribution<double> jitter(0.0, 1e-4);  // ~10 m quanh cạnh: ô biên và ô kề ô biên ở res 9..12
  for (int res : {9, 11, 12}) {
    TriStateOptions o_pref, o_geo;
    o_pref.prefix_cells = true;
    const TriStateIndex ip = TriStateIndex::build(poly, res, o_pref), ig = TriStateIndex::build(poly, res, o_geo);
    std::size_t n = 0, wrong_pref = 0, wrong_geo = 0, differ = 0;
    std::vector<double> lon, lat;
    std::vector<CellId> anc;
    const auto& ring = poly.rings[0];
    std::uniform_real_distribution<double> t01(0.0, 1.0);
    for (int k = 0; k < pip_test::scaled(200000); ++k) {
      const Point& a = ring[k % ring.size()];
      const Point& b = ring[(k + 1) % ring.size()];
      const double t = t01(rng);
      const double x = a.x + t * (b.x - a.x) + jitter(rng), y = a.y + t * (b.y - a.y) + jitter(rng);
      LatLng ll{y / kR2D, x / kR2D};
      CellId c15 = 0, c = 0, geo = 0;
      ASSERT_EQ(latLngToCell(&ll, 15, &c15), E_SUCCESS);
      ASSERT_EQ(cellToParent(c15, res, &c), E_SUCCESS);
      ASSERT_EQ(latLngToCell(&ll, res, &geo), E_SUCCESS);
      if (c == geo) continue;  // chỉ giữ điểm mà phân cấp không lồng nhau
      ++differ;
      lon.push_back(x);
      lat.push_back(y);
      anc.push_back(c);
    }
    n = lon.size();
    std::vector<std::uint8_t> out_p(n), out_g(n);
    ip.contains_batch_cells(lon.data(), lat.data(), anc.data(), n, out_p.data());
    ig.contains_batch_cells(lon.data(), lat.data(), anc.data(), n, out_g.data());
    for (std::size_t i = 0; i < n; ++i) {
      const bool want = gt.contains({lon[i], lat[i]});
      wrong_pref += (out_p[i] != 0) != want;
      wrong_geo += (out_g[i] != 0) != want;
    }
    EXPECT_GT(differ, 100u) << "res " << res;
    EXPECT_EQ(wrong_pref, 0u) << "res " << res << ": chỉ mục vùng tiền tố sai " << wrong_pref << " / " << n;
    std::printf("[prefixbox-e2e] res %d: %zu điểm có tổ tiên ≠ ô hình học; sai: vùng tiền tố %zu, vùng ô hình học %zu\n", res, n,
                wrong_pref, wrong_geo);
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
