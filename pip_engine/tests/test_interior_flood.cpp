// Loang vùng Cin theo khối (§16.5): hai giả định cấu trúc H3 được kiểm TOÀN CẦU, và kết quả phải GIỐNG HỆT loang từng ô.
#include <gtest/gtest.h>

#include <h3api.h>

#include <algorithm>
#include <cmath>
#include <vector>

#include "data_generator.hpp"
#include "pip/dggs/interior_flood.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "test_util.hpp"

using namespace pip;

namespace {

// (1) ô kề nhau khác khối => tổ tiên (res-2) cách đúng 1 vòng; (2) kề nội khối == block_adjacency(res) với mọi tổ tiên lục giác.
void check_global(int res) {
  const CellBlockCodec codec(res);
  const std::array<std::uint64_t, 49> adj = block_adjacency(res);
  CellId base[122];
  getRes0Cells(base);
  std::size_t cells = 0, cross = 0, bad_ring = 0, bad_adj = 0;
  for (CellId b : base) {
    int64_t n = 0;
    cellToChildrenSize(b, res, &n);
    std::vector<CellId> all(static_cast<std::size_t>(n));
    ASSERT_EQ(cellToChildren(b, res, all.data()), E_SUCCESS);
    for (CellId c : all) {
      ++cells;
      CellId pc = 0;
      cellToParent(c, res - 2, &pc);
      CellId ring_c[7] = {};
      gridDisk(pc, 1, ring_c);
      CellId nb[7] = {};
      gridDisk(c, 1, nb);
      std::uint64_t got = 0;
      for (CellId x : nb) {
        if (x == 0 || x == c) continue;
        if (codec.key(x) == codec.key(c)) {
          got |= std::uint64_t{1} << codec.local(x);
          continue;
        }
        ++cross;
        CellId px = 0;
        cellToParent(x, res - 2, &px);
        if (std::find(ring_c, ring_c + 7, px) == ring_c + 7) ++bad_ring;
      }
      if (!isPentagon(pc) && got != adj[codec.local(c)]) ++bad_adj;
    }
  }
  EXPECT_EQ(bad_ring, 0u) << "res " << res;
  EXPECT_EQ(bad_adj, 0u) << "res " << res;
  std::printf("[flood] res %d: %zu ô, %zu cặp kề khác khối, 0 vi phạm vòng-1, 0 vi phạm bảng kề nội khối\n", res, cells, cross);
}

std::vector<CellId> interior_cells(const TriStateIndex& idx) {
  std::vector<CellId> v;
  idx.for_each_interior_cell([&](CellId c) { v.push_back(c); });
  std::sort(v.begin(), v.end());
  return v;
}

void expect_same(const Polygon& poly, int res, const char* what) {
  TriStateOptions a, b;
  a.flood = FloodMode::Blocks;
  b.flood = FloodMode::Cells;
  const TriStateIndex ia = TriStateIndex::build(poly, res, a), ib = TriStateIndex::build(poly, res, b);
  const std::vector<CellId> ca = interior_cells(ia), cb = interior_cells(ib);
  EXPECT_EQ(ca, cb) << what << " res " << res;
  EXPECT_EQ(ia.stats().n_interior, ib.stats().n_interior) << what << " res " << res;
  EXPECT_EQ(ia.stats().n_boundary, ib.stats().n_boundary) << what << " res " << res;
  EXPECT_EQ(ia.stats().n_fallback, ib.stats().n_fallback) << what << " res " << res;
  EXPECT_EQ(ia.stats().n_blocks, ib.stats().n_blocks) << what << " res " << res;
  EXPECT_EQ(ia.memory_report().total(), ib.memory_report().total()) << what << " res " << res;
  std::printf("[flood] %-22s res %2d: %8zu ô Cin, %6zu ô biên, %4zu fallback — Blocks %.3f s vs Cells %.3f s (pha loang %.3f vs %.3f s)\n", what, res,
              ia.stats().n_interior, ia.stats().n_boundary, ia.stats().n_fallback, ia.stats().build_seconds, ib.stats().build_seconds,
              ia.stats().phase.flood, ib.stats().phase.flood);
}

}  // namespace

TEST(InteriorFlood, GlobalAssumptionsHold) {
  for (int res : pip_test::quick_mode() ? std::vector<int>{2, 3} : std::vector<int>{2, 3, 4, 5}) check_global(res);
}

TEST(InteriorFlood, BlocksEqualCellsOnStarPolygonWithHoles) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  for (int res : {2, 3, 5, 6, 7, 8, 9}) expect_same(poly, res, "sao + 3 lỗ");
}

TEST(InteriorFlood, BlocksEqualCellsOnFractalCoast) {
  const Polygon poly = gen::make_fractal_polygon(pip_test::quick_mode() ? 800 : 4000, 7, 105.85, 21.03, 0.5, 0.12, 2, 200);
  for (int res : {4, 6, 8, 9}) expect_same(poly, res, "bờ biển fractal");
  expect_same(gen::make_fractal_polygon(pip_test::quick_mode() ? 800 : 3000, 9, 12.0, 45.0, 3.0, 0.12, 2, 300), 7, "fractal rộng 6°");
}

// Đa giác bao quanh từng ô ngũ giác (res 1 và 2): khối có tổ tiên ngũ giác đi đường từng ô, các khối thuần kề nó vẫn phải được loang đúng.
TEST(InteriorFlood, BlocksEqualCellsAroundPentagons) {
  CellId pent[12];
  ASSERT_EQ(getPentagons(2, pent), E_SUCCESS);
  const std::size_t n_pent = pip_test::quick_mode() ? 3 : 12;
  for (std::size_t i = 0; i < n_pent; ++i) {
    LatLng ll;
    cellToLatLng(pent[i], &ll);
    const double lon = ll.lng * 180.0 / 3.14159265358979323846, lat = ll.lat * 180.0 / 3.14159265358979323846;
    if (std::abs(lat) > 80.0) continue;  // gần cực: đa giác phẳng quanh tâm không còn hợp lệ trong hộp lon/lat
    const Polygon poly = gen::make_star_polygon(300, 40 + i, lon, lat, 7.0, 0.2, 1);
    if (poly.bbox().xmin < -179.0 || poly.bbox().xmax > 179.0) continue;
    for (int res : {4, 5}) expect_same(poly, res, "quanh ô ngũ giác");
  }
}

TEST(InteriorFlood, BlocksEqualCellsAcrossAntimeridianPolePentagonsAndLargeAreas) {
  // cắt antimeridian (ô Fallback nằm giữa vùng Cin)
  expect_same(Polygon{{{{178.0, -2.0}, {180.0, -2.0}, {180.0, 2.0}, {178.0, 2.0}}}}, 5, "sát antimeridian");
  // lớn, chứa ngũ giác (ô ngũ giác ở res 0..: bao quanh khu vực gần Địa Trung Hải / Đại Tây Dương), nhiều hoán vị res
  expect_same(gen::make_star_polygon(600, 3, 10.0, 40.0, 25.0, 0.3, 2), 3, "rộng 50° + lỗ");
  expect_same(gen::make_star_polygon(600, 3, 10.0, 40.0, 25.0, 0.3, 2), 4, "rộng 50° + lỗ");
  // sát cực (ô có |lat| > 89 là Fallback)
  expect_same(Polygon{{{{-60.0, 80.0}, {60.0, 80.0}, {170.0, 84.0}, {-170.0, 84.0}}}}, 4, "vĩ độ cao");
  // đa giác rất bé (nhỏ hơn một khối): không có khối thuần nào
  expect_same(Polygon{{{{2.30, 48.85}, {2.31, 48.85}, {2.31, 48.86}, {2.30, 48.86}}}}, 8, "bé hơn một khối");
}
