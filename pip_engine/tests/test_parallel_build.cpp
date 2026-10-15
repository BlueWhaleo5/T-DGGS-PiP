// Dựng chỉ mục song song (§18): TriStateOptions::build_threads chỉ đổi tốc độ, KHÔNG đổi chỉ mục.
//   Với 1, 2, 3, 0 (= mọi luồng) luồng dựng ra: cùng số ô Cin / biên / Fallback / khối / mẫu cạnh, cùng bảng khối (từng khối),
//   cùng hộp và cờ tâm của từng ô biên, và cùng đáp án truy vấn (điểm đều + điểm sát biên) = ground truth exact.
#include <gtest/gtest.h>

#include <algorithm>
#include <array>
#include <string>
#include <tuple>
#include <vector>

#include "data_generator.hpp"
#include "pip/dggs/tri_state_grid.hpp"
#include "test_util.hpp"

using namespace pip;

namespace {

using BlockRow = std::tuple<CellId, std::uint64_t, std::uint64_t, std::uint32_t>;

std::vector<BlockRow> blocks_of(const TriStateIndex& idx) {
  std::vector<BlockRow> v;
  idx.for_each_block([&](const CellBlockTable::Entry& e) { v.emplace_back(e.key, e.in_mask, e.bnd_mask, e.rank_base); });
  std::sort(v.begin(), v.end());
  return v;
}

std::vector<std::tuple<CellId, std::size_t, std::array<double, 4>, bool>> boundary_of(const TriStateIndex& idx) {
  std::vector<std::tuple<CellId, std::size_t, std::array<double, 4>, bool>> v;
  idx.for_each_boundary_cell([&](CellId c, std::size_t k) {
    BBox b{};
    EXPECT_TRUE(idx.boundary_box(c, b));
    v.emplace_back(c, k, std::array<double, 4>{b.xmin, b.ymin, b.xmax, b.ymax}, idx.boundary_center_in(k));
  });
  std::sort(v.begin(), v.end(), [](const auto& l, const auto& r) { return std::get<0>(l) < std::get<0>(r); });
  return v;
}

void expect_same_index(const Polygon& poly, int res, const char* what) {
  TriStateOptions o1;
  o1.layout = StoreLayout::Fast;
  const TriStateIndex ref = TriStateIndex::build(poly, res, o1);
  const auto ref_blocks = blocks_of(ref);
  const auto ref_bnd = boundary_of(ref);
  const BBox box = poly.bbox();
  const auto pts = gen::make_uniform_points(box, pip_test::scaled(200000), 5);
  const auto bpts = gen::make_boundary_points_k(poly, pip_test::scaled(100000), 6, 3, 9);
  std::vector<double> lon, lat;
  for (const auto* src : {&pts, &bpts})
    for (const Point& p : *src) {
      lon.push_back(p.x);
      lat.push_back(p.y);
    }
  std::vector<std::uint8_t> want(lon.size());
  ref.contains_batch(lon.data(), lat.data(), lon.size(), want.data());

  for (unsigned threads : {2U, 3U, 0U}) {
    TriStateOptions o = o1;
    o.build_threads = threads;
    const TriStateIndex idx = TriStateIndex::build(poly, res, o);
    const std::string tag = std::string(what) + " res " + std::to_string(res) + " threads " + std::to_string(threads);
    EXPECT_EQ(idx.stats().n_boundary, ref.stats().n_boundary) << tag;
    EXPECT_EQ(idx.stats().n_interior, ref.stats().n_interior) << tag;
    EXPECT_EQ(idx.stats().n_fallback, ref.stats().n_fallback) << tag;
    EXPECT_EQ(idx.stats().n_blocks, ref.stats().n_blocks) << tag;
    EXPECT_EQ(idx.stats().n_raster_samples, ref.stats().n_raster_samples) << tag;
    EXPECT_EQ(idx.memory_report().total(), ref.memory_report().total()) << tag;
    EXPECT_TRUE(blocks_of(idx) == ref_blocks) << tag << ": bảng khối khác";
    EXPECT_TRUE(boundary_of(idx) == ref_bnd) << tag << ": ô biên khác (id / chỉ số k / hộp / center_in)";
    std::vector<std::uint8_t> got(lon.size());
    idx.contains_batch(lon.data(), lat.data(), lon.size(), got.data());
    std::size_t diff = 0;
    for (std::size_t i = 0; i < got.size(); ++i) diff += got[i] != want[i];
    EXPECT_EQ(diff, 0U) << tag << ": đáp án truy vấn khác";
  }
}

}  // namespace

TEST(ParallelBuild, StarWithHoles) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.6, 0.35, 3);
  for (int res : {6, 8, 9}) expect_same_index(poly, res, "sao + 3 lỗ");
}

TEST(ParallelBuild, FractalCoast) {
  const Polygon poly = gen::make_fractal_polygon(pip_test::quick_mode() ? 800 : 4000, 7, 105.85, 21.03, 1.0, 0.12, 2, 200);
  for (int res : {7, 9}) expect_same_index(poly, res, "bờ biển fractal");
}

TEST(ParallelBuild, FewEdgesAndWrapCells) {
  // Ít cạnh hơn một khúc (chỉ một luồng làm việc) và đa giác lớn ở vĩ độ cao (có ô Fallback / wrap).
  expect_same_index(gen::make_star_polygon(10, 3, 105.8, 21.0, 0.3, 0.5, 0), 8, "10 cạnh");
  expect_same_index(gen::make_star_polygon(400, 3, 10.0, 80.0, 6.0, 0.3, 1), 5, "vĩ độ cao");
}

TEST(ParallelBuild, LargePolygonFinestLevelsExerciseParallelFlood) {
  // Đa giác bán kính ~8° ở res 8: hàng chục nghìn khối thuần, các tầng BFS vượt ngưỡng song song (2048 khối) nên nhánh nhiều luồng được chạy thật.
  expect_same_index(gen::make_star_polygon(600, 3, 10.0, 40.0, 8.0, 0.3, 2), 8, "rộng 16° + lỗ");
}
