#include <gtest/gtest.h>

#include <h3api.h>

#include <cmath>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/engine/juhasz_baseline.hpp"

using namespace pip;

namespace {
constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;

CellId cell_of(Point p, int res) {
  LatLng ll{p.y * kDeg2Rad, p.x * kDeg2Rad};
  H3Index c = 0;
  latLngToCell(&ll, res, &c);
  return c;
}

// So Tri-State với ground truth brute force trên điểm đều + điểm bám biên.
void expect_exact(const Polygon& poly, int res, std::size_t n_uniform, std::size_t n_hard, std::uint64_t seed) {
  const TriStateIndex idx = TriStateIndex::build(poly, res);
  std::size_t viol = 0, mismatches = 0, stage1 = 0, bound = 0;
  auto check = [&](const std::vector<Point>& pts) {
    for (const Point& p : pts) {
      QueryPath path;
      const bool got = idx.contains(p, &path);
      if (path == QueryPath::BoxViolation) ++viol;
      if (path == QueryPath::Stage1In || path == QueryPath::Stage1Out) ++stage1;
      if (path == QueryPath::Stage1In || path == QueryPath::Stage1Out || path == QueryPath::Stage2) ++bound;
      if (got != point_in_polygon_exact(poly, p)) {
        if (mismatches++ < 5) ADD_FAILURE() << "p=(" << p.x << "," << p.y << ") res=" << res << " path=" << static_cast<int>(path);
      }
    }
  };
  check(gen::make_uniform_points(poly.bbox(), n_uniform, seed));
  check(gen::make_boundary_points(poly, n_hard, seed + 1));
  EXPECT_EQ(mismatches, 0u);
  EXPECT_EQ(viol, 0u);
  std::printf("[tri] res=%d Cin=%zu Cbound=%zu Fallback=%zu | Stage1 resolves %.1f%% of boundary-cell queries\n", res,
              idx.stats().n_interior, idx.stats().n_boundary, idx.stats().n_fallback,
              bound ? 100.0 * static_cast<double>(stage1) / static_cast<double>(bound) : 0.0);
}
}  // namespace

TEST(TriState, ExactOnStarPolygonWithHoles) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  for (int res : {6, 7, 8, 9}) expect_exact(poly, res, 60000, 40000, 100 + res);
}

TEST(TriState, ExactAtHighResolution) {
  const Polygon poly = gen::make_star_polygon(400, 5, 2.35, 48.85, 0.02, 0.3, 2);
  expect_exact(poly, 11, 30000, 30000, 7);
}

TEST(TriState, EveryEdgeSampleLandsInBoundaryCell) {
  // Thuộc tính cốt lõi của rasterization bảo toàn: mẫu dày dọc mọi cạnh phải rơi vào ô Boundary/Fallback.
  const Polygon poly = gen::make_star_polygon(800, 3, 10.0, 50.0, 0.2, 0.4, 2);
  for (int res : {6, 8, 9}) {
    const TriStateIndex idx = TriStateIndex::build(poly, res);
    std::size_t bad = 0, total = 0;
    for_each_edge(poly, [&](const Edge& e) {
      for (int i = 0; i <= 64; ++i) {
        const double t = i / 64.0;
        const Point s{e.x0 + t * (e.x1 - e.x0), e.y0 + t * (e.y1 - e.y0)};
        const CellState st = idx.state_of(cell_of(s, res));
        ++total;
        if (st != CellState::Boundary && st != CellState::Fallback) ++bad;
      }
    });
    EXPECT_EQ(bad, 0u) << "res=" << res << " total=" << total;
  }
}

TEST(TriState, InteriorCellsAreInside) {
  const Polygon poly = gen::make_star_polygon(600, 9, 0.0, 0.0, 0.3, 0.3, 2);
  const TriStateIndex idx = TriStateIndex::build(poly, 8);
  AcceleratedPip pip(poly);
  std::size_t checked = 0, bad = 0;
  idx.for_each_interior_cell([&](CellId c) {
    LatLng ll;
    cellToLatLng(c, &ll);
    ++checked;
    if (!pip.contains({ll.lng / kDeg2Rad, ll.lat / kDeg2Rad})) ++bad;
  });
  EXPECT_GT(checked, 100u);
  EXPECT_EQ(bad, 0u);
}

TEST(TriState, AntimeridianCellsFallBackAndStayExact) {
  // Hình chữ nhật sát kinh tuyến 180: các ô cắt antimeridian phải đi đường Fallback nhưng vẫn đúng.
  Polygon poly{{{{179.4, -0.6}, {180.0, -0.6}, {180.0, 0.6}, {179.4, 0.6}}}};
  const TriStateIndex idx = TriStateIndex::build(poly, 6);
  EXPECT_GT(idx.stats().n_fallback, 0u);
  std::size_t mism = 0;
  for (const Point& p : gen::make_uniform_points({179.3, -0.7, 180.0, 0.7}, 40000, 21))
    if (idx.contains(p) != point_in_polygon_exact(poly, p)) ++mism;
  EXPECT_EQ(mism, 0u);
}

TEST(TriState, JuhaszBaselineHasBoundaryErrorsTriStateDoesNot) {
  const Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  const int res = 8;
  const TriStateIndex idx = TriStateIndex::build(poly, res);
  const JuhaszBaseline juh(idx, res);
  const auto pts = gen::make_uniform_points(poly.bbox(), 200000, 77);
  std::size_t tri_err = 0, juh_err = 0;
  for (const Point& p : pts) {
    const bool truth = point_in_polygon_exact(poly, p);
    tri_err += (idx.contains(p) != truth);
    juh_err += (juh.contains(p) != truth);
  }
  std::printf("[juhasz] errors=%zu / %zu points (%.3f%%), tri-state errors=%zu\n", juh_err, pts.size(),
              100.0 * static_cast<double>(juh_err) / static_cast<double>(pts.size()), tri_err);
  EXPECT_EQ(tri_err, 0u);
  EXPECT_GT(juh_err, 0u);
}

TEST(TriState, BatchApiMatchesGroundTruthWithBothEncoders) {
  const Polygon poly = gen::make_star_polygon(1200, 21, 105.8, 21.0, 0.25, 0.35, 3);
  for (int res : {7, 9}) {
    const TriStateIndex idx = TriStateIndex::build(poly, res);
    const JuhaszBaseline juh(idx, res);
    auto uniform = gen::make_uniform_points(poly.bbox(), 50000, 3);
    auto hard = gen::make_boundary_points(poly, 50000, 4);
    uniform.insert(uniform.end(), hard.begin(), hard.end());
    std::vector<std::uint8_t> a(uniform.size()), b(uniform.size()), j1(uniform.size()), j2(uniform.size());
    EncodeStats st;
    idx.contains_batch(uniform.data(), uniform.size(), a.data(), nullptr, true, &st);
    idx.contains_batch(uniform.data(), uniform.size(), b.data(), nullptr, false);
    std::vector<double> lon(uniform.size()), lat(uniform.size());
    for (std::size_t i = 0; i < uniform.size(); ++i) { lon[i] = uniform[i].x; lat[i] = uniform[i].y; }
    juh.contains_batch(lon.data(), lat.data(), lon.size(), j1.data(), true);
    juh.contains_batch(lon.data(), lat.data(), lon.size(), j2.data(), false);
    std::size_t bad_truth = 0, bad_enc = 0, bad_juh = 0;
    for (std::size_t i = 0; i < uniform.size(); ++i) {
      bad_truth += (a[i] != static_cast<std::uint8_t>(point_in_polygon_exact(poly, uniform[i])));
      bad_enc += (a[i] != b[i]);
      bad_juh += (j1[i] != j2[i]) + (j1[i] != static_cast<std::uint8_t>(juh.contains(uniform[i])));
    }
    EXPECT_EQ(bad_truth, 0u) << "res " << res;
    EXPECT_EQ(bad_enc, 0u) << "res " << res;
    EXPECT_EQ(bad_juh, 0u) << "res " << res;
    EXPECT_EQ(st.n, uniform.size());
  }
}

// §15: tập phủ của Juhász lấy từ polygonToCells (libh3) phải TRÙNG tập Cin + ô biên có tâm trong đa giác của Tri-State (cùng quy tắc
// tâm ô), kể cả với lỗ và nhiều phần; join với cell id mã hóa sẵn (pre-indexed) phải cho đúng kết quả của đường mã hóa + join.
TEST(TriState, JuhaszH3CoverEqualsCenterInSetAndPreIndexedJoinAgrees) {
  Polygon poly = gen::make_star_polygon(1500, 11, 105.8, 21.0, 0.25, 0.35, 3);
  const Polygon island = gen::make_star_polygon(300, 12, 106.4, 21.4, 0.08, 0.3);
  poly.rings.insert(poly.rings.end(), island.rings.begin(), island.rings.end());
  for (int res : {7, 8}) {
    const TriStateIndex idx = TriStateIndex::build(poly, res);
    const std::vector<CellId> cover = JuhaszBaseline::h3_cover(poly, res);
    CellHash center_in(cover.size() + 16);
    idx.for_each_interior_cell([&](CellId c) { center_in.insert(c, 1); });
    idx.for_each_boundary_cell([&](CellId c, std::size_t k) {
      if (idx.boundary_center_in(k)) center_in.insert(c, 1);
    });
    std::size_t only_h3 = 0;
    for (CellId c : cover) only_h3 += !center_in.contains(c);
    EXPECT_EQ(cover.size(), center_in.size()) << "res " << res;
    EXPECT_EQ(only_h3, 0u) << "res " << res;

    const JuhaszBaseline from_idx(idx, res), from_h3(res, cover);
    auto pts = gen::make_uniform_points(poly.bbox(), 60000, 5);
    const auto hard = gen::make_boundary_points(poly, 20000, 6);
    pts.insert(pts.end(), hard.begin(), hard.end());
    std::vector<double> lon(pts.size()), lat(pts.size());
    std::vector<CellId> cells(pts.size());
    for (std::size_t i = 0; i < pts.size(); ++i) {
      lon[i] = pts[i].x;
      lat[i] = pts[i].y;
      cells[i] = cell_of(pts[i], res);
    }
    std::vector<std::uint8_t> a(pts.size()), b(pts.size()), c(pts.size()), t(pts.size()), u(pts.size());
    from_idx.contains_batch(lon.data(), lat.data(), pts.size(), a.data());
    from_h3.contains_batch(lon.data(), lat.data(), pts.size(), b.data());
    from_h3.contains_batch_cells(cells.data(), pts.size(), c.data());
    idx.contains_batch(lon.data(), lat.data(), pts.size(), t.data());
    idx.contains_batch_cells(lon.data(), lat.data(), cells.data(), pts.size(), u.data());
    std::size_t bad_juh = 0, bad_tri = 0;
    for (std::size_t i = 0; i < pts.size(); ++i) {
      bad_juh += (a[i] != b[i]) + (b[i] != c[i]);
      bad_tri += (t[i] != u[i]) + (t[i] != static_cast<std::uint8_t>(point_in_polygon_exact(poly, pts[i])));
    }
    EXPECT_EQ(bad_juh, 0u) << "res " << res;
    EXPECT_EQ(bad_tri, 0u) << "res " << res;
  }
}

TEST(DataGenerator, FibonacciLatticeIsGlobalAndEqualArea) {
  constexpr std::size_t n = 100000;
  std::vector<double> lon(n), lat(n);
  gen::fill_fibonacci_soa(n, lon.data(), lat.data());
  std::size_t north = 0, tropics = 0, bad = 0;
  for (std::size_t i = 0; i < n; ++i) {
    bad += !(lon[i] >= -180.0 && lon[i] < 180.0 && lat[i] > -90.0 && lat[i] < 90.0);
    north += lat[i] > 0.0;
    tropics += std::fabs(lat[i]) < 30.0;  // diện tích dải |vĩ độ| < 30° = sin(30°) = một nửa mặt cầu
  }
  EXPECT_EQ(bad, 0u);
  EXPECT_EQ(north, n / 2);
  EXPECT_NEAR(static_cast<double>(tropics) / n, 0.5, 1e-3);
}

TEST(DataGenerator, UrbanPointsAreDeterministicClustersAroundInteriorCenters) {
  const Polygon poly = gen::make_star_polygon(800, 31, -0.12, 51.5, 0.3, 0.3);
  const AcceleratedPip exact(poly);
  auto inside = [&](Point p) { return exact.contains(p); };
  const auto a = gen::make_urban_points(poly, 50000, 7, inside);
  const auto b = gen::make_urban_points(poly, 50000, 7, inside);
  ASSERT_EQ(a.size(), 50000u);
  std::size_t in = 0, same = 0;
  for (std::size_t i = 0; i < a.size(); ++i) {
    in += exact.contains(a[i]);
    same += a[i].x == b[i].x && a[i].y == b[i].y;
  }
  EXPECT_EQ(same, a.size());
  EXPECT_GT(in, a.size() / 2);   // tâm cụm nằm trong đa giác
  EXPECT_LT(in, a.size());       // cụm «rộng» tràn qua biên
}
