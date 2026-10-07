#include <gtest/gtest.h>

#include <random>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/core/bbox_edge_set.hpp"

using namespace pip;

TEST(SegmentRect, Cases) {
  const BBox r{0, 0, 2, 2};
  EXPECT_TRUE(segment_intersects_rect({-1, -1}, {3, 3}, r));   // xuyên qua
  EXPECT_TRUE(segment_intersects_rect({1, 1}, {5, 5}, r));     // một đầu trong
  EXPECT_TRUE(segment_intersects_rect({-1, 2}, {3, 2}, r));    // chạm cạnh trên
  EXPECT_TRUE(segment_intersects_rect({2, 2}, {4, 4}, r));     // chạm góc
  EXPECT_FALSE(segment_intersects_rect({-1, 3}, {3, 4}, r));   // trên hẳn
  EXPECT_FALSE(segment_intersects_rect({2.5, -1}, {4, 5}, r));  // bbox rời nhau
  EXPECT_FALSE(segment_intersects_rect({-1, 1.5}, {1.5, 4}, r));  // bbox giao nhưng đường thẳng không giao
  EXPECT_FALSE(segment_intersects_rect({-2, 1}, {1, 4}, r));   // lướt qua góc ngoài
}

TEST(AcceleratedPip, MatchesBruteForce) {
  std::mt19937_64 rng(31337);
  const Polygon poly = gen::make_star_polygon(3000, 5, 0.0, 0.0, 1.0, 0.4, 5);
  AcceleratedPip fast(poly);
  const auto pts = gen::make_uniform_points(poly.bbox(), 20000, 1);
  const auto hard = gen::make_boundary_points(poly, 20000, 2);
  for (const auto* v : {&pts, &hard})
    for (const Point& p : *v) ASSERT_EQ(fast.contains(p), point_in_polygon_exact(poly, p));
}

TEST(AcceleratedPip, IntegerTies) {
  std::mt19937_64 rng(4);
  std::uniform_int_distribution<int> c(0, 12);
  for (int it = 0; it < 1500; ++it) {
    Polygon poly;
    for (int r = 0, nr = 1 + static_cast<int>(rng() % 3); r < nr; ++r) {
      std::vector<Point> ring;
      for (int k = 0, n = 3 + static_cast<int>(rng() % 8); k < n; ++k) ring.push_back({double(c(rng)), double(c(rng))});
      poly.rings.push_back(ring);
    }
    AcceleratedPip fast(poly);
    for (double x = -1; x <= 13; x += 0.5)
      for (double y = -1; y <= 13; y += 0.5) ASSERT_EQ(fast.contains({x, y}), point_in_polygon_exact(poly, {x, y}));
  }
}

TEST(BBoxEdgeSet, FastBuildViaIndexMatchesBruteBuild) {
  const Polygon poly = gen::make_star_polygon(1500, 8, 0.0, 0.0, 1.0, 0.4, 2);
  AcceleratedPip fast(poly);
  std::mt19937_64 rng(2);
  std::uniform_real_distribution<double> u(-0.9, 0.9), w(1e-4, 0.1);
  for (int it = 0; it < 300; ++it) {
    const double cx = u(rng), cy = u(rng), hw = w(rng), hh = w(rng);
    const BBox box{cx - hw, cy - hh, cx + hw, cy + hh};
    BBoxEdgeSet a(box);
    fast.index().query(box.xmin, box.xmax, [&](const Edge& e) { a.add_edge(e); });
    a.finalize();
    const BBoxEdgeSet b = BBoxEdgeSet::build(poly, box);
    ASSERT_EQ(a.edges.size(), b.edges.size());
    ASSERT_EQ(a.breakpoints, b.breakpoints);
    ASSERT_EQ(a.u0, b.u0);
  }
}

TEST(BBoxEdgeSet, PairCancellationShrinksBreakpoints) {
  // Chuỗi đơn điệu hẳn phía trên hộp: các đỉnh trung gian tự hủy, chỉ còn 2 đầu mút.
  Polygon poly{{{{0, 10}, {1, 11}, {2, 10.5}, {3, 12}, {4, 11}, {4, 20}, {0, 20}}}};
  const BBoxEdgeSet s = BBoxEdgeSet::build(poly, {0.5, 0, 3.5, 1});
  EXPECT_GT(s.raw_breakpoints, s.breakpoints.size());
  for (double px : {0.6, 1.5, 2.5, 3.4})
    EXPECT_EQ(s.contains({px, 0.5}), point_in_polygon_exact(poly, {px, 0.5}));
}
