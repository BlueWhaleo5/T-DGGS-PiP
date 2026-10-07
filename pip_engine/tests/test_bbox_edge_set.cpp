#include <gtest/gtest.h>

#include <random>
#include <stdexcept>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/core/bbox_edge_set.hpp"
#include "pip/core/exact_predicates.hpp"

using pip::BBox;
using pip::BBoxEdgeSet;
using pip::Point;
using pip::Polygon;

// Đòi hỏi cốt lõi (docs/spec.md §2): với mọi p ∈ box,
//   BBoxEdgeSet::build(poly, box).contains(p) == point_in_polygon_exact(poly, p).

TEST(BBoxEdgeSet, RandomIntegerPolygonsAllTies) {
  std::mt19937_64 rng(2024);
  std::uniform_int_distribution<int> coord(0, 12);
  long long checked = 0;
  for (int it = 0; it < 3000; ++it) {
    Polygon poly;
    const int nrings = 1 + static_cast<int>(rng() % 3);
    for (int r = 0; r < nrings; ++r) {
      const int n = 3 + static_cast<int>(rng() % 8);
      std::vector<Point> ring;
      for (int k = 0; k < n; ++k) ring.push_back({static_cast<double>(coord(rng)), static_cast<double>(coord(rng))});
      poly.rings.push_back(std::move(ring));
    }
    int x0 = coord(rng), x1 = coord(rng), y0 = coord(rng), y1 = coord(rng);
    if (x0 > x1) std::swap(x0, x1);
    if (y0 > y1) std::swap(y0, y1);
    const BBox box{static_cast<double>(x0), static_cast<double>(y0), static_cast<double>(x1), static_cast<double>(y1)};
    const BBoxEdgeSet set = BBoxEdgeSet::build(poly, box);
    ASSERT_LE(set.breakpoints.size(), 2 * set.edges.size()) << "it=" << it;  // cận B ≤ 2K (spec §2.4)
    // lưới bước 0.5 phủ cả biên box, đỉnh, cạnh
    for (double px = box.xmin; px <= box.xmax; px += 0.5)
      for (double py = box.ymin; py <= box.ymax; py += 0.5) {
        ASSERT_EQ(set.contains({px, py}), pip::point_in_polygon_exact(poly, {px, py}))
            << "it=" << it << " p=(" << px << "," << py << ") box=[" << box.xmin << "," << box.ymin << "," << box.xmax
            << "," << box.ymax << "]";
        ++checked;
      }
  }
  EXPECT_GT(checked, 100000);
}

TEST(BBoxEdgeSet, StarPolygonNearBoundary) {
  const Polygon poly = pip::gen::make_star_polygon(2000, 7, 0, 0, 1.0, 0.4, 3);
  const auto hard = pip::gen::make_boundary_points(poly, 3000, 99);
  std::mt19937_64 rng(5);
  std::uniform_real_distribution<double> w(1e-6, 0.05);
  long long list_total = 0, bp_total = 0;
  int boxes = 0;
  for (const Point& c : hard) {
    const double hw = w(rng), hh = w(rng);
    const BBox box{c.x - hw, c.y - hh, c.x + hw, c.y + hh};
    const BBoxEdgeSet set = BBoxEdgeSet::build(poly, box);
    EXPECT_LE(set.breakpoints.size(), 2 * set.edges.size());
    list_total += static_cast<long long>(set.edges.size());
    bp_total += static_cast<long long>(set.breakpoints.size());
    ++boxes;
    // chính điểm khó + các điểm khó khác rơi trong box + lưới nhỏ
    ASSERT_EQ(set.contains(c), pip::point_in_polygon_exact(poly, c));
    for (int i = 0; i <= 8; ++i)
      for (int j = 0; j <= 8; ++j) {
        const Point p{box.xmin + (box.xmax - box.xmin) * i / 8.0, box.ymin + (box.ymax - box.ymin) * j / 8.0};
        ASSERT_EQ(set.contains(p), pip::point_in_polygon_exact(poly, p));
      }
  }
  // Thống kê (để theo dõi rủi ro bộ nhớ của breakpoints, spec §2.4)
  std::printf("[stat] mean list edges=%.1f, mean breakpoints=%.1f over %d boxes\n",
              static_cast<double>(list_total) / boxes, static_cast<double>(bp_total) / boxes, boxes);
}

// Đa giác được thiết kế để làm phình mảng breakpoints: răng lược đan xen nằm phía trên một ô nhỏ,
// mọi đỉnh nằm trong dải x của ô. Trước triệt tiêu: hàng nghìn breakpoint; sau triệt tiêu: B ≤ 2K.
TEST(BBoxEdgeSet, AdversarialCombStaysBounded) {
  const int teeth = 3000;
  std::vector<Point> ring;
  // Răng nghiêng lệch, hai cạnh mỗi răng có x đầu mút khác nhau và cùng nằm trong dải x của ô [0.4, 0.6].
  for (int i = 0; i < teeth; ++i) {
    const double y = 10.0 + i * 0.01;
    const double a = 0.40 + 0.0001 * (i % 1000) + 1e-7 * i;
    const double b = 0.41 + 0.0001 * ((i * 7) % 1000) + 3e-7 * i;
    ring.push_back({0.0, y});
    ring.push_back({a, y + 0.002});
    ring.push_back({b, y + 0.004});
    ring.push_back({0.0, y + 0.006});
  }
  ring.push_back({0.0, 10.0 + teeth * 0.01 + 1.0});
  ring.push_back({-1.0, 10.0 + teeth * 0.01 + 1.0});
  ring.push_back({-1.0, 10.0});
  const Polygon poly{{ring}};
  const BBox box{0.4, 0.0, 0.6, 1.0};  // ô nằm hẳn dưới toàn bộ răng lược
  const BBoxEdgeSet set = BBoxEdgeSet::build(poly, box);
  std::printf("[adversarial comb] list K=%zu, raw breakpoints=%zu, after cancellation=%zu\n", set.edges.size(),
              set.raw_breakpoints, set.breakpoints.size());
  EXPECT_GT(set.raw_breakpoints, 5000u);
  EXPECT_LE(set.breakpoints.size(), 2 * std::max<std::size_t>(set.edges.size(), 1));
  for (double px : {0.41, 0.45, 0.5, 0.55, 0.59})
    for (double py : {0.1, 0.5, 0.9}) EXPECT_EQ(set.contains({px, py}), pip::point_in_polygon_exact(poly, {px, py}));
}

// restrict (lưới con, docs/spec.md §12.2): tập của hộp con suy ra CHỈ từ tập của hộp cha phải chính xác với mọi p trong hộp con —
// đa giác lưới nguyên (mọi ca hòa: điểm trên biên hộp con, trên cạnh, trùng đỉnh) và hộp con có cạnh nằm đúng trên đỉnh/cạnh đa giác.
TEST(BBoxEdgeSet, RestrictToSubBoxesMatchesGroundTruth) {
  std::mt19937_64 rng(2025);
  std::uniform_int_distribution<int> coord(0, 12);
  long long checked = 0, with_bp = 0, moved = 0;
  for (int it = 0; it < 1500; ++it) {
    Polygon poly;
    for (int r = 0, nr = 1 + static_cast<int>(rng() % 3); r < nr; ++r) {
      std::vector<Point> ring;
      for (int k = 0, n = 3 + static_cast<int>(rng() % 8); k < n; ++k)
        ring.push_back({static_cast<double>(coord(rng)), static_cast<double>(coord(rng))});
      poly.rings.push_back(std::move(ring));
    }
    int x0 = coord(rng), x1 = coord(rng), y0 = coord(rng), y1 = coord(rng);
    if (x0 > x1) std::swap(x0, x1);
    if (y0 > y1) std::swap(y0, y1);
    const BBox box{static_cast<double>(x0), static_cast<double>(y0), static_cast<double>(x1), static_cast<double>(y1)};
    const BBoxEdgeSet parent = BBoxEdgeSet::build(poly, box);
    for (int sb = 0; sb < 4; ++sb) {
      // hộp con với góc trên lưới 0.5 bên trong hộp cha (có thể suy biến thành đoạn hoặc điểm)
      auto pick = [&](double lo, double hi) { return lo + 0.5 * static_cast<double>(rng() % (static_cast<unsigned>(2 * (hi - lo)) + 1)); };
      double a = pick(box.xmin, box.xmax), b = pick(box.xmin, box.xmax), c = pick(box.ymin, box.ymax), d = pick(box.ymin, box.ymax);
      if (a > b) std::swap(a, b);
      if (c > d) std::swap(c, d);
      const BBox sub{a, c, b, d};
      const BBoxEdgeSet child = parent.restrict(sub);
      ASSERT_LE(child.edges.size(), parent.edges.size());
      with_bp += !child.breakpoints.empty();
      moved += child.edges.size() < parent.edges.size();
      for (double px = sub.xmin; px <= sub.xmax; px += 0.25)
        for (double py = sub.ymin; py <= sub.ymax; py += 0.25) {
          const bool want = pip::point_in_polygon_exact(poly, {px, py});
          ASSERT_EQ(child.contains({px, py}), want) << "it=" << it << " p=(" << px << "," << py << ") sub=[" << sub.xmin << ","
                                                    << sub.ymin << "," << sub.xmax << "," << sub.ymax << "]";
          ++checked;
        }
    }
  }
  EXPECT_GT(checked, 100000);
  EXPECT_GT(with_bp, 100);  // hộp con thực sự nhận breakpoint mới (cạnh cha nằm trên hộp con)
  EXPECT_GT(moved, 1000);   // và thực sự bỏ bớt cạnh
  std::printf("[restrict] %lld phép so khớp; %lld hộp con có breakpoint, %lld hộp con bớt cạnh\n", checked, with_bp, moved);
}

TEST(BBoxEdgeSet, RestrictOnFractalCoastAndRejectsOutsideBox) {
  const Polygon poly = pip::gen::make_fractal_polygon(20000, 3, 105.85, 21.03, 0.05, 0.12, 2, 200);
  const pip::AcceleratedPip truth(poly);  // ground truth nhanh (cùng orient2d) cho 20 000 đỉnh
  const auto hard = pip::gen::make_boundary_points(poly, 200, 17);
  std::mt19937_64 rng(6);
  std::uniform_real_distribution<double> w(2e-5, 2e-3), t01(0.0, 1.0);
  for (const Point& c : hard) {
    const double hw = w(rng), hh = w(rng);
    const BBox box{c.x - hw, c.y - hh, c.x + hw, c.y + hh};
    const BBoxEdgeSet parent = BBoxEdgeSet::build(poly, box);
    for (int g : {2, 4, 8})  // lưới con đều g×g như FastBoundaryStore
      for (int v = 0; v < g; ++v)
        for (int u = 0; u < g; ++u) {
          const double bw = (box.xmax - box.xmin) / g, bh = (box.ymax - box.ymin) / g;
          const BBox sub{box.xmin + u * bw, box.ymin + v * bh, u == g - 1 ? box.xmax : box.xmin + (u + 1) * bw,
                         v == g - 1 ? box.ymax : box.ymin + (v + 1) * bh};
          const BBoxEdgeSet child = parent.restrict(sub);
          const Point probes[] = {{sub.xmin, sub.ymin}, {sub.xmax, sub.ymax}, {sub.xmin + t01(rng) * (sub.xmax - sub.xmin), sub.ymin},
                                  {sub.xmin + t01(rng) * (sub.xmax - sub.xmin), sub.ymin + t01(rng) * (sub.ymax - sub.ymin)}};
          for (const Point& p : probes) ASSERT_EQ(child.contains(p), truth.contains(p));
          if (sub.contains(c)) {
            ASSERT_EQ(child.contains(c), truth.contains(c));
          }
        }
  }
  const BBoxEdgeSet set = BBoxEdgeSet::build(poly, {105.8, 21.0, 105.9, 21.1});
  EXPECT_THROW(set.restrict({105.7, 21.0, 105.85, 21.05}), std::invalid_argument);
  EXPECT_THROW(set.restrict({105.85, 21.05, 105.84, 21.06}), std::invalid_argument);  // xmin > xmax
}
