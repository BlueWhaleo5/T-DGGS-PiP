#include <gtest/gtest.h>

#include <random>

#include "data_generator.hpp"
#include "pip/core/exact_predicates.hpp"

using pip::Point;
using pip::Polygon;

namespace {
__extension__ typedef __int128 i128;
Polygon square(double x0, double y0, double x1, double y1) {
  return Polygon{{{{x0, y0}, {x1, y0}, {x1, y1}, {x0, y1}}}};
}

// Tham chiếu độc lập (số nguyên): crossing-number kiểu PNPOLY + kiểm tra biên riêng.
struct IPt {
  long long x, y;
};
bool on_seg_int(IPt a, IPt b, IPt p) {
  const i128 cr = static_cast<i128>(b.x - a.x) * (p.y - a.y) - static_cast<i128>(b.y - a.y) * (p.x - a.x);
  return cr == 0 && p.x >= std::min(a.x, b.x) && p.x <= std::max(a.x, b.x) && p.y >= std::min(a.y, b.y) &&
         p.y <= std::max(a.y, b.y);
}
bool pip_int(const std::vector<std::vector<IPt>>& rings, IPt p) {
  bool in = false;
  for (const auto& r : rings) {
    const std::size_t n = r.size();
    for (std::size_t i = 0, j = n - 1; i < n; j = i++) {
      if (on_seg_int(r[j], r[i], p)) return true;
      if ((r[i].y > p.y) != (r[j].y > p.y)) {
        // p.x < giao điểm x  <=>  dấu của (p.x - xi)*(yj-yi) - (xj-xi)*(p.y-yi) so với chiều
        const i128 lhs = static_cast<i128>(p.x - r[i].x) * (r[j].y - r[i].y);
        const i128 rhs = static_cast<i128>(r[j].x - r[i].x) * (p.y - r[i].y);
        const bool up = r[j].y > r[i].y;
        if (up ? lhs < rhs : lhs > rhs) in = !in;
      }
    }
  }
  return in;
}
}  // namespace

TEST(GroundTruth, Square) {
  const Polygon sq = square(0, 0, 10, 10);
  EXPECT_TRUE(pip::point_in_polygon_exact(sq, {5, 5}));
  EXPECT_FALSE(pip::point_in_polygon_exact(sq, {-1, 5}));
  EXPECT_FALSE(pip::point_in_polygon_exact(sq, {11, 5}));
  EXPECT_FALSE(pip::point_in_polygon_exact(sq, {5, 11}));
  EXPECT_FALSE(pip::point_in_polygon_exact(sq, {5, -1}));
  // biên: cạnh, đỉnh (boundary-inclusive)
  EXPECT_TRUE(pip::point_in_polygon_exact(sq, {0, 5}));
  EXPECT_TRUE(pip::point_in_polygon_exact(sq, {10, 5}));
  EXPECT_TRUE(pip::point_in_polygon_exact(sq, {5, 0}));
  EXPECT_TRUE(pip::point_in_polygon_exact(sq, {5, 10}));
  EXPECT_TRUE(pip::point_in_polygon_exact(sq, {0, 0}));
  EXPECT_TRUE(pip::point_in_polygon_exact(sq, {10, 10}));
  // lệch 1 ulp ra ngoài
  EXPECT_FALSE(pip::point_in_polygon_exact(sq, {std::nextafter(10.0, 11.0), 5}));
}

TEST(GroundTruth, HoleAndMultipolygon) {
  Polygon p = square(0, 0, 10, 10);
  p.rings.push_back(square(4, 4, 6, 6).rings[0]);  // lỗ
  EXPECT_TRUE(pip::point_in_polygon_exact(p, {2, 2}));
  EXPECT_FALSE(pip::point_in_polygon_exact(p, {5, 5}));  // trong lỗ
  EXPECT_TRUE(pip::point_in_polygon_exact(p, {4, 5}));   // trên biên lỗ
  p.rings.push_back(square(20, 0, 30, 10).rings[0]);     // thành phần thứ hai
  EXPECT_TRUE(pip::point_in_polygon_exact(p, {25, 5}));
  EXPECT_FALSE(pip::point_in_polygon_exact(p, {15, 5}));
}

TEST(GroundTruth, VertexAndHorizontalEdgeTies) {
  // Hình chữ V: đỉnh dưới (5,0); tia đi qua đúng đỉnh/cạnh ngang không được đếm hai lần.
  Polygon v{{{{0, 10}, {5, 0}, {10, 10}, {7, 10}, {5, 4}, {3, 10}}}};
  EXPECT_TRUE(pip::point_in_polygon_exact(v, {5, 2}));   // trong mũi nhọn
  EXPECT_FALSE(pip::point_in_polygon_exact(v, {5, 6}));  // trong khe chữ V
  EXPECT_FALSE(pip::point_in_polygon_exact(v, {5, 12}));
  EXPECT_TRUE(pip::point_in_polygon_exact(v, {1, 10}));  // trên cạnh ngang
  EXPECT_TRUE(pip::point_in_polygon_exact(v, {5, 0}));   // đỉnh dưới
}

TEST(GroundTruth, MatchesIntegerReferenceOnRandomPolygons) {
  std::mt19937_64 rng(777);
  std::uniform_int_distribution<int> coord(0, 14);
  for (int it = 0; it < 4000; ++it) {
    // vòng tự do (có thể tự cắt) — quy tắc chẵn-lẻ vẫn xác định rõ
    const int nrings = 1 + static_cast<int>(rng() % 3);
    Polygon poly;
    std::vector<std::vector<IPt>> irings;
    for (int r = 0; r < nrings; ++r) {
      const int n = 3 + static_cast<int>(rng() % 9);
      std::vector<Point> ring;
      std::vector<IPt> iring;
      for (int k = 0; k < n; ++k) {
        const int x = coord(rng), y = coord(rng);
        ring.push_back({static_cast<double>(x), static_cast<double>(y)});
        iring.push_back({x, y});
      }
      poly.rings.push_back(std::move(ring));
      irings.push_back(std::move(iring));
    }
    for (int px = -1; px <= 15; ++px)
      for (int py = -1; py <= 15; ++py) {
        const bool a = pip::point_in_polygon_exact(poly, {static_cast<double>(px), static_cast<double>(py)});
        const bool b = pip_int(irings, {px, py});
        ASSERT_EQ(a, b) << "it=" << it << " p=(" << px << "," << py << ")";
      }
  }
}

TEST(GroundTruth, StarPolygonSanity) {
  // jitter 0.3: bán kính đỉnh ∈ [0.7, 1.3]; lỗ nằm quanh bán kính 0.35, kích thước < 0.07.
  const Polygon star = pip::gen::make_star_polygon(1000, 42, 0, 0, 1.0, 0.3, 4);
  EXPECT_FALSE(pip::point_in_polygon_exact(star, {2.0, 0.0}));
  EXPECT_TRUE(pip::point_in_polygon_exact(star, {0.0, -0.69}));
  EXPECT_TRUE(pip::point_in_polygon_exact(star, {-0.69, 0.0}));
}
