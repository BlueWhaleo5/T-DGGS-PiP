// Test Pha 5: bộ sinh đa giác fractal/điểm cụm và ba baseline (R-tree cạnh, slab, GEOS). Mọi baseline phải trả KẾT QUẢ GIỐNG HỆT
// ground truth chính xác (biên là inside) trên điểm đều, điểm bám biên, đỉnh, đa giác có lỗ và multipolygon.
#include <gtest/gtest.h>

#include <random>

#include "data_generator.hpp"
#include "pip/core/accelerated_pip.hpp"
#include "pip/engine/rtree_baseline.hpp"
#include "pip/engine/slab_baseline.hpp"
#include "test_util.hpp"
#ifdef PIP_HAVE_GEOS
#include "pip/engine/geos_baseline.hpp"
#endif

using namespace pip;

namespace {

// Hai đoạn (a,b), (c,d) có điểm chung (kể cả chạm đầu mút / chồng lên nhau), chính xác bằng orient2d.
bool segments_touch(Point a, Point b, Point c, Point d) {
  const int o1 = orient2d(a, b, c), o2 = orient2d(a, b, d), o3 = orient2d(c, d, a), o4 = orient2d(c, d, b);
  if (o1 * o2 < 0 && o3 * o4 < 0) return true;  // cắt thật sự
  return (o1 == 0 && point_on_segment(a, b, c)) || (o2 == 0 && point_on_segment(a, b, d)) ||
         (o3 == 0 && point_on_segment(c, d, a)) || (o4 == 0 && point_on_segment(c, d, b));
}

// Mọi vòng là đa giác đơn (không cạnh nào chạm cạnh không kề) và các vòng không chạm nhau.
bool is_simple_system(const Polygon& poly) {
  struct Seg {
    Point a, b;
    std::size_t ring, idx, n;
  };
  std::vector<Seg> segs;
  for (std::size_t r = 0; r < poly.rings.size(); ++r) {
    const auto& ring = poly.rings[r];
    for (std::size_t i = 0; i < ring.size(); ++i) segs.push_back({ring[i], ring[(i + 1) % ring.size()], r, i, ring.size()});
  }
  for (std::size_t i = 0; i < segs.size(); ++i)
    for (std::size_t j = i + 1; j < segs.size(); ++j) {
      const Seg &s = segs[i], &t = segs[j];
      if (s.ring == t.ring) {
        const std::size_t d = t.idx - s.idx;
        if (d == 1 || d == s.n - 1) continue;  // cạnh kề chỉ chung đúng một đỉnh
      }
      // hộp bao rời nhau => bỏ qua nhanh
      if (std::max(s.a.x, s.b.x) < std::min(t.a.x, t.b.x) || std::max(t.a.x, t.b.x) < std::min(s.a.x, s.b.x) ||
          std::max(s.a.y, s.b.y) < std::min(t.a.y, t.b.y) || std::max(t.a.y, t.b.y) < std::min(s.a.y, s.b.y))
        continue;
      if (segments_touch(s.a, s.b, t.a, t.b)) return false;
    }
  return true;
}

std::vector<Point> test_points(const Polygon& poly, std::size_t n, std::uint64_t seed) {
  std::vector<Point> pts = gen::make_uniform_points(poly.bbox(), n, seed);
  const auto hard = gen::make_boundary_points(poly, n, seed + 1);
  const auto clustered = gen::make_cluster_points(poly, n / 2, seed + 2);
  pts.insert(pts.end(), hard.begin(), hard.end());
  pts.insert(pts.end(), clustered.begin(), clustered.end());
  for (const auto& ring : poly.rings)  // đúng các đỉnh
    for (std::size_t i = 0; i < ring.size(); i += std::max<std::size_t>(1, ring.size() / 200)) pts.push_back(ring[i]);
  return pts;
}

}  // namespace

TEST(FractalPolygon, ExactVertexCountAndSimple) {
  for (std::size_t v : {3U, 16U, 17U, 25U, 100U, 333U, 1000U}) {
    for (std::uint64_t seed : {1ULL, 2ULL, 3ULL}) {
      const Polygon poly = gen::make_fractal_polygon(v, seed, 105.85, 21.03, 0.05, 0.12, 0);
      ASSERT_EQ(poly.rings.size(), 1U);
      ASSERT_EQ(poly.rings[0].size(), v) << "v=" << v;
      if (v >= 16) {
        EXPECT_TRUE(is_simple_system(poly)) << "v=" << v << " seed=" << seed;
      }
    }
  }
  // có lỗ: vòng ngoài và các lỗ đều đơn, không chạm nhau; lỗ nằm trong vòng ngoài
  for (std::uint64_t seed : {1ULL, 2ULL}) {
    const Polygon poly = gen::make_fractal_polygon(1500, seed, 105.85, 21.03, 0.05, 0.12, 3, 120);
    ASSERT_EQ(poly.rings.size(), 4U);
    EXPECT_TRUE(is_simple_system(poly)) << "seed=" << seed;
    Polygon outer;
    outer.rings.push_back(poly.rings[0]);
    for (std::size_t h = 1; h < poly.rings.size(); ++h) EXPECT_TRUE(point_in_polygon_exact(outer, poly.rings[h][0]));
  }
}

TEST(FractalPolygon, LargeSizesAreSimpleOnSampledWindow) {
  // 100K đỉnh: kiểm O(n²) quá đắt; kiểm 20K đỉnh đủ (cùng thuật toán, chỉ thêm cấp chia).
  const Polygon poly = gen::make_fractal_polygon(pip_test::quick_mode() ? 2000 : 20000, 7, 105.85, 21.03, 0.05, 0.12, 2, 400);
  EXPECT_TRUE(is_simple_system(poly));
}

TEST(PointGenerators, BoundaryKRangeAndClusters) {
  const Polygon poly = gen::make_fractal_polygon(500, 3, 0.0, 0.0, 1.0, 0.12, 0);
  const auto a = gen::make_boundary_points(poly, 2000, 5);
  const auto b = gen::make_boundary_points_k(poly, 2000, 5, 1, 14);
  ASSERT_EQ(a.size(), b.size());
  for (std::size_t i = 0; i < a.size(); ++i) {  // make_boundary_points == make_boundary_points_k(1, 14) từng bit
    EXPECT_EQ(a[i].x, b[i].x);
    EXPECT_EQ(a[i].y, b[i].y);
  }
  EXPECT_EQ(gen::make_cluster_points(poly, 1000, 9).size(), 1000U);
}

TEST(PointGenerators, PointsStayInsideLonLatDomain) {
  // Hồi quy từ lần chạy Pha 5 đầu tiên: đa giác có hộp bao rộng ~360° (USA/RUS/Fiji, bị cắt ở ±180°) làm cụm Gaussian và điểm bám biên tràn ra
  // ngoài [-180,180]×[-90,90]. H3 gập kinh độ theo chu kỳ nên điểm như (-180.37, 51.95) bị coi là «trong» (≡ 179.63) trong khi đa giác phẳng
  // nói «ngoài» ⇒ 1 FP giả trong 2M điểm. Bộ sinh phải KHÔNG BAO GIỜ trả về điểm ngoài miền.
  Polygon poly;
  poly.rings.push_back({{170.0, 60.0}, {180.0, 60.0}, {180.0, 89.95}, {170.0, 89.95}});      // dải áp sát +180° và cực Bắc
  poly.rings.push_back({{-180.0, 60.0}, {-170.0, 60.0}, {-170.0, 89.95}, {-180.0, 89.95}});  // dải áp sát -180° (cạnh nằm ĐÚNG trên kinh tuyến -180)
  poly.rings.push_back({{-10.0, -89.95}, {10.0, -89.95}, {0.0, -80.0}});                       // sát cực Nam
  const auto in_domain = [](const Point& p) { return p.x >= -180.0 && p.x <= 180.0 && p.y >= -90.0 && p.y <= 90.0; };
  std::size_t bad = 0;
  for (std::uint64_t seed : {1ULL, 2ULL, 3ULL}) {
    for (const Point& p : gen::make_cluster_points(poly, 20000, seed, 16, 0.2)) bad += !in_domain(p);   // σ = 20% hộp bao: tràn miền rất nhiều
    for (const Point& p : gen::make_boundary_points_k(poly, 20000, seed, 1, 14)) bad += !in_domain(p);  // nhiều cạnh nằm đúng trên ±180°
    for (const Point& p : gen::make_boundary_points_k(poly, 20000, seed, 3, 9)) bad += !in_domain(p);
  }
  EXPECT_EQ(bad, 0U);
}

TEST(RTreeBaseline, MatchesExactEverywhere) {
  const std::vector<Polygon> polys = {
      gen::make_star_polygon(2000, 11, 0.0, 0.0, 1.0, 0.4, 4),
      gen::make_fractal_polygon(3000, 12, 105.85, 21.03, 0.05, 0.12, 2, 150),
  };
  for (const Polygon& poly : polys) {
    for (unsigned fanout : {4U, 16U, 64U}) {
      EdgeRTree rt(poly, fanout);
      EXPECT_EQ(rt.num_edges(), poly.num_vertices());
      for (const Point& p : test_points(poly, static_cast<std::size_t>(pip_test::scaled(8000)), 21))
        ASSERT_EQ(rt.contains(p), point_in_polygon_exact(poly, p)) << p.x << "," << p.y << " fanout=" << fanout;
    }
  }
}

TEST(RTreeBaseline, IntegerLatticeTies) {
  std::mt19937_64 rng(77);
  std::uniform_int_distribution<int> c(0, 10);
  for (int it = 0; it < pip_test::scaled(1500); ++it) {
    Polygon poly;
    for (int r = 0, nr = 1 + static_cast<int>(rng() % 3); r < nr; ++r) {
      std::vector<Point> ring;
      for (int k = 0, n = 3 + static_cast<int>(rng() % 8); k < n; ++k) ring.push_back({double(c(rng)), double(c(rng))});
      poly.rings.push_back(ring);
    }
    EdgeRTree rt(poly, 4);
    SlabBaseline slab(poly, s2::SimdLevel::Scalar, 3);
    for (int x = -1; x <= 11; ++x)
      for (int y = -1; y <= 11; ++y) {
        const Point p{double(x), double(y)}, h{x + 0.5, y + 0.5};
        ASSERT_EQ(rt.contains(p), point_in_polygon_exact(poly, p));
        ASSERT_EQ(rt.contains(h), point_in_polygon_exact(poly, h));
        ASSERT_EQ(slab.contains(p), point_in_polygon_exact(poly, p));
        ASSERT_EQ(slab.contains(h), point_in_polygon_exact(poly, h));
      }
  }
}

TEST(SlabBaseline, MatchesExactAtEverySimdLevelAndSlabCount) {
  const std::vector<Polygon> polys = {
      gen::make_star_polygon(1500, 31, 0.0, 0.0, 1.0, 0.4, 3),
      gen::make_fractal_polygon(4000, 32, 105.85, 21.03, 0.05, 0.12, 2, 100),
  };
  std::vector<s2::SimdLevel> levels{s2::SimdLevel::Scalar};
  if (s2::avx2_supported()) levels.push_back(s2::SimdLevel::Avx2);
  if (s2::avx512_supported()) levels.push_back(s2::SimdLevel::Avx512);
  for (const Polygon& poly : polys)
    for (s2::SimdLevel lvl : levels)
      for (std::size_t slabs : {0U, 1U, 7U, 64U, 4096U}) {
        SlabBaseline slab(poly, lvl, slabs);
        for (const Point& p : test_points(poly, static_cast<std::size_t>(pip_test::scaled(5000)), 41))
          ASSERT_EQ(slab.contains(p), point_in_polygon_exact(poly, p)) << p.x << "," << p.y << " slabs=" << slabs << " " << s2::name(lvl);
      }
}

// Chế độ đường chính xác (s2::ExactFallback) chỉ đổi tốc độ: R-tree và slab (mọi mức SIMD) bằng ground truth ở cả hai chế độ trên điểm
// bám biên có 10% điểm trùng đỉnh (nơi lane «không chắc» thực sự xảy ra).
TEST(RTreeAndSlab, ExactFallbackModesMatchGroundTruth) {
  struct Restore {
    ~Restore() { s2::set_exact_fallback(s2::ExactFallback::Adaptive); }
  } restore;
  const Polygon poly = gen::make_fractal_polygon(3000, 81, 105.85, 21.03, 0.05, 0.12, 2, 120);
  const auto pts = test_points(poly, static_cast<std::size_t>(pip_test::scaled(6000)), 82);
  std::vector<std::uint8_t> truth(pts.size());
  for (std::size_t i = 0; i < pts.size(); ++i) truth[i] = point_in_polygon_exact(poly, pts[i]) ? 1 : 0;
  std::vector<s2::SimdLevel> levels{s2::SimdLevel::Scalar};
  if (s2::avx2_supported()) levels.push_back(s2::SimdLevel::Avx2);
  if (s2::avx512_supported()) levels.push_back(s2::SimdLevel::Avx512);
  const EdgeRTree rt(poly);
  for (s2::ExactFallback mode : {s2::ExactFallback::Expansion, s2::ExactFallback::Adaptive}) {
    s2::set_exact_fallback(mode);
    for (std::size_t i = 0; i < pts.size(); ++i) ASSERT_EQ(rt.contains(pts[i]) ? 1 : 0, truth[i]) << s2::name(mode) << " rtree i=" << i;
    for (s2::SimdLevel lvl : levels) {
      const SlabBaseline slab(poly, lvl);
      for (std::size_t i = 0; i < pts.size(); ++i)
        ASSERT_EQ(slab.contains(pts[i]) ? 1 : 0, truth[i]) << s2::name(mode) << " slab " << s2::name(lvl) << " i=" << i;
    }
  }
}

TEST(SlabBaseline, BatchEqualsSingle) {
  const Polygon poly = gen::make_fractal_polygon(2000, 51, 105.85, 21.03, 0.05, 0.12, 1, 60);
  SlabBaseline slab(poly, s2::SimdLevel::Auto);
  EdgeRTree rt(poly);
  const auto pts = test_points(poly, 3000, 61);
  std::vector<double> lon(pts.size()), lat(pts.size());
  gen::fill_soa_from_points(pts, lon.data(), lat.data());
  std::vector<std::uint8_t> a(pts.size()), b(pts.size());
  slab.contains_batch(lon.data(), lat.data(), pts.size(), a.data());
  rt.contains_batch(lon.data(), lat.data(), pts.size(), b.data());
  for (std::size_t i = 0; i < pts.size(); ++i) {
    ASSERT_EQ(a[i] != 0, slab.contains(pts[i]));
    ASSERT_EQ(b[i] != 0, rt.contains(pts[i]));
  }
}

#ifdef PIP_HAVE_GEOS
TEST(GeosBaseline, MatchesExactOnPolygonsWithHolesAndMultiPolygons) {
  std::vector<Polygon> polys = {
      gen::make_star_polygon(1500, 71, 0.0, 0.0, 1.0, 0.4, 3),
      gen::make_fractal_polygon(3000, 72, 105.85, 21.03, 0.05, 0.12, 2, 100),
  };
  {  // multipolygon: hai phần rời nhau, phần thứ nhất có một lỗ
    Polygon mp;
    mp.rings = {{{0, 0}, {10, 0}, {10, 10}, {0, 10}}, {{3, 3}, {7, 3}, {7, 7}, {3, 7}}, {{20, 0}, {30, 0}, {25, 8}}};
    polys.push_back(mp);
  }
  for (const Polygon& poly : polys) {
    GeosBaseline g(poly);
    EXPECT_TRUE(g.valid());
    for (const Point& p : test_points(poly, static_cast<std::size_t>(pip_test::scaled(8000)), 81))
      ASSERT_EQ(g.contains(p), point_in_polygon_exact(poly, p)) << p.x << "," << p.y;
  }
}
#endif
