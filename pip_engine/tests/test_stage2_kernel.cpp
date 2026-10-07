// Kiểm thử kernel Stage 2 SIMD (stage2_kernel.hpp): mọi ISA khả dụng (cả hai kernel Skip / Hybrid) phải cho kết quả GIỐNG HỆT vòng lặp vô hướng
// chính xác trên danh sách cạnh bất kỳ, kể cả cạnh đứng/ngang, điểm trên cạnh/đỉnh, điểm gần như nằm trên đường
// thẳng cạnh (ép đường rơi về orient2d chính xác), và độ dài K không chia hết số lane (đọc quá cuối được che mặt nạ).
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <cstdio>
#include <random>
#include <vector>

#include "pip/core/exact_predicates.hpp"
#include "pip/index/stage2_kernel.hpp"
#include "test_util.hpp"

using namespace pip;
using pip_test::scaled;

namespace {

const char* lvl_name(s2::SimdLevel l) { return s2::name(l); }

std::vector<s2::SimdLevel> available_levels() {
  std::vector<s2::SimdLevel> v{s2::SimdLevel::Scalar};  // Scalar = scan_filtered (bộ lọc nội tuyến), chuẩn = scan_scalar (exact)
  if (s2::avx2_supported()) v.push_back(s2::SimdLevel::Avx2);
  if (s2::avx512_supported()) v.push_back(s2::SimdLevel::Avx512);
  return v;
}

// Bốn mảng SoA nằm GIỮA một vùng đệm có dữ liệu "rác" hai bên: kernel không được để cạnh rác ảnh hưởng kết quả.
struct Soa {
  static constexpr std::size_t kPad = 16;
  std::vector<double> x0, y0, x1, y1;
  std::size_t n = 0;
  void build(const std::vector<Edge>& edges, std::mt19937_64& rng) {
    n = edges.size();
    std::uniform_real_distribution<double> junk(-50, 50);
    auto fill = [&](std::vector<double>& v, auto get) {
      v.assign(kPad + n + s2::kSimdSlack + kPad, 0.0);
      for (auto& d : v) d = junk(rng);
      for (std::size_t i = 0; i < n; ++i) v[kPad + i] = get(edges[i]);
    };
    fill(x0, [](const Edge& e) { return e.x0; });
    fill(y0, [](const Edge& e) { return e.y0; });
    fill(x1, [](const Edge& e) { return e.x1; });
    fill(y1, [](const Edge& e) { return e.y1; });
  }
  const double* X0() const { return x0.data() + kPad; }
  const double* Y0() const { return y0.data() + kPad; }
  const double* X1() const { return x1.data() + kPad; }
  const double* Y1() const { return y1.data() + kPad; }
};

Edge make(double ax, double ay, double bx, double by) {
  Edge e;
  if (!make_edge({ax, ay}, {bx, by}, e)) e = {ax, ay, ax + 1, ay};  // cạnh suy biến: thay bằng cạnh ngang
  return e;
}

// Số cặp (cạnh, điểm) mà kernel phải rơi về orient2d chính xác (lane x-active nhưng |det| ≤ cận lọc).
std::size_t count_unsure(const std::vector<Edge>& edges, const std::vector<Point>& pts) {
  std::size_t c = 0;
  for (const Edge& e : edges)
    for (const Point& p : pts) {
      if (p.x < e.x0 || p.x > e.x1) continue;
      const double dl = (e.x0 - p.x) * (e.y1 - p.y), dr = (e.y0 - p.y) * (e.x1 - p.x);
      const double det = dl - dr;
      if (!(std::fabs(det) > s2::kCcwErrBoundA * (std::fabs(dl) + std::fabs(dr)))) ++c;
    }
  return c;
}

// So mọi ISA với tham chiếu vô hướng trên một danh sách cạnh và một tập điểm; trả số ca lệch.
std::size_t compare_all(const std::vector<Edge>& edges, const std::vector<Point>& pts, std::mt19937_64& rng, const char* tag) {
  Soa s;
  s.build(edges, rng);
  std::size_t bad = 0;
  for (s2::SimdLevel lvl : available_levels())
    for (s2::ScanKernel kern : {s2::ScanKernel::Skip, s2::ScanKernel::Hybrid}) {  // Hybrid: 16 khe đầu không rẽ nhánh (§12.4)
      const s2::ScanFn fn = s2::scan_fn(lvl, kern);
      for (const Point& p : pts)
        for (bool parity0 : {false, true}) {
          const bool want = s2::scan_scalar(s.X0(), s.Y0(), s.X1(), s.Y1(), s.n, p.x, p.y, parity0);
          const bool got = fn(s.X0(), s.Y0(), s.X1(), s.Y1(), s.n, p.x, p.y, parity0);
          if (want != got && bad++ < 5)
            ADD_FAILURE() << tag << " " << lvl_name(lvl) << "/" << s2::name(kern) << " K=" << s.n << " p=(" << p.x << "," << p.y
                          << ") parity0=" << parity0 << " want=" << want << " got=" << got;
        }
    }
  return bad;
}

}  // namespace

TEST(Stage2Kernel, ScalarReferenceMatchesPolygonGroundTruthOnSquare) {
  // Sanity cho chính vòng lặp tham chiếu: hình vuông [0,4]², tia hướng lên; 4 cạnh.
  std::vector<Edge> e = {make(0, 0, 4, 0), make(4, 0, 4, 4), make(0, 4, 4, 4), make(0, 0, 0, 4)};
  std::mt19937_64 rng(1);
  Soa s;
  s.build(e, rng);
  struct Case { double x, y; bool want; } cases[] = {{2, 2, true}, {2, 0, true}, {0, 0, true}, {4, 4, true}, {4, 2, true},
                                                      {5, 2, false}, {-1, 2, false}, {2, 5, false}, {2, -1, false}};
  for (const Case& c : cases)
    EXPECT_EQ(s2::scan_scalar(s.X0(), s.Y0(), s.X1(), s.Y1(), s.n, c.x, c.y, false), c.want) << c.x << "," << c.y;
}

TEST(Stage2Kernel, RandomEdgeListsAllLengths) {
  std::mt19937_64 rng(11);
  std::uniform_real_distribution<double> u(-10, 10);
  std::size_t checked = 0, bad = 0;
  for (std::size_t k : {0u, 1u, 2u, 3u, 4u, 5u, 7u, 8u, 9u, 15u, 16u, 17u, 31u, 33u, 63u, 64u, 65u, 100u, 257u}) {
    for (int rep = 0; rep < scaled(60); ++rep) {
      std::vector<Edge> edges;
      for (std::size_t i = 0; i < k; ++i) edges.push_back(make(u(rng), u(rng), u(rng), u(rng)));
      std::vector<Point> pts;
      for (int i = 0; i < 40; ++i) pts.push_back({u(rng), u(rng)});
      // điểm đúng bằng một đầu mút (đỉnh), và điểm cùng hoành độ với một đầu mút
      for (std::size_t i = 0; i < std::min<std::size_t>(k, 6); ++i) {
        pts.push_back({edges[i].x0, edges[i].y0});
        pts.push_back({edges[i].x1, edges[i].y1});
        pts.push_back({edges[i].x0, u(rng)});
        pts.push_back({edges[i].x1, u(rng)});
      }
      bad += compare_all(edges, pts, rng, "random");
      checked += pts.size() * 2 * available_levels().size();
    }
  }
  EXPECT_EQ(bad, 0u);
  std::printf("[stage2] ngẫu nhiên: %zu phép so khớp SIMD == vô hướng\n", checked);
}

// Lưới số nguyên nhỏ: rất nhiều trường hợp hòa đúng (cạnh đứng, cạnh ngang, đồng tuyến, đỉnh trùng, điểm trên cạnh).
TEST(Stage2Kernel, IntegerLatticeAllTies) {
  std::mt19937_64 rng(12);
  std::size_t checked = 0, bad = 0, unsure = 0;
  for (int rep = 0; rep < scaled(400); ++rep) {
    const int range = 2 + static_cast<int>(rng() % 7);
    const std::size_t k = rng() % 24;
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < k; ++i)
      edges.push_back(make(static_cast<double>(rng() % (range + 1)), static_cast<double>(rng() % (range + 1)),
                           static_cast<double>(rng() % (range + 1)), static_cast<double>(rng() % (range + 1))));
    std::vector<Point> pts;
    for (int x = -1; x <= range + 1; ++x)
      for (int y = -1; y <= range + 1; ++y) {
        pts.push_back({static_cast<double>(x), static_cast<double>(y)});
        pts.push_back({x + 0.5, y + 0.5});
        pts.push_back({static_cast<double>(x), y + 0.5});
        pts.push_back({x + 0.5, static_cast<double>(y)});
      }
    bad += compare_all(edges, pts, rng, "lattice");
    unsure += count_unsure(edges, pts);
    checked += pts.size() * 2 * available_levels().size();
  }
  EXPECT_EQ(bad, 0u);
  EXPECT_GT(unsure, 1000u) << "test phải thực sự chạm đường fallback chính xác";
  std::printf("[stage2] lưới nguyên (nhiều ca hòa): %zu phép so khớp SIMD == vô hướng (%zu cặp cạnh–điểm dùng orient2d chính xác)\n",
              checked, unsure);
}

// Điểm cách đường thẳng cạnh vài ulp (và đúng trên đường thẳng): bộ lọc không chắc chắn => rơi về orient2d chính xác.
TEST(Stage2Kernel, NearCollinearPointsForceExactFallback) {
  std::mt19937_64 rng(13);
  std::uniform_real_distribution<double> u(-180, 180), t01(0, 1);
  std::size_t checked = 0, bad = 0, unsure = 0;
  for (int rep = 0; rep < scaled(1500); ++rep) {
    const std::size_t k = 1 + rng() % 12;
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < k; ++i) edges.push_back(make(u(rng), u(rng) / 2, u(rng), u(rng) / 2));
    std::vector<Point> pts;
    for (const Edge& e : edges) {
      const double t = t01(rng);
      // điểm "trên" cạnh theo số học làm tròn, rồi dịch y đi -3..3 ulp, và dịch x vài ulp
      const double px = e.x0 + t * (e.x1 - e.x0), py = e.y0 + t * (e.y1 - e.y0);
      for (int du = -3; du <= 3; ++du) {
        double y = py, x = px;
        for (int s = 0; s < std::abs(du); ++s) y = std::nextafter(y, du > 0 ? 1e9 : -1e9);
        pts.push_back({x, y});
        for (int s = 0; s < std::abs(du); ++s) x = std::nextafter(x, du > 0 ? 1e9 : -1e9);
        pts.push_back({x, py});
      }
      pts.push_back({e.x0, e.y0});
      pts.push_back({e.x1, e.y1});
      // trung điểm chính xác khi tọa độ là bội của 2^-k
      pts.push_back({0.5 * (e.x0 + e.x1), 0.5 * (e.y0 + e.y1)});
    }
    bad += compare_all(edges, pts, rng, "near-collinear");
    unsure += count_unsure(edges, pts);
    checked += pts.size() * 2 * available_levels().size();
  }
  EXPECT_EQ(bad, 0u);
  EXPECT_GT(unsure, 1000u) << "test phải thực sự chạm đường fallback chính xác";
  std::printf("[stage2] gần đồng tuyến: %zu phép so khớp SIMD == vô hướng (%zu cặp cạnh–điểm dùng orient2d chính xác)\n",
              checked, unsure);
}

// Toạ độ kiểu thực (lon/lat quanh một điểm, cạnh ngắn như cạnh ô H3 res 9..12): sai số tương đối nhỏ, nhiều ca sát.
TEST(Stage2Kernel, ShortEdgesNearALocation) {
  std::mt19937_64 rng(14);
  std::uniform_real_distribution<double> d(-1e-3, 1e-3);
  std::size_t checked = 0, bad = 0;
  for (int rep = 0; rep < scaled(800); ++rep) {
    const double cx = 105.0 + d(rng) * 100, cy = 16.0 + d(rng) * 100;
    const std::size_t k = 1 + rng() % 20;
    std::vector<Edge> edges;
    for (std::size_t i = 0; i < k; ++i) edges.push_back(make(cx + d(rng), cy + d(rng), cx + d(rng), cy + d(rng)));
    std::vector<Point> pts;
    for (int i = 0; i < 60; ++i) pts.push_back({cx + d(rng), cy + d(rng)});
    for (const Edge& e : edges) {
      pts.push_back({e.x0 + 1e-15, e.y0});
      pts.push_back({e.x1, e.y1 - 1e-15});
    }
    bad += compare_all(edges, pts, rng, "short");
    checked += pts.size() * 2 * available_levels().size();
  }
  EXPECT_EQ(bad, 0u);
  std::printf("[stage2] cạnh ngắn tọa độ thực: %zu phép so khớp SIMD == vô hướng\n", checked);
}

// Hai chế độ đường chính xác (Adaptive mặc định / Expansion như Pha 0–6) chỉ khác tốc độ: mọi ISA và edge_filtered (đường vô hướng của
// ô nhúng, kho Compact, R-tree) phải GIỐNG HỆT tham chiếu scan_scalar / edge_exact_pts (orient2d) ở cả hai chế độ, trên đúng các ca có
// lane «không chắc»: lưới nguyên (nhiều ca hòa), điểm trùng đỉnh, điểm nội suy trên cạnh, cạnh ngắn tọa độ lon/lat thực.
TEST(Stage2Kernel, ExactFallbackModesAgree) {
  struct Restore {
    ~Restore() { s2::set_exact_fallback(s2::ExactFallback::Adaptive); }
  } restore;
  EXPECT_EQ(s2::exact_fallback(), s2::ExactFallback::Adaptive);  // mặc định
  EXPECT_STREQ(s2::name(s2::ExactFallback::Adaptive), "adaptive");
  EXPECT_STREQ(s2::name(s2::ExactFallback::Expansion), "expansion");
  std::size_t bad = 0, unsure = 0, checked = 0;
  for (s2::ExactFallback mode : {s2::ExactFallback::Expansion, s2::ExactFallback::Adaptive}) {
    s2::set_exact_fallback(mode);
    ASSERT_EQ(s2::exact_fallback(), mode);
    std::mt19937_64 rng(15);  // cùng dữ liệu cho hai chế độ
    std::uniform_real_distribution<double> d(-1e-3, 1e-3), t01(0.0, 1.0);
    for (int rep = 0; rep < scaled(300); ++rep) {
      std::vector<Edge> edges;
      std::vector<Point> pts;
      if (rep % 2 == 0) {  // lưới nguyên nhỏ
        const int range = 2 + static_cast<int>(rng() % 7);
        for (std::size_t i = 0, k = 1 + rng() % 20; i < k; ++i)
          edges.push_back(make(static_cast<double>(rng() % (range + 1)), static_cast<double>(rng() % (range + 1)),
                               static_cast<double>(rng() % (range + 1)), static_cast<double>(rng() % (range + 1))));
        for (int x = -1; x <= range + 1; ++x)
          for (int y = -1; y <= range + 1; ++y) pts.push_back({static_cast<double>(x), static_cast<double>(y)});
      } else {  // cạnh ngắn quanh một vị trí lon/lat thực, điểm trùng đỉnh và nội suy trên cạnh
        const double cx = 105.85 + d(rng) * 100, cy = 21.03 + d(rng) * 100;
        for (std::size_t i = 0, k = 1 + rng() % 20; i < k; ++i) edges.push_back(make(cx + d(rng), cy + d(rng), cx + d(rng), cy + d(rng)));
        for (const Edge& e : edges) {
          const double t = t01(rng);
          pts.push_back({e.x0, e.y0});
          pts.push_back({e.x1, e.y1});
          pts.push_back({e.x0 + t * (e.x1 - e.x0), e.y0 + t * (e.y1 - e.y0)});
          pts.push_back({e.x0, cy + d(rng)});
        }
      }
      bad += compare_all(edges, pts, rng, s2::name(mode));
      for (const Edge& e : edges)
        for (const Point& p : pts) {
          bool pa = false, pb = false;
          const bool on_a = s2::edge_filtered(e.x0, e.y0, e.x1, e.y1, p.x, p.y, &pa);
          const bool on_b = s2::edge_exact_pts(e.x0, e.y0, e.x1, e.y1, p.x, p.y, &pb);
          if ((on_a != on_b || (!on_a && pa != pb)) && bad++ < 5)
            ADD_FAILURE() << s2::name(mode) << " edge_filtered p=(" << p.x << "," << p.y << ")";
        }
      unsure += count_unsure(edges, pts);
      checked += pts.size() * (2 * available_levels().size() + edges.size());
    }
  }
  EXPECT_EQ(bad, 0u);
  EXPECT_GT(unsure, 2000u) << "test phải thực sự chạm đường chính xác";
  std::printf("[stage2] hai chế độ fallback: %zu phép so khớp == tham chiếu (%zu cặp cạnh–điểm qua đường chính xác)\n", checked, unsure);
}

TEST(Stage2Kernel, ResolveAndNames) {
  EXPECT_EQ(s2::resolve(s2::SimdLevel::Scalar), s2::SimdLevel::Scalar);
  const s2::SimdLevel autol = s2::resolve(s2::SimdLevel::Auto);
  EXPECT_TRUE(autol == s2::SimdLevel::Scalar || autol == s2::SimdLevel::Avx2 || autol == s2::SimdLevel::Avx512);
  if (!s2::avx512_supported()) {
    EXPECT_THROW(s2::resolve(s2::SimdLevel::Avx512), std::runtime_error);
  }
  if (!s2::avx2_supported()) {
    EXPECT_THROW(s2::resolve(s2::SimdLevel::Avx2), std::runtime_error);
  }
  EXPECT_NE(s2::scan_fn(autol), nullptr);
}

// Hai cạnh nhúng bằng SSE2 (hướng 2a, §12.4): edge_flags2 phải trả đúng (a ^ b) & 1 | (a | b) & 2 của hai lần edge_flags vô hướng trên mọi
// đầu vào — cạnh ngẫu nhiên, cạnh đứng / ngang, cạnh lính canh (x0 = +inf, x1 = -inf), p trùng đỉnh, p trên đường thẳng cạnh, p cùng
// hoành độ với đầu mút, và tọa độ kinh vĩ thật (|x| ~ 100: bộ lọc tĩnh sát ngưỡng).
TEST(Stage2Kernel, EdgeFlags2MatchesScalarPair) {
  std::mt19937_64 rng(77);
  std::uniform_real_distribution<double> u(-10, 10), small(-1e-9, 1e-9), t01(0, 1);
  std::uniform_int_distribution<int> kind(0, 9);
  const double inf = std::numeric_limits<double>::infinity();
  auto edge = [&](int k, double* e) {  // e = [x0, y0, x1, y1], x0 ≤ x1 (như bản ghi)
    double ax = u(rng), ay = u(rng), bx = u(rng), by = u(rng);
    if (k == 0) bx = ax;                                     // cạnh đứng
    if (k == 1) by = ay;                                     // cạnh ngang
    if (k == 2) {                                            // cạnh lính canh
      e[0] = inf, e[1] = 0.0, e[2] = -inf, e[3] = 0.0;
      return;
    }
    if (k == 3) ax += 105.0, bx += 105.0, ay += 21.0, by += 21.0;  // tọa độ kinh vĩ thật
    if (ax > bx) std::swap(ax, bx), std::swap(ay, by);
    e[0] = ax, e[1] = ay, e[2] = bx, e[3] = by;
  };
  alignas(64) double e[8];
  std::size_t checked = 0, unsure = 0, toggles = 0;
  for (int rep = 0; rep < scaled(200000); ++rep) {
    edge(kind(rng), e);
    edge(kind(rng), e + 4);
    const double* src = e + 4 * (rep & 1);  // điểm suy ra từ một trong hai cạnh
    Point p{u(rng), u(rng)};
    switch (rep % 6) {
      case 0: if (std::isfinite(src[0])) p = {src[0], src[1]}; break;                  // trùng đỉnh
      case 1: if (std::isfinite(src[2])) p = {src[2], src[3]}; break;
      case 2:
        if (std::isfinite(src[0])) {  // trên đường thẳng cạnh (nội suy) và lệch ±1e-9
          const double t = t01(rng);
          p = {src[0] + t * (src[2] - src[0]), src[1] + t * (src[3] - src[1]) + (rep % 12 < 6 ? 0.0 : small(rng))};
        }
        break;
      case 3: if (std::isfinite(src[0])) p.x = src[(rep / 6) % 2 == 0 ? 0 : 2]; break;  // cùng hoành độ với đầu mút
      default: break;
    }
    const unsigned a = s2::edge_flags(e, p.x, p.y), b = s2::edge_flags(e + 4, p.x, p.y);
    const unsigned want = ((a ^ b) & 1U) | ((a | b) & 2U);
    const unsigned got = s2::edge_flags2(e, p.x, p.y);
    ASSERT_EQ(got, want) << "e0=(" << e[0] << "," << e[1] << "," << e[2] << "," << e[3] << ") e1=(" << e[4] << "," << e[5] << ","
                         << e[6] << "," << e[7] << ") p=(" << p.x << "," << p.y << ")";
    ++checked;
    unsure += (want & 2U) != 0;
    toggles += want & 1U;
  }
  std::printf("[edge_flags2] %zu cặp cạnh: %zu có cạnh không chắc, %zu parity lẻ\n", checked, unsure, toggles);
  EXPECT_GT(unsure, checked / 100);  // ca suy biến thật sự được thử
}
