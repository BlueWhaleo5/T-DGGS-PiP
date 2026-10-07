#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>

#include "pip/core/exact_predicates.hpp"
#include "test_util.hpp"

using pip::orient2d;
using pip::Point;

namespace {
__extension__ typedef __int128 i128;

int sgn(i128 v) { return v > 0 ? 1 : (v < 0 ? -1 : 0); }

// Tham chiếu số nguyên chính xác: tọa độ = int64 / 2^20 (biểu diễn chính xác trong double).
int orient_ref(long long ax, long long ay, long long bx, long long by, long long cx, long long cy) {
  const i128 l = static_cast<i128>(ax - cx) * (by - cy);
  const i128 r = static_cast<i128>(ay - cy) * (bx - cx);
  return sgn(l - r);
}
constexpr double kScale = 1.0 / (1 << 20);
Point P(long long x, long long y) { return {static_cast<double>(x) * kScale, static_cast<double>(y) * kScale}; }
}  // namespace

TEST(Orient2d, BasicSigns) {
  EXPECT_EQ(orient2d({0, 0}, {1, 0}, {0, 1}), 1);
  EXPECT_EQ(orient2d({0, 0}, {1, 0}, {0, -1}), -1);
  EXPECT_EQ(orient2d({0, 0}, {1, 1}, {2, 2}), 0);
}

TEST(Orient2d, ShewchukNearlyCollinear) {
  // Ví dụ kinh điển: điểm gần thẳng hàng làm hỏng định thức dấu phẩy động thô.
  const Point a{0.5, 0.5}, b{12.0, 12.0};
  int zeros = 0;
  for (int i = 0; i < 256; ++i) {
    Point c{24.0 + i * std::ldexp(1.0, -40), 24.0};
    const int s = orient2d(a, b, c);
    // c.x >= 24 = c.y  => c nằm bên phải (dưới) đường y=x: định hướng không dương.
    EXPECT_LE(s, 0);
    if (s == 0) ++zeros;
  }
  EXPECT_EQ(zeros, 1);  // chỉ i=0 là thẳng hàng tuyệt đối
}

TEST(Orient2d, RandomMatchesInt128) {
  std::mt19937_64 rng(12345);
  std::uniform_int_distribution<long long> big(-(1LL << 30), 1LL << 30);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  int exact_zero = 0;
  for (int it = 0; it < 300000; ++it) {
    const long long ax = big(rng), ay = big(rng), bx = big(rng), by = big(rng);
    long long cx, cy;
    switch (it % 3) {
      case 0:  // ngẫu nhiên hoàn toàn
        cx = big(rng);
        cy = big(rng);
        break;
      case 1: {  // gần thẳng hàng
        const double t = u01(rng) * 3.0 - 1.0;
        cx = ax + std::llround(t * static_cast<double>(bx - ax)) + (static_cast<long long>(rng() % 3) - 1);
        cy = ay + std::llround(t * static_cast<double>(by - ay)) + (static_cast<long long>(rng() % 3) - 1);
        break;
      }
      default: {  // thẳng hàng tuyệt đối theo bội nguyên
        const long long k = static_cast<long long>(rng() % 5) - 2;
        cx = ax + k * (bx - ax) / 2;
        cy = ay + k * (by - ay) / 2;
        break;
      }
    }
    const int ref = orient_ref(ax, ay, bx, by, cx, cy);
    if (ref == 0) ++exact_zero;
    ASSERT_EQ(orient2d(P(ax, ay), P(bx, by), P(cx, cy)), ref) << "it=" << it;
  }
  EXPECT_GT(exact_zero, 1000);  // bảo đảm test thật sự chạm nhánh "bằng 0"
}

// orient2d_adaptive trên cùng bộ sinh với tham chiếu int128, thêm ca c trùng đầu mút và cạnh ngang/đứng đi qua c.
TEST(Orient2dAdaptive, RandomMatchesInt128) {
  std::mt19937_64 rng(54321);
  std::uniform_int_distribution<long long> big(-(1LL << 30), 1LL << 30);
  std::uniform_real_distribution<double> u01(0.0, 1.0);
  int exact_zero = 0;
  for (int it = 0; it < pip_test::scaled(400000); ++it) {
    long long ax = big(rng), ay = big(rng), bx = big(rng), by = big(rng);
    long long cx = big(rng), cy = big(rng);
    switch (it % 6) {
      case 0: break;  // ngẫu nhiên hoàn toàn
      case 1: {       // gần thẳng hàng
        const double t = u01(rng) * 3.0 - 1.0;
        cx = ax + std::llround(t * static_cast<double>(bx - ax)) + (static_cast<long long>(rng() % 3) - 1);
        cy = ay + std::llround(t * static_cast<double>(by - ay)) + (static_cast<long long>(rng() % 3) - 1);
        break;
      }
      case 2: {  // thẳng hàng tuyệt đối theo bội nguyên
        const long long k = static_cast<long long>(rng() % 5) - 2;
        cx = ax + k * (bx - ax) / 2;
        cy = ay + k * (by - ay) / 2;
        break;
      }
      case 3:  // c trùng một đầu mút
        if (rng() & 1) {
          cx = ax;
          cy = ay;
        } else {
          cx = bx;
          cy = by;
        }
        break;
      case 4:  // cạnh ngang qua c (hoặc lệch 1 đơn vị)
        ay = by = cy + static_cast<long long>(rng() % 3) - 1;
        break;
      default:  // cạnh đứng qua c, hoặc c cùng hoành độ với một đầu mút
        if (rng() & 1) ax = bx = cx;
        else cx = (rng() & 1) ? ax : bx;
        break;
    }
    const int ref = orient_ref(ax, ay, bx, by, cx, cy);
    if (ref == 0) ++exact_zero;
    ASSERT_EQ(pip::orient2d_adaptive(P(ax, ay), P(bx, by), P(cx, cy)), ref) << "it=" << it;
  }
  EXPECT_GT(exact_zero, pip_test::scaled(400000) / 10);
}

namespace {
// Phân loại đường đi của orient2d_adaptive (để test chứng minh đã chạm MỌI nhánh): 1 = hiệu bằng 0, 2 = bộ lọc quyết,
// 3 = hiệu chính xác + tích không sai số, 4 = khai triển đầy đủ.
int adaptive_branch(Point a, Point b, Point c) {
  auto exact_diff = [](double u, double v) {
    const double x = u - v, bv = u - x, av = x + bv;
    return ((u - av) + (bv - v)) == 0.0;
  };
  const double acx = a.x - c.x, acy = a.y - c.y, bcx = b.x - c.x, bcy = b.y - c.y;
  if (acx == 0.0 || acy == 0.0 || bcx == 0.0 || bcy == 0.0) return 1;
  const double l = acx * bcy, r = acy * bcx;
  if (std::fabs(l - r) > (3.0 + 16.0 * 0x1p-53) * 0x1p-53 * (std::fabs(l) + std::fabs(r))) return 2;
  const bool exact = exact_diff(a.x, c.x) && exact_diff(a.y, c.y) && exact_diff(b.x, c.x) && exact_diff(b.y, c.y);
  return exact && std::fabs(l) >= 0x1p-900 && std::fabs(r) >= 0x1p-900 ? 3 : 4;
}
}  // namespace

// Tọa độ lon/lat thực (mantissa đầy đủ, không phải lưới nguyên): so với orient2d tham chiếu ở các ca suy biến của Stage 2 — c trùng
// đỉnh, c nội suy trên cạnh, c lệch vài ulp, cạnh ngang/đứng, cạnh dài và ngắn, và cạnh vắt qua 0 (hiệu không chính xác ⇒ nhánh 4).
TEST(Orient2dAdaptive, LonLatDegenerateCasesMatchReference) {
  std::mt19937_64 rng(777);
  std::uniform_real_distribution<double> lon(-180.0, 180.0), lat(-90.0, 90.0), u01(0.0, 1.0), sym(-1.0, 1.0);
  std::uniform_int_distribution<int> kexp(0, 8), ulps(-4, 4);
  long branch[5] = {0, 0, 0, 0, 0};
  const int iters = pip_test::scaled(300000);
  for (int it = 0; it < iters; ++it) {
    // tâm: thường là một vị trí bất kỳ, 1/4 số lần đặt sát gốc tọa độ để cạnh vắt qua kinh tuyến 0 / xích đạo
    const bool near_zero = (it % 4) == 0;
    const double cx0 = near_zero ? 1e-3 * sym(rng) : lon(rng), cy0 = near_zero ? 1e-3 * sym(rng) : lat(rng);
    const double len = std::ldexp(1.0, -3 * kexp(rng)) * (near_zero ? 1.0 : 2.0);  // 2^0 … 2^-24 (≈ 6e-8 độ)
    Point a{cx0 + len * sym(rng), cy0 + len * sym(rng)}, b{cx0 + len * sym(rng), cy0 + len * sym(rng)};
    switch (it % 5) {
      case 0: break;
      case 1: b.y = a.y; break;  // cạnh ngang
      case 2: b.x = a.x; break;  // cạnh đứng
      default: break;
    }
    a = {std::clamp(a.x, -180.0, 180.0), std::clamp(a.y, -90.0, 90.0)};
    b = {std::clamp(b.x, -180.0, 180.0), std::clamp(b.y, -90.0, 90.0)};
    const double t = u01(rng);
    Point on{a.x + t * (b.x - a.x), a.y + t * (b.y - a.y)};
    Point shifted = on;
    for (int s = ulps(rng); s != 0; s += s > 0 ? -1 : 1) shifted.y = std::nextafter(shifted.y, s > 0 ? 1e9 : -1e9);
    for (int s = ulps(rng); s != 0; s += s > 0 ? -1 : 1) shifted.x = std::nextafter(shifted.x, s > 0 ? 1e9 : -1e9);
    // Bộ ba thẳng hàng TUYỆT ĐỐI trên lưới nhị phân 2^-(20+m) quanh tâm (mọi tọa độ và hiệu đều biểu diễn chính xác ⇒ det = 0 thật,
    // bộ lọc không quyết được, hiệu khác 0 và chính xác ⇒ nhánh 3), cùng biến thể c lệch 1 ulp (gần thẳng hàng).
    const double q = std::ldexp(1.0, -20 - 4 * kexp(rng));
    const double gx = std::round(cx0 / q) * q, gy = std::round(cy0 / q) * q;
    const double hx = q * static_cast<double>(1 + static_cast<int>(rng() % 1024)), hy = q * static_cast<double>(static_cast<int>(rng() % 2049) - 1024);
    const Point g0{gx, gy}, g1{gx + hx, gy + hy}, g2{gx + 2.0 * hx, gy + 2.0 * hy};
    const Point g1s{g1.x, std::nextafter(g1.y, (rng() & 1) ? 1e9 : -1e9)};
    struct Tri {
      Point a, b, c;
    };
    const Tri tris[] = {{a, b, a}, {a, b, b}, {a, b, on}, {a, b, shifted}, {a, b, {a.x, on.y}}, {a, b, {on.x, b.y}},
                        {a, b, {0.5 * (a.x + b.x), 0.5 * (a.y + b.y)}}, {g0, g2, g1}, {g0, g2, g1s}, {g1, g2, g0}};
    for (const Tri& tr : tris) {
      ++branch[adaptive_branch(tr.a, tr.b, tr.c)];
      ASSERT_EQ(pip::orient2d_adaptive(tr.a, tr.b, tr.c), orient2d(tr.a, tr.b, tr.c))
          << "it=" << it << " a=(" << tr.a.x << "," << tr.a.y << ") b=(" << tr.b.x << "," << tr.b.y << ") c=(" << tr.c.x << "," << tr.c.y << ")";
      ASSERT_EQ(pip::orient2d_adaptive(tr.b, tr.a, tr.c), orient2d(tr.b, tr.a, tr.c)) << "it=" << it;
    }
  }
  std::printf("[orient2d_adaptive] nhánh: hiệu=0 %ld, bộ lọc %ld, tích không sai số %ld, khai triển đầy đủ %ld\n", branch[1], branch[2],
              branch[3], branch[4]);
  const long need = std::max(20, iters / 200);
  EXPECT_GT(branch[1], need);
  EXPECT_GT(branch[2], need);
  EXPECT_GT(branch[3], need);
  EXPECT_GT(branch[4], need);
}

TEST(PointOnSegment, Cases) {
  EXPECT_TRUE(pip::point_on_segment({0, 0}, {2, 2}, {1, 1}));
  EXPECT_TRUE(pip::point_on_segment({0, 0}, {2, 2}, {0, 0}));
  EXPECT_TRUE(pip::point_on_segment({0, 0}, {2, 2}, {2, 2}));
  EXPECT_FALSE(pip::point_on_segment({0, 0}, {2, 2}, {3, 3}));
  EXPECT_FALSE(pip::point_on_segment({0, 0}, {2, 2}, {1, 1.0000000000000002}));
  EXPECT_TRUE(pip::point_on_segment({1, 0}, {1, 5}, {1, 3}));  // cạnh đứng
}
