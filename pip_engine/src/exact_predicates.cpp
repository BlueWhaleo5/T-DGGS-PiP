#include "pip/core/exact_predicates.hpp"

#include <cmath>

namespace pip {
namespace {

// ---- Các phép biến đổi không sai số (error-free transformations) -------------
// Yêu cầu build với -ffp-contract=off (đã đặt trong CMake) để a*b+c không bị gộp FMA.

inline void two_sum(double a, double b, double& s, double& err) {
  s = a + b;
  const double bb = s - a;
  err = (a - (s - bb)) + (b - bb);
}

inline void two_product(double a, double b, double& p, double& err) {
  p = a * b;
  err = std::fma(a, b, -p);  // chính xác kể cả khi không có FMA phần cứng (libm)
}

// Biểu diễn khai triển: mảng thành phần không chồng lấn, tăng dần theo độ lớn.
struct Expansion {
  double e[16];
  int n = 0;

  // grow_expansion (Shewchuk) có loại bỏ phần tử 0.
  void add(double b) {
    double q = b;
    int m = 0;
    for (int i = 0; i < n; ++i) {
      double h;
      two_sum(q, e[i], q, h);
      if (h != 0.0) e[m++] = h;
    }
    if (q != 0.0 || m == 0) e[m++] = q;
    n = m;
  }
  int sign() const {
    for (int i = n - 1; i >= 0; --i) {
      if (e[i] > 0.0) return 1;
      if (e[i] < 0.0) return -1;
    }
    return 0;
  }
};

// orient = ax*by - ax*cy + bx*cy - bx*ay + cx*ay - cx*by  (khai triển chính xác)
int orient2d_exact(Point a, Point b, Point c) {
  Expansion ex;
  double p, err;
  const double terms[6][2] = {{a.x, b.y}, {a.x, -c.y}, {b.x, c.y}, {b.x, -a.y}, {c.x, a.y}, {c.x, -b.y}};
  for (const auto& t : terms) {
    two_product(t[0], t[1], p, err);
    ex.add(err);
    ex.add(p);
  }
  return ex.sign();
}

constexpr double kEps = 1.1102230246251565e-16;  // 2^-53
constexpr double kCcwErrBoundA = (3.0 + 16.0 * kEps) * kEps;

}  // namespace

int orient2d(Point a, Point b, Point c) {
  const double detleft = (a.x - c.x) * (b.y - c.y);
  const double detright = (a.y - c.y) * (b.x - c.x);
  const double det = detleft - detright;
  double detsum;
  if (detleft > 0.0) {
    if (detright <= 0.0) return det > 0.0 ? 1 : (det < 0.0 ? -1 : 0);
    detsum = detleft + detright;
  } else if (detleft < 0.0) {
    if (detright >= 0.0) return det > 0.0 ? 1 : (det < 0.0 ? -1 : 0);
    detsum = -detleft - detright;
  } else {
    // detleft == 0: các hiệu a-c, b-c tính chính xác khi bằng 0 nên det = -detright đủ tin cậy
    // trừ trường hợp underflow; để an toàn vẫn rơi về đường chính xác nếu det == 0.
    if (det != 0.0) return det > 0.0 ? 1 : -1;
    return orient2d_exact(a, b, c);
  }
  const double errbound = kCcwErrBoundA * detsum;
  if (det > errbound) return 1;
  if (-det > errbound) return -1;
  return orient2d_exact(a, b, c);
}

namespace {

// Two_Diff (Shewchuk): x = fl(a − b), y = phần dư, a − b = x + y CHÍNH XÁC.
inline void two_diff(double a, double b, double& x, double& y) {
  x = a - b;
  const double bvirt = a - x;
  const double avirt = x + bvirt;
  const double bround = bvirt - b;
  const double around = a - avirt;
  y = around + bround;
}

inline int sgn(double v) { return (v > 0.0) - (v < 0.0); }

}  // namespace

int orient2d_adaptive(Point a, Point b, Point c) {
  const double acx = a.x - c.x, acy = a.y - c.y, bcx = b.x - c.x, bcy = b.y - c.y;
  // 1. Định thức = acx·bcy − acy·bcx. Phép trừ IEEE (có underflow dần) cho fl(u − v) = 0 khi và chỉ khi u = v, và luôn giữ dấu của
  //    u − v: nếu một hiệu bằng 0 thì số hạng chứa nó bằng 0 thật, dấu của số hạng còn lại là tích các dấu — chính xác, không cần độ lớn.
  if (acx == 0.0 || bcy == 0.0) return -(sgn(acy) * sgn(bcx));
  if (acy == 0.0 || bcx == 0.0) return sgn(acx) * sgn(bcy);
  // 2. Bộ lọc tĩnh (cùng cận với orient2d).
  const double detleft = acx * bcy, detright = acy * bcx, det = detleft - detright;
  if (std::fabs(det) > kCcwErrBoundA * (std::fabs(detleft) + std::fabs(detright))) return sgn(det);
  // 3. Bốn hiệu chính xác (phần dư Two_Diff = 0): định thức là hiệu hai tích của số double. two_product chính xác khi phần dư không
  //    underflow; |tích| ≥ 2^-900 dư điều kiện đó (lon/lat thực tế cách ngưỡng này hàng trăm bậc độ lớn). Dấu = dấu của khai triển không
  //    chồng lấn 4 thành phần.
  double x, tacx, tacy, tbcx, tbcy;
  two_diff(a.x, c.x, x, tacx);
  two_diff(a.y, c.y, x, tacy);
  two_diff(b.x, c.x, x, tbcx);
  two_diff(b.y, c.y, x, tbcy);
  if (tacx == 0.0 && tacy == 0.0 && tbcx == 0.0 && tbcy == 0.0 && std::fabs(detleft) >= 0x1p-900 && std::fabs(detright) >= 0x1p-900) {
    double pl, el, pr, er;
    two_product(acx, bcy, pl, el);
    two_product(acy, bcx, pr, er);
    Expansion ex;
    ex.add(el);
    ex.add(pl);
    ex.add(-er);
    ex.add(-pr);
    return ex.sign();
  }
  // 4. Hiệu không chính xác (đầu mút và c khác dấu / lệch nhau hơn 2 lần, vd. ô vắt qua kinh tuyến gốc) hoặc tích quá nhỏ.
  return orient2d_exact(a, b, c);
}

bool point_on_segment(Point a, Point b, Point p) {
  if (p.x < std::fmin(a.x, b.x) || p.x > std::fmax(a.x, b.x)) return false;
  if (p.y < std::fmin(a.y, b.y) || p.y > std::fmax(a.y, b.y)) return false;
  return orient2d(a, b, p) == 0;
}

bool segment_intersects_rect(Point a, Point b, const BBox& r) {
  if (std::fmax(a.x, b.x) < r.xmin || std::fmin(a.x, b.x) > r.xmax || std::fmax(a.y, b.y) < r.ymin ||
      std::fmin(a.y, b.y) > r.ymax)
    return false;
  if (r.contains(a) || r.contains(b)) return true;
  const Point corners[4] = {{r.xmin, r.ymin}, {r.xmax, r.ymin}, {r.xmax, r.ymax}, {r.xmin, r.ymax}};
  int pos = 0, neg = 0;
  for (const Point& c : corners) {
    const int s = orient2d(a, b, c);
    if (s > 0) ++pos;
    if (s < 0) ++neg;
  }
  return !(pos == 4 || neg == 4);
}

bool point_in_polygon_exact(const Polygon& poly, Point p) {
  bool inside = false;
  for (const auto& ring : poly.rings) {
    const std::size_t n = ring.size();
    for (std::size_t i = 0; i < n; ++i) {
      Edge e;
      if (!make_edge(ring[i], ring[(i + 1) % n], e)) continue;
      const Point l{e.x0, e.y0}, r{e.x1, e.y1};
      if (point_on_segment(l, r, p)) return true;
      if (e.x0 == e.x1) continue;  // cạnh đứng: nửa mở rỗng
      if (p.x >= e.x0 && p.x < e.x1 && orient2d(l, r, p) < 0) inside = !inside;
    }
  }
  return inside;
}

}  // namespace pip
