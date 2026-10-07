#pragma once
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace pip {

using CellId = std::uint64_t;

// Tọa độ phẳng (lon, lat) tính bằng độ: x = lon, y = lat.
struct Point {
  double x;
  double y;
};

struct BBox {
  double xmin;
  double ymin;
  double xmax;
  double ymax;
  bool contains(Point p) const { return p.x >= xmin && p.x <= xmax && p.y >= ymin && p.y <= ymax; }
};

// Cạnh đã chuẩn hóa: x0 <= x1 (đầu trái trước). Cạnh đứng có x0 == x1.
struct Edge {
  double x0, y0, x1, y1;
};

// Đa giác = tập vòng (ring). Vòng ngoài và lỗ được xử lý chung bằng quy tắc chẵn-lẻ
// (even-odd) trên mọi vòng; mỗi vòng đóng ngầm (đỉnh cuối nối về đỉnh đầu).
struct Polygon {
  std::vector<std::vector<Point>> rings;

  std::size_t num_vertices() const {
    std::size_t n = 0;
    for (const auto& r : rings) n += r.size();
    return n;
  }
  BBox bbox() const;
};

// Chuẩn hóa cạnh a->b thành Edge (x0 <= x1). Cạnh có độ dài 0 trả false.
inline bool make_edge(Point a, Point b, Edge& e) {
  if (a.x == b.x && a.y == b.y) return false;
  if (a.x > b.x || (a.x == b.x && a.y > b.y)) std::swap(a, b);
  e = {a.x, a.y, b.x, b.y};
  return true;
}

// Duyệt mọi cạnh (đã chuẩn hóa, bỏ cạnh độ dài 0) của đa giác.
template <class F>
void for_each_edge(const Polygon& poly, F&& f) {
  for (const auto& ring : poly.rings) {
    const std::size_t n = ring.size();
    for (std::size_t i = 0; i < n; ++i) {
      Edge e;
      if (make_edge(ring[i], ring[(i + 1) % n], e)) f(e);
    }
  }
}

inline BBox Polygon::bbox() const {
  BBox b{1e300, 1e300, -1e300, -1e300};
  for (const auto& r : rings)
    for (const auto& p : r) {
      b.xmin = std::min(b.xmin, p.x);
      b.ymin = std::min(b.ymin, p.y);
      b.xmax = std::max(b.xmax, p.x);
      b.ymax = std::max(b.ymax, p.y);
    }
  return b;
}

}  // namespace pip
