#pragma once
#include "pip/core/edge_x_index.hpp"
#include "pip/core/exact_predicates.hpp"

namespace pip {

// Ground truth tăng tốc: cùng ngữ nghĩa với point_in_polygon_exact (boundary-inclusive,
// chính xác) nhưng chỉ duyệt các cạnh có khoảng x chứa px. Đã được test đối chiếu
// với bản brute force.
class AcceleratedPip {
 public:
  explicit AcceleratedPip(const Polygon& poly) : index_(poly) {}

  bool contains(Point p) const {
    bool inside = false, on_boundary = false;
    index_.query(p.x, p.x, [&](const Edge& e) {
      const Point l{e.x0, e.y0}, r{e.x1, e.y1};
      if (point_on_segment(l, r, p)) {
        on_boundary = true;
        return;
      }
      if (e.x0 == e.x1) return;
      if (p.x >= e.x0 && p.x < e.x1 && orient2d(l, r, p) < 0) inside = !inside;
    });
    return on_boundary || inside;
  }

  const EdgeXIndex& index() const { return index_; }

 private:
  EdgeXIndex index_;
};

}  // namespace pip
