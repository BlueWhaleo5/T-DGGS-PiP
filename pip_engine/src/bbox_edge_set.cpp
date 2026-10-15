#include "pip/core/bbox_edge_set.hpp"

#include <algorithm>
#include <stdexcept>

#include "pip/core/exact_predicates.hpp"

namespace pip {

void BBoxEdgeSet::add_edge(const Edge& e) {
  const bool x_overlap = !(e.x1 < box.xmin || e.x0 > box.xmax);
  if (!x_overlap) return;  // không bao giờ chứa px ∈ [xmin,xmax] trong [x0,x1)

  // Đường tắt theo hộp bao y (§16.6; cùng kết quả với các phép thử chính xác bên dưới): cạnh nằm hẳn dưới hộp không đóng góp gì; cạnh nằm hẳn
  // trên hộp không chạm hộp và điểm (xs, ymax) nằm dưới đường thẳng của nó, tức side < 0, nên đi thẳng tới phần parity. Hai trường hợp này
  // chiếm gần hết ~60 cạnh mà truy vấn theo x trả về cho mỗi ô biên ở đa giác phức tạp.
  const double ey_min = std::min(e.y0, e.y1), ey_max = std::max(e.y0, e.y1);
  if (ey_max < box.ymin) return;
  if (ey_min > box.ymax) {
    add_parity(e);
    return;
  }

  // Cạnh chạm hộp đóng (giao đoạn–hộp chính xác): lưu NGUYÊN tọa độ gốc, kiểm tra đầy đủ ở truy vấn.
  if (segment_intersects_rect({e.x0, e.y0}, {e.x1, e.y1}, box)) {
    edges.push_back(e);
    return;
  }
  if (e.x0 == e.x1) return;  // cạnh đứng không chạm hộp: không bao giờ được tính (nửa mở rỗng)

  // Cạnh KHÔNG chạm hộp: trong dải x của hộp nó nằm hẳn TRÊN hoặc hẳn DƯỚI hộp (đoạn thẳng liên thông, tránh
  // hộp lồi nên không đổi phía). Xác định bằng một điểm trên cạnh trên của hộp, tại hoành độ xs ∈ [x0,x1]∩[xmin,xmax].
  const double xs = std::max(e.x0, box.xmin);
  const int side = orient2d({e.x0, e.y0}, {e.x1, e.y1}, {xs, box.ymax});  // > 0: điểm nằm TRÊN đường thẳng
  if (side == 0) {  // không thể xảy ra (cạnh sẽ chạm hộp ở trên); giữ lại cho an toàn
    edges.push_back(e);
    return;
  }
  if (side > 0) return;  // cạnh nằm dưới hộp: không bao giờ nằm phía trên điểm trong hộp

  add_parity(e);
}

// Cạnh nằm trên hộp: đóng góp parity [x0 ≤ px] XOR [x1 ≤ px] (cạnh đứng đã bị loại trước đó khi không chạm hộp).
void BBoxEdgeSet::add_parity(const Edge& e) {
  if (e.x0 == e.x1) return;
  if (e.x0 <= box.xmin && box.xmin < e.x1) u0 = !u0;
  if (e.x0 > box.xmin && e.x0 <= box.xmax) {
    breakpoints.push_back(e.x0);
    ++raw_breakpoints;
  }
  if (e.x1 > box.xmin && e.x1 <= box.xmax) {
    breakpoints.push_back(e.x1);
    ++raw_breakpoints;
  }
}

void BBoxEdgeSet::finalize() {
  std::sort(breakpoints.begin(), breakpoints.end());
  // Triệt tiêu theo cặp: giá trị xuất hiện chẵn lần bị loại, lẻ lần giữ một bản.
  std::size_t out = 0;
  for (std::size_t i = 0; i < breakpoints.size();) {
    std::size_t j = i;
    while (j < breakpoints.size() && breakpoints[j] == breakpoints[i]) ++j;
    if (((j - i) & 1U) != 0U) breakpoints[out++] = breakpoints[i];
    i = j;
  }
  breakpoints.resize(out);
  breakpoints.shrink_to_fit();
  edges.shrink_to_fit();
}

BBoxEdgeSet BBoxEdgeSet::restrict(const BBox& sub) const {
  if (!(sub.xmin >= box.xmin && sub.xmax <= box.xmax && sub.ymin >= box.ymin && sub.ymax <= box.ymax && sub.xmin <= sub.xmax &&
        sub.ymin <= sub.ymax))
    throw std::invalid_argument("BBoxEdgeSet::restrict: hộp con phải nằm trong hộp");
  BBoxEdgeSet s(sub);
  // U của tập này tại px ∈ [sub.xmin, sub.xmax] = U(sub.xmin) XOR parity(#{b ∈ (sub.xmin, px]}).
  const auto lo = std::upper_bound(breakpoints.begin(), breakpoints.end(), sub.xmin);
  s.u0 = u0 != (((lo - breakpoints.begin()) & 1) != 0);
  for (auto it = lo; it != breakpoints.end() && *it <= sub.xmax; ++it) {
    s.breakpoints.push_back(*it);
    ++s.raw_breakpoints;
  }
  // Cạnh trong danh sách: phân loại lại theo sub (add_edge đảo s.u0 / thêm breakpoint cho cạnh nằm hẳn trên sub).
  for (const Edge& e : edges) s.add_edge(e);
  s.finalize();
  return s;
}

BBoxEdgeSet BBoxEdgeSet::build(const Polygon& poly, const BBox& box) {
  BBoxEdgeSet s(box);
  for_each_edge(poly, [&](const Edge& e) { s.add_edge(e); });
  s.finalize();
  return s;
}

bool BBoxEdgeSet::contains(Point p) const {
  for (const Edge& e : edges)
    if (point_on_segment({e.x0, e.y0}, {e.x1, e.y1}, p)) return true;

  bool parity = u0;
  const auto cnt = static_cast<std::size_t>(std::upper_bound(breakpoints.begin(), breakpoints.end(), p.x) -
                                            breakpoints.begin());
  parity ^= ((cnt & 1U) != 0U);
  for (const Edge& e : edges) {
    if (e.x0 == e.x1) continue;
    if (p.x >= e.x0 && p.x < e.x1 && orient2d({e.x0, e.y0}, {e.x1, e.y1}, p) < 0) parity = !parity;
  }
  return parity;
}

}  // namespace pip
