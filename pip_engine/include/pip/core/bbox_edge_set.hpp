#pragma once
#include <vector>

#include "pip/core/types.hpp"

namespace pip {

// Tập cạnh cục bộ cho một hộp (bbox của ô biên) cho phép quyết định PiP CHÍNH XÁC
// chỉ dựa trên dữ liệu của ô, thay cho việc đếm giao cắt với toàn đa giác.
//
// Ý tưởng (xem docs/spec.md §2): với p ∈ box, tia +y từ p cắt các cạnh e thỏa
// x0 ≤ px < x1 và p nằm dưới e. Chia cạnh thành:
//   * "trong danh sách": bbox của cạnh giao box  -> lưu NGUYÊN tọa độ gốc, kiểm tra đầy đủ;
//   * "ngoài danh sách": bbox rời box. Với px ∈ [xmin,xmax], cạnh chỉ có thể nằm hẳn
//     TRÊN box (đóng góp) hoặc hẳn DƯỚI box (không đóng góp). Đóng góp của chúng là
//     hàm bậc thang của px, đổi dấu parity tại các hoành độ x0/x1 (tọa độ đỉnh gốc,
//     không có số làm tròn): U(px) = u0 XOR parity(#{b : b ≤ px}).
// Các breakpoint được sắp xếp và triệt tiêu theo cặp bằng nhau (hai lần đảo cùng một x
// tự hủy; xảy ra ở mọi đỉnh trung gian của chuỗi cạnh đơn điệu nằm phía trên ô).
struct BBoxEdgeSet {
  BBox box{};
  std::vector<Edge> edges;          // cạnh có bbox giao box (gồm cả cạnh đứng, để kiểm tra on-boundary)
  bool u0 = false;                  // parity các cạnh nằm trên box tại px = xmin
  std::vector<double> breakpoints;  // đã sắp xếp, đã triệt tiêu cặp; b ∈ (xmin, xmax]
  std::size_t raw_breakpoints = 0;  // số breakpoint trước khi triệt tiêu (để thống kê)

  BBoxEdgeSet() = default;
  explicit BBoxEdgeSet(const BBox& b) : box(b) {}

  // Thêm một cạnh (có thể là cạnh bất kỳ của đa giác; tự phân loại). Gọi finalize() khi xong.
  void add_edge(const Edge& e);
  // Đóng góp parity của một cạnh đã biết nằm hẳn TRÊN hộp (dùng nội bộ bởi add_edge).
  void add_parity(const Edge& e);
  void finalize();

  // Dựng bằng cách quét mọi cạnh (tham chiếu/test). Dựng nhanh: EdgeXIndex::query + add_edge.
  static BBoxEdgeSet build(const Polygon& poly, const BBox& box);

  // Tập cho hộp con sub ⊆ box, suy ra CHỈ từ dữ liệu của tập này (không cần đa giác): với mọi p ∈ sub,
  // restrict(sub).contains(p) == contains(p). Hàm bậc thang U (u0 + breakpoints) thu hẹp về [sub.xmin, sub.xmax]; cạnh trong
  // danh sách được phân loại lại theo sub đúng như add_edge (chạm sub: giữ; nằm hẳn trên sub: thành breakpoint/u0; dưới: bỏ).
  // Cạnh ngoài danh sách không bao giờ chạm sub nên không cần. Ném std::invalid_argument nếu sub không nằm trong box.
  BBoxEdgeSet restrict(const BBox& sub) const;

  // Điều kiện: p ∈ box. Boundary-inclusive, bằng point_in_polygon_exact(poly, p).
  bool contains(Point p) const;
};

}  // namespace pip
