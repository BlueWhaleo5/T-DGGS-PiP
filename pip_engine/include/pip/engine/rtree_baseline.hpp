#pragma once
// Baseline "R-tree + ray casting exact" của RQ1 (Pha 5).
//
// R-tree tĩnh dựng hàng loạt kiểu STR (Sort-Tile-Recursive, Leutenegger 1997) trên HỘP BAO CỦA TỪNG CẠNH đa giác. Truy vấn một
// điểm p: tìm mọi cạnh có hộp giao nửa đường thẳng đứng {px} × [py, +∞) (đúng các cạnh mà tia hướng +y từ p có thể cắt, hoặc
// đi qua p), rồi đếm chẵn-lẻ bằng đúng vị từ định hướng chính xác của Pha 0/4 (`s2::edge_filtered`: bộ lọc tĩnh Shewchuk +
// orient2d chính xác). Cùng ngữ nghĩa với ground truth (biên tính là inside), nên FPR = FNR = 0 tuyệt đối.
//
// Đây là phiên bản "R-tree trên cạnh" của baseline R-Tree + GEOS trong bài báo (Bảng 1: O(log M + K), bộ nhớ O(L), exact,
// không SIMD): một chỉ mục không gian tổng quát, không biết gì về lưới DGGS.
#include <cstddef>
#include <cstdint>
#include <vector>

#include "pip/core/types.hpp"

namespace pip {

class EdgeRTree {
 public:
  explicit EdgeRTree(const Polygon& poly, unsigned fanout = 16);

  bool contains(Point p) const;
  void contains_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out) const;

  std::size_t bytes() const;
  std::size_t num_edges() const { return edges_.size(); }
  unsigned height() const { return static_cast<unsigned>(levels_.size()); }

 private:
  struct Node {
    double xmin, ymin, xmax, ymax;
    std::uint32_t first, count;  // đoạn con: ở mức 0 là chỉ số vào edges_, ở mức > 0 là chỉ số vào levels_[mức - 1]
  };
  std::vector<Edge> edges_;                // xếp theo thứ tự lá
  std::vector<std::vector<Node>> levels_;  // levels_[0] = lá; levels_.back() = gốc (1 nút)
};

}  // namespace pip
