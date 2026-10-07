#pragma once
#include <cstdint>

#include "pip/core/bbox_edge_set.hpp"
#include "pip/core/types.hpp"

namespace pip {

// Ô biên ở dạng "lúc dựng" (AoS, có con trỏ heap qua std::vector). Sau khi dựng xong được dẹt hóa vào
// BoundaryStore (mảng phẳng, không con trỏ); chỉ giữ lại khi yêu cầu `retain_reference`.
struct BoundaryCell {
  CellId id = 0;
  BBoxEdgeSet set;           // hộp + danh sách cạnh + breakpoints
  std::uint64_t m_in = 0;    // bit k = 1: tiểu ô k (đã nới biên an toàn) hoàn toàn trong đa giác
  std::uint64_t m_out = 0;   // bit k = 1: hoàn toàn ngoài
  bool center_in = false;    // tâm ô nằm trong đa giác (dùng cho baseline Juhász)
};

}  // namespace pip
