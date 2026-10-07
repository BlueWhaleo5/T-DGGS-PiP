#pragma once
#include <cstdint>

namespace pip {

enum class CellState : std::uint8_t {
  Out = 0,       // không có trong bảng => Cout
  In = 1,        // Cin
  Boundary = 2,  // Cbound (có bản ghi ô biên)
  Fallback = 3   // ô không hỗ trợ hộp phẳng (cắt antimeridian/cực) => kiểm tra exact toàn đa giác
};

// Cách dùng mặt nạ Stage 1: Off = bỏ qua; On = luôn dùng (đúng như bài báo); Auto = chỉ dùng cho ô có nhiều cạnh
// (ô <= 2 cạnh xử lý Stage 2 không rẽ nhánh rẻ hơn cả việc tính chỉ số mặt nạ).
enum class Stage1Mode : std::uint8_t { Off = 0, On = 1, Auto = 2 };

// Đường đi của một truy vấn (phục vụ thống kê và ablation).
enum class QueryPath : std::uint8_t {
  Miss,          // ô không có trong bảng (Cout)
  Interior,      // Cin
  Stage1In,      // Cbound, mặt nạ M_in
  Stage1Out,     // Cbound, mặt nạ M_out
  Stage2,        // Cbound, kiểm tra hình học trong ô
  Fallback,      // ô Fallback hoặc encode lỗi
  BoxViolation   // p nằm ngoài hộp của ô (δ không đủ) -> đã rơi về exact; mong đợi = 0
};

}  // namespace pip
