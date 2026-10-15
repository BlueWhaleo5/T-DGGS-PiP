#pragma once
#include <cstddef>
#include <cstdint>

#include "pip/core/types.hpp"

namespace pip {

// Hộp lon/lat của một ô H3 dùng lúc dựng chỉ mục (§19).
//
// Đa giác được coi là phẳng trong (lon, lat), còn vùng của ô H3 — tập điểm mà latLngToCell gán cho ô — là đa giác cầu có cạnh là CUNG
// TRÒN LỚN giữa các đỉnh liên tiếp của cellToBoundary: trong mỗi mặt icosahedron, H3 dùng phép chiếu gnomonic (biến đường thẳng của lưới
// lục giác thành đường tròn lớn), và ranh giới giữa hai mặt cũng là một đường tròn lớn (mặt phẳng trung trực của hai tâm mặt, đi qua tâm
// cầu); cellToBoundary trả cả các đỉnh ở chỗ cạnh ô cắt cạnh mặt. Từ đó có một hộp CHỨNG MINH ĐƯỢC cho từng ô:
//   - kinh độ: dọc một cung tròn lớn không qua cực, kinh độ đơn điệu (mỗi nửa kinh tuyến cắt đường tròn lớn đúng một lần), nên khoảng
//     kinh độ của ô = khoảng kinh độ của các đỉnh;
//   - vĩ độ: tham số theo độ dài cung, φ'' = −sin²α·tan φ nên |φ''| ≤ tan|φ|max, và cung lệch khỏi đoạn nối hai đầu mút tối đa
//     tan|φ|max · θ² / 8, với θ ≤ |Δφ| + cos(φmin)·|Δλ| (đường đi dọc kinh tuyến rồi vĩ tuyến không ngắn hơn cung). Chỉ cần một cos và
//     một tan mỗi ô; xem cell_box_deg trong src/delta_bound.cpp.
// Hộp được nới kCellBoxMarginDeg cho sai số làm tròn của cellToBoundary / latLngToCell (tests/test_delta_bound.cpp: trên hàng triệu
// điểm ở res 0..15, kể cả sát biên mặt icosahedron, quanh ngũ giác và dải 80–89°, không điểm nào nằm ngoài hộp kể cả khi chưa nới).
// Thay cho δ(res) thực nghiệm của §1–§18 (cùng một độ nới cho mọi ô, ước lượng bằng lấy mẫu 20 000 ô × hệ số 2).
inline constexpr double kCellBoxMarginDeg = 1e-9;

// Ghi hộp (đã nới kCellBoxMarginDeg) của ô c vào out. Trả false nếu ô không có hộp phẳng hợp lệ: cellToBoundary lỗi, ô cắt antimeridian
// (khoảng kinh độ > 180°) hoặc cạnh ô có thể chạm quá 89° vĩ độ — các ô này đi đường Fallback (exact toàn đa giác).
bool cell_box_deg(CellId c, BBox& out);

// δ(res) thực nghiệm của §1–§18 (chỉ còn để đối chứng: TriStateOptions::delta_deg >= 0 dựng theo cách cũ). Độ lệch lớn nhất giữa cạnh ô H3
// (cung tròn lớn) và dây cung nối hai đỉnh liền kề trong (lon, lat), trên `n_cells` ô ngẫu nhiên đều trên cầu (bỏ ô cắt antimeridian),
// nhân safety_factor. Không phải cận chứng minh được.
double estimate_delta_deg(int res, std::size_t n_cells = 20000, std::uint64_t seed = 1, double safety_factor = 2.0);

}  // namespace pip
