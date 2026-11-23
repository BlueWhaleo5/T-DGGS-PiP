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
// Độ nới gồm ba phần. (§19.6) kCellBoxMarginDeg tuyệt đối cho sai số làm tròn double của cellToBoundary / latLngToCell (cỡ 1e-13°), cộng
// kCellBoxMarginRel × cạnh lớn của hộp cho chỗ duy nhất libh3 xấp xỉ có chủ ý: ở res lớp III, điểm cạnh ô cắt cạnh mặt bị bỏ (không thành đỉnh)
// khi cách đỉnh ô dưới FLT_EPSILON ≈ 1.2e-7 đơn vị lưới nền (_v2dAlmostEquals; ô rộng ≈ 3.5 đơn vị), nên biên thật có thể lệch khỏi chuỗi
// cung tới ~4e-8 lần bề rộng ô. (§25) kCellBoxAcosK · u / (sin(r_min) · cos φ) cho sai số của latLngToCell quanh TÂM MẶT icosahedron: libh3 tính góc
// r tới tâm mặt bằng acos(1 − sqd/2), sai tới ~u / sin r, nên sát tâm mặt nó gán cho ô cả điểm nằm ngoài vùng cellToBoundary của ô — vượt
// kCellBoxMarginDeg từ res ~11 trở lên (tools/exactness_probe tìm ra; r_min = cận dưới của góc từ biên ô tới tâm mặt gần nhất, u = 2^-53).
// Kiểm: tests/test_delta_bound.cpp (mọi ô ở res 0..2, và res 0..5 với PIP_EXHAUSTIVE; lân cận 20 tâm mặt ở res 9..15).
// Thay cho δ(res) thực nghiệm của §1–§18 (cùng một độ nới cho mọi ô, ước lượng bằng lấy mẫu 20 000 ô × hệ số 2).
inline constexpr double kCellBoxMarginDeg = 1e-9;
inline constexpr double kCellBoxMarginRel = 1e-6;
inline constexpr double kCellBoxAcosK = 16.0;  // hằng số đo được ≤ 1 theo cung (§25); cùng cơ chế và cùng hệ số với Kb của dải bảo vệ encoder

// Ghi hộp (đã nới) của ô c vào out; pad_deg != nullptr nhận độ nới đã dùng. Trả false nếu ô không có hộp phẳng hợp lệ: cellToBoundary lỗi,
// ô cắt antimeridian (khoảng kinh độ > 180°) hoặc cạnh ô có thể chạm quá 89° vĩ độ — các ô này đi đường Fallback (exact toàn đa giác).
bool cell_box_deg(CellId c, BBox& out, double* pad_deg = nullptr);

// §29. Hộp (đã nới) của VÙNG TIỀN TỐ của c: tập điểm p mà ô H3 của p ở MỘT res bất kỳ ≥ res(c) (do libh3 gán) có c là tổ tiên theo mã
// (cellToParent). Phân cấp H3 không lồng nhau về hình học — với ~6.4% điểm, cellToParent(latLngToCell(p, 15), r) ≠ latLngToCell(p, r) — nhưng
// vùng tiền tố thì lồng nhau đúng: vùng của c là hợp rời của vùng 7 con. Bổ đề: trong mặt phẳng gnomonic của mặt icosahedron chứa p, tâm con
// lệch tâm cha đúng một vectơ lưới (√3 lần bán kính ngoại tiếp ở res con, bán kính giảm √7 mỗi res), nên p cách tâm c không quá
// ρ·R(c), ρ = √3 / (√7 − 1) ≈ 1.0541 (đo được tới 1.047). Hộp = hộp cung của đa giác 12 cạnh ngoại tiếp đĩa ρR, hợp với cell_box_deg(c), cùng
// các độ nới như trên (sai số của latLngToCell ở res mịn nằm trong độ nới acos). Vì hộp chứa cả vùng ô hình học, một chỉ mục dựng bằng hộp
// này trả lời đúng cho cả latLngToCell(p, r) lẫn tổ tiên ở res r của ô mịn hơn.
// Trả false (→ Fallback) cho ngũ giác, ô có đỉnh méo, và ô có tâm cách cạnh mặt icosahedron ≤ 2.5·ρ·R (khi đó điểm của mặt khác có thể nhận
// c làm tổ tiên và lập luận một mặt phẳng không áp dụng).
bool prefix_box_deg(CellId c, BBox& out, double* pad_deg = nullptr);

// δ(res) thực nghiệm của §1–§18 (chỉ còn để đối chứng: TriStateOptions::delta_deg >= 0 dựng theo cách cũ). Độ lệch lớn nhất giữa cạnh ô H3
// (cung tròn lớn) và dây cung nối hai đỉnh liền kề trong (lon, lat), trên `n_cells` ô ngẫu nhiên đều trên cầu (bỏ ô cắt antimeridian),
// nhân safety_factor. Không phải cận chứng minh được.
double estimate_delta_deg(int res, std::size_t n_cells = 20000, std::uint64_t seed = 1, double safety_factor = 2.0);

}  // namespace pip
