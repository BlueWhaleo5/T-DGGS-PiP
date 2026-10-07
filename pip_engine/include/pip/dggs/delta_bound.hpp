#pragma once
#include <cstddef>
#include <cstdint>

namespace pip {

// Ước lượng cận độ lệch δ(res) (đơn vị: độ trong mặt phẳng lon/lat) giữa cạnh ô H3
// (cung tròn lớn) và dây cung nối hai đỉnh liền kề trong (lon,lat).
// Lấy mẫu `n_cells` ô ngẫu nhiên đều trên cầu, mỗi cạnh lấy mẫu dày; bỏ qua ô cắt
// antimeridian. Trả về max × safety_factor.
// Lưu ý: đây là ước lượng thực nghiệm; test Pha 1 (phân loại Tri-State vs libh3) là
// kiểm chứng cuối cùng cho độ đủ của δ.
double estimate_delta_deg(int res, std::size_t n_cells = 20000, std::uint64_t seed = 1, double safety_factor = 2.0);

}  // namespace pip
