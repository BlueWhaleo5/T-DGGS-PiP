#pragma once
// Lưới thô của Tri-State phân cấp (§17).
//
// Bảng khối (CellBlockTable) lưu trạng thái ô theo KHỐI 49 ô con của một ô res-2. Điểm p có ô mịn F; khối của F nằm trong vòng-1 của
// ô thô K(p) = ô res-2 gần nhất (hex Voronoi) của p trên lưới hex2d của mặt chứa p — tâm khối cách tâm ô mịn tối đa 1 + √7 đơn vị
// mịn, tâm ô mịn cách p tối đa 1/√3, bán kính phủ của lưới thô là 7/√3, còn khoảng cách giữa hai ô thô khác nhau là 7 hoặc ≥ 7√3:
//   |khối - K| ≤ (1 + √7) + 1/√3 + 7/√3 ≈ 8.3 < 7√3 ≈ 12.1  ⇒  khối ∈ {K} ∪ 6 láng giềng của K.
// Vậy ô thô K là
//   kOut   nếu cả 7 khối quanh nó đều VẮNG mặt trong bảng khối (không có ô Cin, ô biên, ô Fallback nào) ⇒ mọi điểm trong K là Cout;
//   kIn    nếu cả 7 khối đều ĐẦY (49 ô Cin)                                                             ⇒ mọi điểm trong K là Cin;
//   kMixed còn lại.
// Điểm có ô thô kOut / kIn được trả lời ngay từ (mặt, I, J) của ô thô — không cần chữ số H3, ô gốc, hay tra bảng khối — đúng bằng kết quả
// mà đường đầy đủ sẽ trả. Raster dựng một lần từ bảng khối: mỗi mặt một cửa sổ chữ nhật (CoarseView).
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "pip/dggs/h3_encoder.hpp"
#include "pip/index/cell_block_table.hpp"

namespace pip {

class CoarseRaster {
 public:
  struct Stats {
    std::size_t blocks = 0;     // số khối đã đặt vào raster (biểu diễn hợp lệ)
    std::size_t faces = 0;      // số mặt có cửa sổ
    std::size_t cells = 0;      // tổng số ô của các cửa sổ
    std::size_t n_in = 0, n_mixed = 0;  // số ô thô kIn / kMixed (phần còn lại là kOut)
    bool disabled = false;      // cửa sổ quá lớn (vượt max_cells): không dựng
  };
  static constexpr std::size_t kDefaultMaxCells = std::size_t{1} << 23;  // 8M ô = 2 MiB

  CoarseRaster() = default;
  // Dựng từ bảng khối của chỉ mục ở độ phân giải res (≥ 2). Rỗng nếu res < 2 hoặc tổng kích thước cửa sổ vượt max_cells.
  static CoarseRaster build(const CellBlockTable& blocks, int res, std::size_t max_cells = kDefaultMaxCells);

  bool empty() const { return wins_.empty(); }
  CoarseView view() const { return CoarseView{wins_.data(), bits_.data(), wtab_.data()}; }
  std::size_t bytes() const { return wins_.size() * sizeof(CoarseView::Win) + bits_.size() * sizeof(std::uint32_t) + wtab_.size() * sizeof(float); }
  const Stats& stats() const { return stats_; }

 private:
  std::vector<CoarseView::Win> wins_;    // [20] khi đã dựng, rỗng khi chưa / bị tắt
  std::vector<std::uint32_t> bits_;
  std::vector<float> wtab_;              // wins_ dạng float cho kernel vector: 6 hàng × 24 (CoarseView::wtab)
  Stats stats_;
};

}  // namespace pip
