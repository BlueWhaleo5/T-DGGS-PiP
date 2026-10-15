#pragma once
// Loang vùng Cin theo KHỐI (§16.5): thay cho loang từng ô bằng gridDisk (~375 ns / ô Cin, 22–55% thời gian dựng của đa giác lớn).
//
// Khối = 49 ô con (res) của một tổ tiên ở res−2 (CellBlockCodec). Hai sự kiện được kiểm CHO TOÀN CẦU (res 4 và 5, mọi ô, mọi cặp ô kề;
// tests/test_interior_flood.cpp):
//   (1) hai ô kề nhau thuộc hai khối khác nhau thì tổ tiên của chúng cách nhau đúng 1 vòng lưới;
//   (2) quan hệ kề giữa các ô con TRONG một khối giống hệt nhau với mọi tổ tiên lục giác (một mẫu duy nhất).
// Trạng thái của ô không đặc biệt (không phải ô biên / Fallback) được suy ra như loang cũ: hai ô không đặc biệt kề nhau cùng trạng thái
// (rasterization bảo toàn: ô không đặc biệt không chạm cạnh nào), nên mỗi thành phần liên thông chỉ cần MỘT phép PiP chính xác ở tâm:
//   - khối có ô đặc biệt («lẫn»): các ô không đặc biệt của khối chia thành thành phần liên thông trong khối (bảng kề nội khối), mỗi
//     thành phần một PiP;
//   - khối không có ô đặc biệt («thuần»): toàn bộ 49 ô liên thông, một PiP cho cả khối; khối thuần ở trong được tìm bằng BFS trên các
//     khối thuần kề nhau (tổ tiên cách 1 vòng), xuất phát từ các khối thuần kề một khối lẫn. Mọi thành phần Cin đều chạm ô đặc biệt nên
//     BFS này đầy đủ; BFS không đi qua khối ngoài (chuỗi ô trong chỉ đi qua khối trong hoặc khối lẫn).
// Khối có tổ tiên là ngũ giác (12 khối) xử lý từng ô (cellToChildren), vì tập ô con và quan hệ kề khác.
// Kết quả GIỐNG HỆT loang từng ô (test so sánh tập Cin trên nhiều đa giác / res). Yêu cầu res >= 2.
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "pip/core/accelerated_pip.hpp"
#include "pip/index/cell_block_table.hpp"
#include "pip/index/cell_hash.hpp"

namespace pip {

// Cách loang vùng Cin lúc dựng chỉ mục: Blocks (mặc định, res >= 2) hoặc Cells (loang từng ô như §1–§15, bản tham chiếu).
enum class FloodMode : std::uint8_t { Blocks, Cells };

struct FloodInput {
  const AcceleratedPip& pip;
  const CellBlockCodec& codec;
  int res;                                  // >= 2
  const std::vector<CellId>& boundary_ids;  // ô biên (đã sắp xếp)
  const CellHash& boundary_set;             // cùng tập, để tra nhanh
  const CellHash& fallback_set;             // ô Fallback (cắt antimeridian / cực)
  unsigned threads = 1;                     // §18: số luồng (0 = mọi luồng phần cứng); kết quả không phụ thuộc
};

// Ghi bit Cin vào T (get_or_insert theo khóa khối); trả về số ô Cin.
std::size_t flood_interior_blocks(const FloodInput& in, CellBlockTable& T);

// Bảng kề nội khối cho res (chỉ để kiểm thử): adj[j] = mặt nạ 49 bit các ô con kề ô con j, lấy từ một tổ tiên lục giác mẫu.
std::array<std::uint64_t, 49> block_adjacency(int res);

}  // namespace pip
