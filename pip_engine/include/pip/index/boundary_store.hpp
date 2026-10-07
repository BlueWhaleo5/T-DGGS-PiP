#pragma once
// Kho hình học phẳng "Compact" của mọi ô biên (Pha 3, cập nhật Pha 4): bản ghi cố định 64 byte cho từng ô + mảng SoA
// liên tục chứa cạnh (X0,Y0,X1,Y1) + mảng breakpoints, không con trỏ. Vị trí đoạn cạnh của ô thứ k lấy từ chỉ mục
// tô-pô "Eulerian bitstream" B (bitvector Rank/Select) — hoặc từ mảng CSR thuần để so sánh:
//
//     B = 1 0^{P_0}  1 0^{P_1}  ...  1 0^{P_{n-1}}  1       (P_k = số khe cạnh của ô k, sau đệm)
//     offset(k) = select1(B, k) - k = P_0 + ... + P_{k-1}
//
// Bài báo dùng năm mảng (X0, Y0, Xstart, Xend, M) với Xstart ≡ X0. Ở đây chỉ còn 4 mảng X0,Y0,X1,Y1: Y1 thay Xstart vì vị
// từ chính xác cần ĐÚNG tọa độ gốc của đầu mút phải, và mảng độ dốc M bị bỏ vì kernel Stage 2 dùng orient2d trên đầu
// mút (chính xác và rẻ hơn y_eval = m·(px − x0) + y0 — xem stage2_kernel.hpp). Mỗi cạnh = 4 double = 32 byte.
// Bố cục tối ưu tốc độ thay vì bộ nhớ: xem FastBoundaryStore.
#include <cstddef>
#include <cstdint>
#include <vector>

#include "pip/core/types.hpp"
#include "pip/dggs/query_types.hpp"
#include "pip/index/boundary_cell.hpp"
#include "pip/index/flat_soa.hpp"
#include "pip/index/stage2_kernel.hpp"
#include "pip/index/succinct_bitvec.hpp"

namespace pip {

// Bản ghi 64 byte (đúng một dòng cache) cho mỗi ô biên.
struct alignas(64) BoundaryRec {
  double xmin, ymin, xmax, ymax;  // hộp (đã nới δ)
  std::uint64_t m_in, m_out;      // mặt nạ Stage 1
  std::uint32_t n_edges;          // số cạnh thật (không tính đệm)
  std::uint32_t n_bp;             // số breakpoints
  std::uint8_t u0;                // parity các cạnh nằm trên hộp tại px = xmin
  std::uint8_t center_in;         // tâm ô trong đa giác (baseline Juhász)
  std::uint8_t reserved[6];
};
static_assert(sizeof(BoundaryRec) == 64, "BoundaryRec phải đúng một dòng cache");

class BoundaryStore {
 public:
  using Scheme = RunOffsets::Scheme;
  struct Options {
    Scheme scheme = Scheme::Succinct;  // Succinct: bitvector Rank/Select; Csr: mảng offset u32
    unsigned slot_pad = 1;             // đệm số khe cạnh của mỗi ô lên bội của slot_pad (8 = khối SIMD 64 byte)
    s2::SimdLevel simd = s2::SimdLevel::Auto;  // mức SIMD của kernel quét cạnh (ô > 2 cạnh)
    bool stage1 = true;                // dùng mặt nạ Stage 1 (tắt để làm ablation)
  };
  enum class Result : std::uint8_t { Out = 0, In = 1, BoxViolation = 2 };

  struct Memory {
    std::size_t recs = 0, edges = 0, breakpoints = 0, offsets = 0;  // byte
    std::size_t offsets_data = 0, offsets_directory = 0;            // chi tiết của `offsets` (bản Succinct)
    std::size_t cells = 0, slots = 0, real_edges = 0, bp_count = 0;
    std::size_t total() const { return recs + edges + breakpoints + offsets; }
  };

  BoundaryStore() = default;
  static BoundaryStore build(const std::vector<BoundaryCell>& cells, const Options& opt);
  static BoundaryStore build(const std::vector<BoundaryCell>& cells) { return build(cells, Options{}); }

  std::size_t size() const { return recs_.size(); }
  const Options& options() const { return opt_; }
  s2::SimdLevel simd_level() const { return level_; }  // mức đã giải quyết thực sự
  const BoundaryRec& rec(std::size_t k) const { return recs_[k]; }
  void prefetch(std::size_t k) const { __builtin_prefetch(&recs_[k], 0, 3); }

  std::size_t edge_offset(std::size_t k) const { return edge_off_.offset(k); }  // khe đầu tiên của ô k
  std::size_t edge_slots(std::size_t k) const { return edge_off_.offset(k + 1) - edge_off_.offset(k); }  // gồm đệm
  std::size_t bp_offset(std::size_t k) const { return bp_off_.offset(k); }

  // Truy cập trực tiếp SoA (kiểm thử, kernel SIMD).
  const double* x0() const { return x0_.data(); }
  const double* y0() const { return y0_.data(); }
  const double* x1() const { return x1_.data(); }
  const double* y1() const { return y1_.data(); }
  const double* breakpoints() const { return bp_.data(); }
  std::size_t total_slots() const { return slots_; }

  // Stage 1 (mặt nạ 8x8) rồi Stage 2 (hình học chính xác trong ô). p được kiểm tra nằm trong hộp:
  // ngoài hộp => BoxViolation (người gọi rơi về vị từ exact toàn đa giác).
  Result query(std::size_t k, Point p, QueryPath* path = nullptr) const {
    const BoundaryRec& r = recs_[k];
    if (!(p.x >= r.xmin && p.x <= r.xmax && p.y >= r.ymin && p.y <= r.ymax)) {
      if (path) *path = QueryPath::BoxViolation;
      return Result::BoxViolation;
    }
    if (opt_.stage1) {
      const double w = (r.xmax - r.xmin) / 8.0, h = (r.ymax - r.ymin) / 8.0;
      const int u = clamp7(static_cast<int>((p.x - r.xmin) / w));
      const int v = clamp7(static_cast<int>((p.y - r.ymin) / h));
      const std::uint64_t mask = std::uint64_t{1} << (v * 8 + u);
      if ((r.m_in & mask) != 0) {
        if (path) *path = QueryPath::Stage1In;
        return Result::In;
      }
      if ((r.m_out & mask) != 0) {
        if (path) *path = QueryPath::Stage1Out;
        return Result::Out;
      }
    }
    if (path) *path = QueryPath::Stage2;
    return stage2(k, p) ? Result::In : Result::Out;
  }

  // Hình học chính xác trong ô (không qua mặt nạ): tương đương BBoxEdgeSet::contains, trên bố cục phẳng.
  bool stage2(std::size_t k, Point p) const;

  Memory memory() const;

 private:
  static int clamp7(int v) { return v < 0 ? 0 : (v > 7 ? 7 : v); }

  Options opt_;
  s2::SimdLevel level_ = s2::SimdLevel::Scalar;
  s2::ScanFn scan_ = &s2::scan_filtered;
  std::vector<BoundaryRec> recs_;
  AlignedArray<double> x0_, y0_, x1_, y1_;
  AlignedArray<double> bp_;
  RunOffsets edge_off_, bp_off_;
  std::size_t slots_ = 0, real_edges_ = 0, bp_count_ = 0;
};

}  // namespace pip
