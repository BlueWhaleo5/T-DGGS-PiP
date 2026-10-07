#pragma once
// Baseline "slab không lưới" (Pha 5) — thay thế khả thi cho Simba (mã nguồn Simba không có sẵn), GHI RÕ LÀ XẤP XỈ SIMBA:
// chia trục x thành các phiến (slab) rộng bằng nhau, mỗi phiến lưu liên tục (SoA) MỌI cạnh có khoảng x giao phiến; truy vấn =
// chọn phiến theo px (O(1)) rồi quét toàn bộ cạnh của phiến bằng cùng kernel Stage 2 chính xác của Tri-State (scalar có bộ lọc
// hoặc AVX2). Khác Tri-State đúng một điều: KHÔNG có lưới DGGS, nên mỗi truy vấn quét cả cột đứng (K ≈ số cạnh cắt đường thẳng
// x = px) thay vì chỉ các cạnh trong một ô H3 nhỏ. Cùng ngữ nghĩa biên-là-inside, FPR = FNR = 0.
#include <cstddef>
#include <cstdint>

#include "pip/core/types.hpp"
#include "pip/index/flat_soa.hpp"
#include "pip/index/stage2_kernel.hpp"

namespace pip {

class SlabBaseline {
 public:
  // n_slabs = 0: tự chọn ~sqrt(số cạnh) (kẹp [16, 4096]) để cân bằng số phiến và độ nhân bản cạnh.
  SlabBaseline(const Polygon& poly, s2::SimdLevel level, std::size_t n_slabs = 0);

  bool contains(Point p) const;
  void contains_batch(const double* lon, const double* lat, std::size_t n, std::uint8_t* out) const;

  std::size_t bytes() const;
  std::size_t num_slabs() const { return nb_; }
  std::size_t num_items() const { return n_items_; }  // tổng số (phiến, cạnh) = cạnh nhân bản
  s2::SimdLevel level() const { return level_; }

 private:
  std::uint32_t bucket_of(double x) const {
    const double t = (x - xmin_) * inv_w_;
    return t <= 0.0 ? 0U : (t >= static_cast<double>(nb_ - 1) ? static_cast<std::uint32_t>(nb_ - 1) : static_cast<std::uint32_t>(t));
  }

  s2::SimdLevel level_;
  s2::ScanFn scan_;
  std::size_t nb_ = 1, n_items_ = 0;
  double xmin_ = 0.0, xmax_ = 0.0, inv_w_ = 0.0;
  AlignedArray<std::uint32_t> start_;  // nb_ + 1
  AlignedArray<double> x0_, y0_, x1_, y1_;
};

}  // namespace pip
