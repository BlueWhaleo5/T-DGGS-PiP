// Kernel Stage 2 backend AVX2 (4 cạnh / vector). TU biên dịch với -mavx2 -mfma; chỉ gọi sau khi kiểm tra CPU.
#include "pip/core/simd_avx2.hpp"
#include "pip/index/stage2_kernel.hpp"

namespace pip::s2 {

bool scan_avx2(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px, double py,
               bool parity) {
  return scan_simd<simd::Avx2D>(X0, Y0, X1, Y1, n, px, py, parity);
}

bool scan_avx2_hybrid(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px, double py,
                      bool parity) {
  return scan_simd_hybrid<simd::Avx2D>(X0, Y0, X1, Y1, n, px, py, parity);
}

}  // namespace pip::s2
