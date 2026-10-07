// Kernel Stage 2 backend AVX-512 (8 cạnh / vector, mặt nạ k). TU biên dịch với -mavx512f/dq/bw/vl; chỉ gọi sau khi
// kiểm tra CPU. Máy dev (Zen 3) không chạy được: kiểm đúng bằng Intel SDE (scripts/run_sde_tests.sh).
#include "pip/core/simd_avx512.hpp"
#include "pip/index/stage2_kernel.hpp"

namespace pip::s2 {

bool scan_avx512(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px,
                 double py, bool parity) {
  return scan_simd<simd::Avx512D>(X0, Y0, X1, Y1, n, px, py, parity);
}

bool scan_avx512_hybrid(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px,
                        double py, bool parity) {
  return scan_simd_hybrid<simd::Avx512D>(X0, Y0, X1, Y1, n, px, py, parity);
}

}  // namespace pip::s2
