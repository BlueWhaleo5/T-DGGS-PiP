// Kernel mã hóa H3 backend AVX2 + FMA. TU này biên dịch với -mavx2 -mfma (xem CMakeLists.txt);
// hàm chỉ được gọi sau khi kiểm tra CPU lúc chạy (H3VecEncoder::avx2_available).
#include "pip/core/simd_avx2.hpp"
#include "pip/dggs/h3_coarse_kernel.hpp"
#include "pip/dggs/h3_digits_kernel.hpp"
#include "pip/dggs/h3_encoder_internal.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"

namespace pip::enc {

void kernel_avx2(const KernelParams& P, const double* lon, const double* lat, std::size_t n, std::int32_t* face,
                 std::int32_t* I, std::int32_t* J, std::uint8_t* flags, double* dx, double* dy, double* de) {
  encode_kernel<simd::Avx2D>(P, lon, lat, n, face, I, J, flags, dx, dy, de);
}

// Lưới thô (§17): 8 điểm / vector (float); dạng thô và dạng hợp nhất (tra luôn raster).
void coarse_raw_avx2(const CoarseParams& P, const CoarseView* cv, const double* lon, const double* lat, std::size_t n, const CoarseOut& o) {
  coarse_kernel<simd::Avx2F, false>(P, cv, lon, lat, n, o);
}
void coarse_fused_avx2(const CoarseParams& P, const CoarseView* cv, const double* lon, const double* lat, std::size_t n, const CoarseOut& o) {
  coarse_kernel<simd::Avx2F, true>(P, cv, lon, lat, n, o);
}

// Vòng chữ số: 8 điểm / vector (int32).
void digits_avx2(int res, const std::int32_t* a, const std::int32_t* b, std::size_t n, std::uint32_t* dlo,
                 std::uint32_t* dhi, std::int32_t* a0, std::int32_t* b0) {
  digits_kernel<simd::Avx2I32>(res, a, b, n, dlo, dhi, a0, b0);
}

std::int64_t div7_mismatches_avx2(std::int64_t limit) { return div7_mismatches<simd::Avx2I32>(limit); }

void sincos_avx2_raw(const double* x, double* s, double* c, std::size_t n) {
  for (std::size_t i = 0; i < n; i += 4) {
    __m256d sv, cv;
    sincos_cw<simd::Avx2D>(_mm256_loadu_pd(x + i), sv, cv);
    _mm256_storeu_pd(s + i, sv);
    _mm256_storeu_pd(c + i, cv);
  }
}

}  // namespace pip::enc
