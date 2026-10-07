// Kernel mã hóa H3 backend AVX-512 (F, DQ, BW, VL). TU này biên dịch với -mavx512f -mavx512dq -mavx512bw
// -mavx512vl (xem CMakeLists.txt); hàm chỉ được gọi sau khi kiểm tra CPU lúc chạy (H3VecEncoder::avx512_available).
//
// Máy dev (AMD Zen 3) không có AVX-512, nên TU này chỉ được KIỂM ĐÚNG (không đo hiệu năng) bằng Intel SDE:
// scripts/run_sde_tests.sh. Cùng mã nguồn kernel template với scalar/AVX2 => kết quả giống hệt từng bit.
#include "pip/core/simd_avx512.hpp"
#include "pip/dggs/h3_digits_kernel.hpp"
#include "pip/dggs/h3_encoder_internal.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"

namespace pip::enc {

// Front end: 8 điểm / vector (double).
void kernel_avx512(const KernelParams& P, const double* lon, const double* lat, std::size_t n, std::int32_t* face,
                   std::int32_t* I, std::int32_t* J, std::uint8_t* flags, double* dx, double* dy, double* de) {
  encode_kernel<simd::Avx512D>(P, lon, lat, n, face, I, J, flags, dx, dy, de);
}

// Vòng chữ số: 16 điểm / vector (int32).
void digits_avx512(int res, const std::int32_t* a, const std::int32_t* b, std::size_t n, std::uint32_t* dlo,
                   std::uint32_t* dhi, std::int32_t* a0, std::int32_t* b0) {
  digits_kernel<simd::Avx512I32>(res, a, b, n, dlo, dhi, a0, b0);
}

std::int64_t div7_mismatches_avx512(std::int64_t limit) { return div7_mismatches<simd::Avx512I32>(limit); }

void sincos_avx512_raw(const double* x, double* s, double* c, std::size_t n) {
  for (std::size_t i = 0; i < n; i += 8) {
    __m512d sv, cv;
    sincos_cw<simd::Avx512D>(_mm512_loadu_pd(x + i), sv, cv);
    _mm512_storeu_pd(s + i, sv);
    _mm512_storeu_pd(c + i, cv);
  }
}

}  // namespace pip::enc
