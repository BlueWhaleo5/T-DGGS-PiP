// Kernel mã hóa H3 backend SCALAR (1 lane): đường tham chiếu/dự phòng. TU này biên dịch với -fno-tree-vectorize
// -fno-tree-slp-vectorize (xem CMakeLists.txt) để "scalar" thật sự là vô hướng — nếu không, trình biên dịch có thể tự
// vector hóa vòng lặp theo điểm và làm sai lệch phép đo tăng tốc scalar -> SIMD. std::fma ở đây gọi hàm libm (không có
// -mfma); đường scalar với FMA phần cứng nằm ở h3_encoder_scalar_fma.cpp.
#include "pip/core/simd_scalar.hpp"
#include "pip/dggs/h3_digits_kernel.hpp"
#include "pip/dggs/h3_encoder_internal.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"

namespace pip::enc {

void kernel_scalar(const KernelParams& P, const double* lon, const double* lat, std::size_t n, std::int32_t* face,
                   std::int32_t* I, std::int32_t* J, std::uint8_t* flags, double* dx, double* dy, double* de) {
  encode_kernel<simd::ScalarD>(P, lon, lat, n, face, I, J, flags, dx, dy, de);
}

void digits_scalar(int res, const std::int32_t* a, const std::int32_t* b, std::size_t n, std::uint32_t* dlo,
                   std::uint32_t* dhi, std::int32_t* a0, std::int32_t* b0) {
  digits_kernel<simd::ScalarI32>(res, a, b, n, dlo, dhi, a0, b0);
}

void sincos_scalar_raw(const double* x, double* s, double* c, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    simd::ScalarD::Vec sv, cv;
    sincos_cw<simd::ScalarD>(simd::ScalarD::load(x + i), sv, cv);
    simd::ScalarD::store(s + i, sv);
    simd::ScalarD::store(c + i, cv);
  }
}

std::int64_t div7_mismatches_scalar(std::int64_t limit) { return div7_mismatches<simd::ScalarI32>(limit); }

}  // namespace pip::enc
