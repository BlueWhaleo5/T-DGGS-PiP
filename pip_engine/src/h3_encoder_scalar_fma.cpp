// Kernel mã hóa H3 backend SCALAR + FMA phần cứng (1 lane). Đường cơ sở CÔNG BẰNG để đo tăng tốc scalar -> SIMD: cùng
// mã nguồn kernel với scalar/AVX2, std::fma biên dịch thành lệnh vfmadd (-mfma), nhưng cấm tự vector hóa
// (-fno-tree-vectorize -fno-tree-slp-vectorize) nên vẫn là vô hướng. Kết quả giống hệt từng bit với mọi backend (fma của
// libm và lệnh phần cứng đều là fma làm tròn đúng). Không chọn bởi Auto: chỉ dùng cho đo đạc/kiểm thử.
#include "pip/core/simd_scalar.hpp"
#include "pip/dggs/h3_digits_kernel.hpp"
#include "pip/dggs/h3_encoder_internal.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"

namespace pip::enc {

void kernel_scalar_fma(const KernelParams& P, const double* lon, const double* lat, std::size_t n, std::int32_t* face,
                       std::int32_t* I, std::int32_t* J, std::uint8_t* flags, double* dx, double* dy, double* de) {
  encode_kernel<simd::ScalarD>(P, lon, lat, n, face, I, J, flags, dx, dy, de);
}

void digits_scalar_fma(int res, const std::int32_t* a, const std::int32_t* b, std::size_t n, std::uint32_t* dlo,
                       std::uint32_t* dhi, std::int32_t* a0, std::int32_t* b0) {
  digits_kernel<simd::ScalarI32>(res, a, b, n, dlo, dhi, a0, b0);
}

void sincos_scalar_fma_raw(const double* x, double* s, double* c, std::size_t n) {
  for (std::size_t i = 0; i < n; ++i) {
    simd::ScalarD::Vec sv, cv;
    sincos_cw<simd::ScalarD>(simd::ScalarD::load(x + i), sv, cv);
    simd::ScalarD::store(s + i, sv);
    simd::ScalarD::store(c + i, cv);
  }
}

}  // namespace pip::enc
