#pragma once
// Khai báo nội bộ của encoder H3: các hàm theo ISA (mỗi ISA một TU riêng với cờ biên dịch riêng) và phần hoàn tất ô.
// Không dành cho người dùng thư viện; kiểm thử dùng qua h3_encoder_testing.hpp.
#include <cstddef>
#include <cstdint>

#include "pip/dggs/h3_encoder_kernel.hpp"

namespace pip::enc {

// Kiểu FrontFn / DigitsFn khai báo trong h3_encoder.hpp. Lô vòng chữ số luôn được đệm lên bội của 16.
void kernel_scalar(const KernelParams&, const double*, const double*, std::size_t, std::int32_t*, std::int32_t*,
                   std::int32_t*, std::uint8_t*, double*, double*, double*);
void digits_scalar(int, const std::int32_t*, const std::int32_t*, std::size_t, std::uint32_t*, std::uint32_t*,
                   std::int32_t*, std::int32_t*);

void sincos_scalar_raw(const double* x, double* s, double* c, std::size_t n);
std::int64_t div7_mismatches_scalar(std::int64_t limit);

#if defined(PIP_HAVE_SCALAR_FMA_KERNEL)
// h3_encoder_scalar_fma.cpp (-mfma, cấm tự vector hóa)
void kernel_scalar_fma(const KernelParams&, const double*, const double*, std::size_t, std::int32_t*, std::int32_t*,
                       std::int32_t*, std::uint8_t*, double*, double*, double*);
void digits_scalar_fma(int, const std::int32_t*, const std::int32_t*, std::size_t, std::uint32_t*, std::uint32_t*,
                       std::int32_t*, std::int32_t*);
void sincos_scalar_fma_raw(const double* x, double* s, double* c, std::size_t n);
#endif

#if defined(PIP_HAVE_AVX2_KERNEL)
// h3_encoder_avx2.cpp (-mavx2 -mfma)
void kernel_avx2(const KernelParams&, const double*, const double*, std::size_t, std::int32_t*, std::int32_t*,
                 std::int32_t*, std::uint8_t*, double*, double*, double*);
void digits_avx2(int, const std::int32_t*, const std::int32_t*, std::size_t, std::uint32_t*, std::uint32_t*,
                 std::int32_t*, std::int32_t*);
void sincos_avx2_raw(const double* x, double* s, double* c, std::size_t n);
std::int64_t div7_mismatches_avx2(std::int64_t limit);
#endif

#if defined(PIP_HAVE_AVX512_KERNEL)
// h3_encoder_avx512.cpp (-mavx512f -mavx512dq -mavx512bw -mavx512vl)
void kernel_avx512(const KernelParams&, const double*, const double*, std::size_t, std::int32_t*, std::int32_t*,
                   std::int32_t*, std::uint8_t*, double*, double*, double*);
void digits_avx512(int, const std::int32_t*, const std::int32_t*, std::size_t, std::uint32_t*, std::uint32_t*,
                   std::int32_t*, std::int32_t*);
void sincos_avx512_raw(const double* x, double* s, double* c, std::size_t n);
std::int64_t div7_mismatches_avx512(std::int64_t limit);
#endif

// Hằng và bảng tra dùng chung cho cả lô trong phần hoàn tất ô (xem h3_encoder.cpp).
struct FinishCtx {
  explicit FinishCtx(int res);
  int res;
  int first_chunk;
  std::uint64_t fill;
  std::uint64_t header;  // chế độ + độ phân giải, chữ số = 7
  const void* base;      // BaseLut
  const void* rot;       // RotLut
};

// Phần vô hướng sau vòng chữ số: ô gốc + xoay. Trả 0 nếu đầu vào ngoài miền.
std::uint64_t finish_cell(const FinishCtx& ctx, int face, int a0, int b0, std::uint32_t lo, std::uint32_t hi);
std::uint64_t finish_cell(int face, int a0, int b0, std::uint32_t lo, std::uint32_t hi, int res);  // tiện cho test/đo

}  // namespace pip::enc
