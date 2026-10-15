#pragma once
// Backend "vô hướng" (1 lane) của lớp bọc SIMD. Cùng giao diện với simd_avx2.hpp để một kernel
// dạng template chạy được ở cả hai backend. Mọi phép toán là IEEE chính xác (+,-,*,/,sqrt,fma,
// round-to-nearest-even) nên kết quả giống HỆT từng bit với backend AVX2.
#include <bit>
#include <cmath>
#include <cstdint>
#if defined(__SSE2__)
#include <immintrin.h>  // SSE2 (và SSE4.1 / FMA khi TU biên dịch với cờ tương ứng)
#endif

namespace pip::simd {

// Mã dưới đây biên dịch KHÁC NHAU theo cờ của TU (có/không -mfma, -msse4.1): h3_encoder_scalar.cpp (fma qua libm) và
// h3_encoder_scalar_fma.cpp (lệnh vfmadd) cùng khởi tạo encode_kernel<ScalarD>. Nếu hai kiểu ScalarD trùng tên thì chúng cùng
// ký hiệu liên kết (ODR) và trình liên kết chỉ giữ MỘT bản cho cả hai backend — đã gây ra số đo sai (scalar_fma == scalar).
// Inline namespace theo cờ làm hai kiểu khác tên.
#if defined(__FMA__)
inline namespace isa_fma {
#else
inline namespace isa_base {
#endif

// 1 lane double, mô phỏng một vector SSE (lane thấp của __m128d): so sánh trả MẶT NẠ (all-ones / all-zeros) và phép chọn dùng
// and/andn/or ngay trong thanh ghi xmm — đúng cách backend AVX2 làm. Cách "ngây thơ" (`bool` + `?:`) bị trình biên dịch sinh
// thành NHÁNH (dự đoán sai liên tục trên dữ liệu ngẫu nhiên) hoặc chuyển qua thanh ghi đa dụng (chuỗi phụ thuộc dài xuyên 20
// mặt) và làm đường scalar chậm gấp ~10 lần mức cần thiết, tức làm phép đo tăng tốc scalar -> SIMD bị thổi phồng.
#if defined(__SSE2__)
struct ScalarD {
  using Vec = __m128d;   // chỉ dùng lane thấp
  using Mask = __m128d;  // lane thấp: 0xFFFF... hoặc 0
  static constexpr int kLanes = 1;

  static Vec set1(double x) { return _mm_set_sd(x); }
  static Vec load(const double* p) { return _mm_load_sd(p); }
  static void store(double* p, Vec v) { _mm_store_sd(p, v); }
  static void store_i32(std::int32_t* p, Vec v) { *p = _mm_cvttsd_si32(v); }

  static Vec add(Vec a, Vec b) { return _mm_add_sd(a, b); }
  static Vec sub(Vec a, Vec b) { return _mm_sub_sd(a, b); }
  static Vec mul(Vec a, Vec b) { return _mm_mul_sd(a, b); }
  static Vec div(Vec a, Vec b) { return _mm_div_sd(a, b); }
  static Vec sqrt(Vec a) { return _mm_sqrt_sd(a, a); }
#if defined(__FMA__)
  static Vec fma(Vec a, Vec b, Vec c) { return _mm_fmadd_sd(a, b, c); }    // a*b + c
  static Vec fnma(Vec a, Vec b, Vec c) { return _mm_fnmadd_sd(a, b, c); }  // c - a*b
#else
  static Vec fma(Vec a, Vec b, Vec c) { return _mm_set_sd(std::fma(d(a), d(b), d(c))); }
  static Vec fnma(Vec a, Vec b, Vec c) { return _mm_set_sd(std::fma(-d(a), d(b), d(c))); }
#endif
#if defined(__SSE4_1__)
  static Vec round_nearest(Vec a) { return _mm_round_sd(a, a, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC); }
  static Vec floor(Vec a) { return _mm_round_sd(a, a, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC); }
#else
  static Vec round_nearest(Vec a) { return _mm_set_sd(std::nearbyint(d(a))); }  // ties-to-even
  static Vec floor(Vec a) { return _mm_set_sd(std::floor(d(a))); }
#endif
  static Vec abs(Vec a) { return _mm_andnot_pd(_mm_set_sd(-0.0), a); }
  static Vec neg(Vec a) { return _mm_xor_pd(a, _mm_set_sd(-0.0)); }
  // maxsd/minsd: trả toán hạng thứ hai nếu so sánh sai / có NaN (cùng ngữ nghĩa với maxpd/minpd)
  static Vec max(Vec a, Vec b) { return _mm_max_sd(a, b); }
  static Vec min(Vec a, Vec b) { return _mm_min_sd(a, b); }

  static Mask lt(Vec a, Vec b) { return _mm_cmplt_sd(a, b); }
  static Mask le(Vec a, Vec b) { return _mm_cmple_sd(a, b); }
  static Mask gt(Vec a, Vec b) { return _mm_cmpgt_sd(a, b); }
  static Mask ge(Vec a, Vec b) { return _mm_cmpge_sd(a, b); }
  static Mask eq(Vec a, Vec b) { return _mm_cmpeq_sd(a, b); }
  static Mask ne(Vec a, Vec b) { return _mm_cmpneq_sd(a, b); }  // không bằng hoặc không có thứ tự (như _CMP_NEQ_UQ)
  static Mask mand(Mask a, Mask b) { return _mm_and_pd(a, b); }
  static Mask mor(Mask a, Mask b) { return _mm_or_pd(a, b); }
  static Mask mnot(Mask a) { return _mm_xor_pd(a, _mm_castsi128_pd(_mm_set1_epi32(-1))); }
  static unsigned movemask(Mask m) { return static_cast<unsigned>(_mm_movemask_pd(m)) & 1U; }
  static Vec select(Mask m, Vec a, Vec b) { return _mm_or_pd(_mm_and_pd(m, a), _mm_andnot_pd(m, b)); }  // m ? a : b

  // base[(int)idx] với idx là số nguyên lưu trong double.
  static Vec gather(const double* base, Vec idx) { return _mm_load_sd(base + _mm_cvttsd_si32(idx)); }

 private:
  static double d(Vec v) { return _mm_cvtsd_f64(v); }
};
#else
// Dự phòng cho CPU không phải x86: 1 lane double thuần C++ (chỉ cần đúng; hiệu năng không phải mục tiêu ở đây).
struct ScalarD {
  using Vec = double;
  using Mask = bool;
  static constexpr int kLanes = 1;

  static Vec set1(double x) { return x; }
  static Vec load(const double* p) { return *p; }
  static void store(double* p, Vec v) { *p = v; }
  static void store_i32(std::int32_t* p, Vec v) { *p = static_cast<std::int32_t>(v); }
  static Vec add(Vec a, Vec b) { return a + b; }
  static Vec sub(Vec a, Vec b) { return a - b; }
  static Vec mul(Vec a, Vec b) { return a * b; }
  static Vec div(Vec a, Vec b) { return a / b; }
  static Vec sqrt(Vec a) { return std::sqrt(a); }
  static Vec fma(Vec a, Vec b, Vec c) { return std::fma(a, b, c); }
  static Vec fnma(Vec a, Vec b, Vec c) { return std::fma(-a, b, c); }
  static Vec round_nearest(Vec a) { return std::nearbyint(a); }
  static Vec floor(Vec a) { return std::floor(a); }
  static Vec abs(Vec a) { return std::fabs(a); }
  static Vec neg(Vec a) { return -a; }
  static Vec max(Vec a, Vec b) { return a > b ? a : b; }
  static Vec min(Vec a, Vec b) { return a < b ? a : b; }
  static Mask lt(Vec a, Vec b) { return a < b; }
  static Mask le(Vec a, Vec b) { return a <= b; }
  static Mask gt(Vec a, Vec b) { return a > b; }
  static Mask ge(Vec a, Vec b) { return a >= b; }
  static Mask eq(Vec a, Vec b) { return a == b; }
  static Mask ne(Vec a, Vec b) { return a != b; }
  static Mask mand(Mask a, Mask b) { return a && b; }
  static Mask mor(Mask a, Mask b) { return a || b; }
  static Mask mnot(Mask a) { return !a; }
  static unsigned movemask(Mask m) { return m ? 1U : 0U; }
  static Vec select(Mask m, Vec a, Vec b) { return m ? a : b; }
  static Vec gather(const double* base, Vec idx) { return base[static_cast<int>(idx)]; }
};
#endif

// Lane số nguyên 32 bit (1 lane) cho kernel chữ số H3. Dùng số không dấu để cộng/trừ/dịch bit không gây UB khi
// tràn (đầu vào ngoài miền được lọc ở nơi gọi; kernel chỉ cần đúng trong miền hợp lệ).
struct ScalarI32 {
  using Vec = std::uint32_t;
  using Table = const std::int32_t*;
  static constexpr int kLanes = 1;

  static Vec set1(std::int32_t x) { return static_cast<Vec>(x); }
  static Vec load(const void* p) { return *static_cast<const std::uint32_t*>(p); }
  static void store(void* p, Vec v) { *static_cast<std::uint32_t*>(p) = v; }
  static Vec add(Vec a, Vec b) { return a + b; }
  static Vec sub(Vec a, Vec b) { return a - b; }
  static Vec or_(Vec a, Vec b) { return a | b; }
  static Vec shl(Vec a, int n) { return a << n; }
  static Vec mul7(Vec a) { return (a << 3) - a; }
  static Table table(const std::int32_t* t) { return t; }
  // t[idx mod 8]: chỉ số hợp lệ luôn trong [0, 6]; mặt nạ để lane rác không đọc ngoài bảng.
  static Vec lookup(Table t, Vec idx) { return static_cast<Vec>(t[idx & 7U]); }
  // floor(y / 7) với 0 <= y < 1.4e9: nhân với ceil(2^32/7) rồi lấy nửa cao (chính xác vì 7·M = 2^32 + 3).
  static Vec div7(Vec y) { return static_cast<Vec>((static_cast<std::uint64_t>(y) * 613566757ULL) >> 32); }
};

}  // inline namespace isa_*

}  // namespace pip::simd
