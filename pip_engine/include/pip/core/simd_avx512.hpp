#pragma once
// Backend AVX-512 (F + DQ + BW + VL) của lớp bọc SIMD. Chỉ include trong TU biên dịch với
// -mavx512f -mavx512dq -mavx512bw -mavx512vl (xem CMakeLists.txt), và chỉ gọi sau khi kiểm tra CPU lúc chạy.
//
// Máy dev (Zen 3) KHÔNG có AVX-512: mã này được kiểm đúng bằng Intel SDE (scripts/run_sde_tests.sh), không đo
// hiệu năng. Giao diện giống Avx2D / Avx2I32 nên cùng một kernel template chạy ở mọi backend, và kết quả giống
// hệt từng bit (mọi phép toán là IEEE chính xác: +,-,*,/,sqrt,fma,làm tròn về chẵn gần nhất).
#include <immintrin.h>

#include <cstdint>

namespace pip::simd {

// 8 lane double. Mặt nạ so sánh là thanh ghi mask k (__mmask8), không phải vector.
struct Avx512D {
  using Vec = __m512d;
  using Mask = __mmask8;
  static constexpr int kLanes = 8;

  static Vec set1(double x) { return _mm512_set1_pd(x); }
  static Vec load(const double* p) { return _mm512_loadu_pd(p); }
  static void store(double* p, Vec v) { _mm512_storeu_pd(p, v); }
  // 8 lane double -> 8 int32 (cắt về 0, như static_cast); chỉ dùng cho giá trị nguyên trong tầm int32
  static void store_i32(std::int32_t* p, Vec v) { _mm256_storeu_si256(reinterpret_cast<__m256i*>(p), _mm512_cvttpd_epi32(v)); }

  static Vec add(Vec a, Vec b) { return _mm512_add_pd(a, b); }
  static Vec sub(Vec a, Vec b) { return _mm512_sub_pd(a, b); }
  static Vec mul(Vec a, Vec b) { return _mm512_mul_pd(a, b); }
  static Vec div(Vec a, Vec b) { return _mm512_div_pd(a, b); }
  static Vec sqrt(Vec a) { return _mm512_sqrt_pd(a); }
  static Vec fma(Vec a, Vec b, Vec c) { return _mm512_fmadd_pd(a, b, c); }    // a*b + c
  static Vec fnma(Vec a, Vec b, Vec c) { return _mm512_fnmadd_pd(a, b, c); }  // c - a*b
  static Vec round_nearest(Vec a) { return _mm512_roundscale_pd(a, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC); }
  static Vec floor(Vec a) { return _mm512_roundscale_pd(a, _MM_FROUND_TO_NEG_INF | _MM_FROUND_NO_EXC); }
  static Vec abs(Vec a) { return _mm512_abs_pd(a); }
  static Vec neg(Vec a) {
    return _mm512_castsi512_pd(_mm512_xor_si512(_mm512_castpd_si512(a), _mm512_set1_epi64(INT64_MIN)));
  }
  static Vec max(Vec a, Vec b) { return _mm512_max_pd(a, b); }
  static Vec min(Vec a, Vec b) { return _mm512_min_pd(a, b); }

  static Mask lt(Vec a, Vec b) { return _mm512_cmp_pd_mask(a, b, _CMP_LT_OQ); }
  static Mask le(Vec a, Vec b) { return _mm512_cmp_pd_mask(a, b, _CMP_LE_OQ); }
  static Mask gt(Vec a, Vec b) { return _mm512_cmp_pd_mask(a, b, _CMP_GT_OQ); }
  static Mask ge(Vec a, Vec b) { return _mm512_cmp_pd_mask(a, b, _CMP_GE_OQ); }
  static Mask eq(Vec a, Vec b) { return _mm512_cmp_pd_mask(a, b, _CMP_EQ_OQ); }
  static Mask ne(Vec a, Vec b) { return _mm512_cmp_pd_mask(a, b, _CMP_NEQ_UQ); }
  static Mask mand(Mask a, Mask b) { return static_cast<Mask>(a & b); }
  static Mask mor(Mask a, Mask b) { return static_cast<Mask>(a | b); }
  static Mask mnot(Mask a) { return static_cast<Mask>(~a); }
  static unsigned movemask(Mask m) { return static_cast<unsigned>(m); }
  static Vec select(Mask m, Vec a, Vec b) { return _mm512_mask_blend_pd(m, b, a); }  // m ? a : b

  static Vec gather(const double* base, Vec idx) { return _mm512_i32gather_pd(_mm512_cvttpd_epi32(idx), base, 8); }
};

// 16 lane số nguyên 32 bit cho kernel chữ số H3.
struct Avx512I32 {
  using Vec = __m512i;
  using Table = __m512i;
  static constexpr int kLanes = 16;

  static Vec set1(std::int32_t x) { return _mm512_set1_epi32(x); }
  static Vec load(const void* p) { return _mm512_loadu_si512(p); }
  static void store(void* p, Vec v) { _mm512_storeu_si512(p, v); }
  static Vec add(Vec a, Vec b) { return _mm512_add_epi32(a, b); }
  static Vec sub(Vec a, Vec b) { return _mm512_sub_epi32(a, b); }
  static Vec or_(Vec a, Vec b) { return _mm512_or_si512(a, b); }
  static Vec shl(Vec a, int n) { return _mm512_sll_epi32(a, _mm_cvtsi32_si128(n)); }
  static Vec mul7(Vec a) { return _mm512_sub_epi32(_mm512_slli_epi32(a, 3), a); }
  static Table table(const std::int32_t* t) { return _mm512_loadu_si512(t); }  // 16 phần tử
  static Vec lookup(Table t, Vec idx) { return _mm512_permutexvar_epi32(idx, t); }
  // floor(y / 7), 0 <= y < 1.4e9 (xem Avx2I32::div7).
  static Vec div7(Vec y) {
    const Vec m = _mm512_set1_epi32(613566757);
    const Vec even = _mm512_mul_epu32(y, m);
    const Vec odd = _mm512_mul_epu32(_mm512_srli_epi64(y, 32), m);
    return _mm512_mask_blend_epi32(0xAAAA, _mm512_srli_epi64(even, 32), odd);
  }
};

}  // namespace pip::simd
