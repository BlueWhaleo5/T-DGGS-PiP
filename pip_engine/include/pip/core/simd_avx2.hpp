#pragma once
// Backend AVX2 + FMA (4 lane double) của lớp bọc SIMD. Chỉ include trong TU biên dịch với -mavx2 -mfma.
#include <immintrin.h>

#include <cstdint>

namespace pip::simd {

struct Avx2D {
  using Vec = __m256d;
  using Mask = __m256d;
  static constexpr int kLanes = 4;

  static Vec set1(double x) { return _mm256_set1_pd(x); }
  static Vec load(const double* p) { return _mm256_loadu_pd(p); }
  static void store(double* p, Vec v) { _mm256_storeu_pd(p, v); }

  static Vec add(Vec a, Vec b) { return _mm256_add_pd(a, b); }
  static Vec sub(Vec a, Vec b) { return _mm256_sub_pd(a, b); }
  static Vec mul(Vec a, Vec b) { return _mm256_mul_pd(a, b); }
  static Vec div(Vec a, Vec b) { return _mm256_div_pd(a, b); }
  static Vec sqrt(Vec a) { return _mm256_sqrt_pd(a); }
  static Vec fma(Vec a, Vec b, Vec c) { return _mm256_fmadd_pd(a, b, c); }    // a*b + c
  static Vec fnma(Vec a, Vec b, Vec c) { return _mm256_fnmadd_pd(a, b, c); }  // c - a*b
  static Vec round_nearest(Vec a) { return _mm256_round_pd(a, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC); }
  static Vec floor(Vec a) { return _mm256_floor_pd(a); }
  static Vec abs(Vec a) { return _mm256_andnot_pd(_mm256_set1_pd(-0.0), a); }
  static Vec neg(Vec a) { return _mm256_xor_pd(a, _mm256_set1_pd(-0.0)); }
  static Vec max(Vec a, Vec b) { return _mm256_max_pd(a, b); }
  static Vec min(Vec a, Vec b) { return _mm256_min_pd(a, b); }

  static Mask lt(Vec a, Vec b) { return _mm256_cmp_pd(a, b, _CMP_LT_OQ); }
  static Mask le(Vec a, Vec b) { return _mm256_cmp_pd(a, b, _CMP_LE_OQ); }
  static Mask gt(Vec a, Vec b) { return _mm256_cmp_pd(a, b, _CMP_GT_OQ); }
  static Mask ge(Vec a, Vec b) { return _mm256_cmp_pd(a, b, _CMP_GE_OQ); }
  static Mask eq(Vec a, Vec b) { return _mm256_cmp_pd(a, b, _CMP_EQ_OQ); }
  static Mask ne(Vec a, Vec b) { return _mm256_cmp_pd(a, b, _CMP_NEQ_UQ); }
  static Mask mand(Mask a, Mask b) { return _mm256_and_pd(a, b); }
  static Mask mor(Mask a, Mask b) { return _mm256_or_pd(a, b); }
  static Mask mnot(Mask a) { return _mm256_xor_pd(a, _mm256_castsi256_pd(_mm256_set1_epi64x(-1))); }
  static unsigned movemask(Mask m) { return static_cast<unsigned>(_mm256_movemask_pd(m)); }
  static Vec select(Mask m, Vec a, Vec b) { return _mm256_blendv_pd(b, a, m); }  // m ? a : b

  static Vec gather(const double* base, Vec idx) { return _mm256_i32gather_pd(base, _mm256_cvttpd_epi32(idx), 8); }
};

// 8 lane số nguyên 32 bit cho kernel chữ số H3 (cùng giao diện với ScalarI32 / Avx512I32).
struct Avx2I32 {
  using Vec = __m256i;
  using Table = __m256i;
  static constexpr int kLanes = 8;

  static Vec set1(std::int32_t x) { return _mm256_set1_epi32(x); }
  static Vec load(const void* p) { return _mm256_loadu_si256(static_cast<const __m256i*>(p)); }
  static void store(void* p, Vec v) { _mm256_storeu_si256(static_cast<__m256i*>(p), v); }
  static Vec add(Vec a, Vec b) { return _mm256_add_epi32(a, b); }
  static Vec sub(Vec a, Vec b) { return _mm256_sub_epi32(a, b); }
  static Vec or_(Vec a, Vec b) { return _mm256_or_si256(a, b); }
  static Vec shl(Vec a, int n) { return _mm256_sll_epi32(a, _mm_cvtsi32_si128(n)); }
  static Vec mul7(Vec a) { return _mm256_sub_epi32(_mm256_slli_epi32(a, 3), a); }
  static Table table(const std::int32_t* t) { return _mm256_loadu_si256(reinterpret_cast<const __m256i*>(t)); }
  // t[idx mod 8] (vpermd chỉ dùng 3 bit thấp của chỉ số).
  static Vec lookup(Table t, Vec idx) { return _mm256_permutevar8x32_epi32(t, idx); }
  // floor(y / 7), 0 <= y < 1.4e9: vpmuludq cho lane chẵn và lẻ, lấy nửa cao 32 bit của tích 64 bit.
  static Vec div7(Vec y) {
    const Vec m = _mm256_set1_epi32(613566757);
    const Vec even = _mm256_mul_epu32(y, m);
    const Vec odd = _mm256_mul_epu32(_mm256_srli_epi64(y, 32), m);
    return _mm256_blend_epi32(_mm256_srli_epi64(even, 32), odd, 0xAA);
  }
};

}  // namespace pip::simd
