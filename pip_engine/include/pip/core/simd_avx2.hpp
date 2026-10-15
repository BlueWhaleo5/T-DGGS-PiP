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
  // 4 lane double -> 4 int32 (cắt về 0, như static_cast); chỉ dùng cho giá trị nguyên trong tầm int32
  static void store_i32(std::int32_t* p, Vec v) { _mm_storeu_si128(reinterpret_cast<__m128i*>(p), _mm256_cvttpd_epi32(v)); }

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

// 8 lane float cho kernel lưới thô (§17): cùng giao diện với Avx2D (chỉ phần kernel thô dùng), thêm load_rad. Độ chính xác ~1e-7 là đủ vì lưới
// thô chỉ cần vị trí xấp xỉ (sai số cho phép vài đơn vị ô mịn); phần mã hóa chính xác vẫn dùng double.
struct Avx2F {
  using Vec = __m256;
  using Mask = __m256;
  static constexpr int kLanes = 8;

  static Vec set1(float x) { return _mm256_set1_ps(x); }
  // 8 double (độ) -> 8 float (radian): nhân trong double rồi mới đổi kiểu (sai số tuyệt đối ≤ 1.6 · 2^-24 rad).
  static Vec load_rad(const double* p) {
    const __m256d k = _mm256_set1_pd(3.14159265358979323846 / 180.0);
    const __m128 lo = _mm256_cvtpd_ps(_mm256_mul_pd(_mm256_loadu_pd(p), k));
    const __m128 hi = _mm256_cvtpd_ps(_mm256_mul_pd(_mm256_loadu_pd(p + 4), k));
    return _mm256_insertf128_ps(_mm256_castps128_ps256(lo), hi, 1);
  }
  static Vec load(const float* p) { return _mm256_loadu_ps(p); }
  static void store(float* p, Vec v) { _mm256_storeu_ps(p, v); }
  // Giá trị 2 bit (0..3) của ô idx trong mảng 16 ô / từ (ô i ở bit 2·(i mod 16) của từ i / 16); idx là số nguyên (< 2^24) lưu trong float.
  static Vec bits2(const std::uint32_t* bits, Vec idx) {
    const __m256i i = _mm256_cvttps_epi32(idx);
    const __m256i w = _mm256_i32gather_epi32(reinterpret_cast<const int*>(bits), _mm256_srli_epi32(i, 4), 4);
    const __m256i sh = _mm256_slli_epi32(_mm256_and_si256(i, _mm256_set1_epi32(15)), 1);
    return _mm256_cvtepi32_ps(_mm256_and_si256(_mm256_srlv_epi32(w, sh), _mm256_set1_epi32(3)));
  }
  // 8 float -> 8 int32 (cắt về 0); chỉ dùng cho giá trị nguyên trong tầm int32
  static void store_i32(std::int32_t* p, Vec v) { _mm256_storeu_si256(reinterpret_cast<__m256i*>(p), _mm256_cvttps_epi32(v)); }

  static Vec add(Vec a, Vec b) { return _mm256_add_ps(a, b); }
  static Vec sub(Vec a, Vec b) { return _mm256_sub_ps(a, b); }
  static Vec mul(Vec a, Vec b) { return _mm256_mul_ps(a, b); }
  static Vec div(Vec a, Vec b) { return _mm256_div_ps(a, b); }
  static Vec fma(Vec a, Vec b, Vec c) { return _mm256_fmadd_ps(a, b, c); }    // a*b + c
  static Vec fnma(Vec a, Vec b, Vec c) { return _mm256_fnmadd_ps(a, b, c); }  // c - a*b
  static Vec round_nearest(Vec a) { return _mm256_round_ps(a, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC); }
  static Vec floor(Vec a) { return _mm256_floor_ps(a); }
  static Vec abs(Vec a) { return _mm256_andnot_ps(_mm256_set1_ps(-0.0f), a); }
  static Vec neg(Vec a) { return _mm256_xor_ps(a, _mm256_set1_ps(-0.0f)); }
  static Vec max(Vec a, Vec b) { return _mm256_max_ps(a, b); }
  static Vec min(Vec a, Vec b) { return _mm256_min_ps(a, b); }

  static Mask lt(Vec a, Vec b) { return _mm256_cmp_ps(a, b, _CMP_LT_OQ); }
  static Mask le(Vec a, Vec b) { return _mm256_cmp_ps(a, b, _CMP_LE_OQ); }
  static Mask gt(Vec a, Vec b) { return _mm256_cmp_ps(a, b, _CMP_GT_OQ); }
  static Mask ge(Vec a, Vec b) { return _mm256_cmp_ps(a, b, _CMP_GE_OQ); }
  static Mask eq(Vec a, Vec b) { return _mm256_cmp_ps(a, b, _CMP_EQ_OQ); }
  static Mask mand(Mask a, Mask b) { return _mm256_and_ps(a, b); }
  static Mask mor(Mask a, Mask b) { return _mm256_or_ps(a, b); }
  static Mask mnot(Mask a) { return _mm256_xor_ps(a, _mm256_castsi256_ps(_mm256_set1_epi32(-1))); }
  static unsigned movemask(Mask m) { return static_cast<unsigned>(_mm256_movemask_ps(m)); }
  static Vec select(Mask m, Vec a, Vec b) { return _mm256_blendv_ps(b, a, m); }  // m ? a : b

  // Tra bảng theo chỉ số lane (0..23) bằng hoán vị thanh ghi thay cho gather (gather 8 lane tốn ~10 chu kỳ / lệnh trên Zen 3, ba hoán vị + hai blend
  // chỉ ~2 chu kỳ): hàng 24 float nạp thành ba vector, vpermps chọn trong từng vector theo 3 bit thấp, blend chọn vector theo chỉ số.
  struct Idx {
    __m256i i, m1, m2;  // chỉ số int32; lane có chỉ số > 7; lane có chỉ số > 15
  };
  static Idx make_idx(Vec index) {
    const __m256i i = _mm256_cvttps_epi32(index);
    return Idx{i, _mm256_cmpgt_epi32(i, _mm256_set1_epi32(7)), _mm256_cmpgt_epi32(i, _mm256_set1_epi32(15))};
  }
  static Vec lookup(const float* row, const Idx& x) {  // row có ≥ 24 float
    const Vec r0 = _mm256_permutevar8x32_ps(_mm256_loadu_ps(row), x.i);
    const Vec r1 = _mm256_permutevar8x32_ps(_mm256_loadu_ps(row + 8), x.i);
    const Vec r2 = _mm256_permutevar8x32_ps(_mm256_loadu_ps(row + 16), x.i);
    return _mm256_blendv_ps(_mm256_blendv_ps(r0, r1, _mm256_castsi256_ps(x.m1)), r2, _mm256_castsi256_ps(x.m2));
  }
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
