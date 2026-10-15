// Kernel Stage 2 backend AVX2 (4 cạnh / vector). TU biên dịch với -mavx2 -mfma; chỉ gọi sau khi kiểm tra CPU.
#include <bit>

#include "pip/core/simd_avx2.hpp"
#include "pip/index/stage2_kernel.hpp"

namespace pip::s2 {

bool scan_avx2(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px, double py,
               bool parity) {
  return scan_simd<simd::Avx2D>(X0, Y0, X1, Y1, n, px, py, parity);
}

bool scan_avx2_hybrid(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px, double py,
                      bool parity) {
  return scan_simd_hybrid<simd::Avx2D>(X0, Y0, X1, Y1, n, px, py, parity);
}

// Bố cục Succinct (§21): 4 cạnh AoS [x0, y0, x1, y1] (mỗi cạnh một dòng 32 byte của bảng chung) chuyển vị thành 4 vector ax, ay, bx, by rồi
// chạy đúng phép tính của scan_simd (cùng phép IEEE, cùng so sánh có / không thứ tự). Phần dư (n chẵn nên còn 0 hoặc 2 cạnh) đi cùng đường
// với hai lane cuối là cạnh lính canh E[0] (không bao giờ x-active), nên không có nhánh riêng.
bool scan_ids_avx2(const double* E, const std::uint32_t* ids, std::uint32_t n, double px, double py, bool parity) {
  using V = simd::Avx2D;
  const __m256d vpx = V::set1(px), vpy = V::set1(py), vbound = V::set1(kCcwErrBoundA), vzero = V::set1(0.0);
  unsigned odd = 0;
  for (std::uint32_t j = 0; j < n; j += 4) {
    const bool tail = j + 4 > n;
    const double* e[4] = {E + 4 * static_cast<std::size_t>(ids[j]), E + 4 * static_cast<std::size_t>(ids[j + 1]),
                          tail ? E : E + 4 * static_cast<std::size_t>(ids[j + 2]), tail ? E : E + 4 * static_cast<std::size_t>(ids[j + 3])};
    const __m256d r0 = _mm256_load_pd(e[0]), r1 = _mm256_load_pd(e[1]), r2 = _mm256_load_pd(e[2]), r3 = _mm256_load_pd(e[3]);
    const __m256d t0 = _mm256_unpacklo_pd(r0, r1), t1 = _mm256_unpackhi_pd(r0, r1);  // (x0a x0b x1a x1b), (y0a y0b y1a y1b)
    const __m256d t2 = _mm256_unpacklo_pd(r2, r3), t3 = _mm256_unpackhi_pd(r2, r3);
    const __m256d ax = _mm256_permute2f128_pd(t0, t2, 0x20), bx = _mm256_permute2f128_pd(t0, t2, 0x31);
    const __m256d ay = _mm256_permute2f128_pd(t1, t3, 0x20), by = _mm256_permute2f128_pd(t1, t3, 0x31);
    const auto active = V::mand(V::ge(vpx, ax), V::le(vpx, bx));
    const __m256d dl = V::mul(V::sub(ax, vpx), V::sub(by, vpy));
    const __m256d dr = V::mul(V::sub(ay, vpy), V::sub(bx, vpx));
    const __m256d det = V::sub(dl, dr);
    const __m256d bound = V::mul(vbound, V::add(V::abs(dl), V::abs(dr)));
    const auto certain = V::gt(V::abs(det), bound);
    const auto below = V::mand(V::lt(det, vzero), V::mand(V::ne(ax, bx), V::lt(vpx, bx)));
    odd ^= V::movemask(V::mand(V::mand(active, certain), below));
    unsigned unsure = V::movemask(active) & ~V::movemask(certain) & 0xFU;
    while (unsure != 0) {  // hiếm (điểm suy biến): đường chính xác cho đúng cạnh đó
      const unsigned lane = static_cast<unsigned>(std::countr_zero(unsure));
      unsure &= unsure - 1;
      const double* q = e[lane];
      bool flip = false;
      if (edge_unsure_pts(q[0], q[1], q[2], q[3], px, py, &flip)) return true;
      odd ^= flip ? 1U : 0U;
    }
  }
  return parity ^ ((std::popcount(odd) & 1) != 0);
}

}  // namespace pip::s2
