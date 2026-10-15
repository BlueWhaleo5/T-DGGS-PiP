#pragma once
// Kernel Stage 2 (hình học chính xác trong ô) trên SoA, SIMD theo CẠNH (Pha 4).
//
// Bài toán: cho điểm p ∈ hộp của ô và K cạnh (x0 ≤ x1, lưu nguyên tọa độ gốc) của ô, trả về
//     on_edge(p)  ?  true  :  parity0 XOR (số cạnh e thỏa  x0 ≤ px < x1,  x0 ≠ x1,  p nằm DƯỚI đường thẳng e) mod 2
// với on_edge = p nằm trên một cạnh (đóng, kiểm bằng orient2d = 0 và p.y trong [min y, max y]).
// Giống từng chữ `BoundaryStore::stage2` của Pha 3 (vòng lặp vô hướng với orient2d chính xác của Shewchuk).
//
// Đường SIMD (mỗi lane một cạnh), KHÔNG dùng y_eval = m·(px − x0) + y0 như bài báo mà dùng chính vị từ định hướng:
//   detleft = (ax − px)(by − py),  detright = (ay − py)(bx − px),  det = detleft − detright
//   chắc chắn về dấu nếu |det| > A·(|detleft| + |detright|),  A = (3 + 16ε)ε,  ε = 2^-53    (bộ lọc tĩnh Shewchuk)
// Lane chắc chắn xử lý hoàn toàn bằng SIMD; lane không chắc chắn (điểm gần như nằm trên đường thẳng cạnh — hiếm)
// gọi đường chính xác vô hướng `orient_unsure` cho đúng cạnh đó. Vì mọi phép nhân/trừ là IEEE riêng lẻ (không FMA, build với
// -ffp-contract=off) nên bộ lọc cho CÙNG quyết định với bộ lọc của orient2d vô hướng, và kết quả luôn bằng ground
// truth, kể cả điểm sát cạnh, cạnh đứng, cạnh ngang. Hệ quả: không cần mảng độ dốc M của bài báo (bỏ 20% bộ nhớ cạnh).
//
// Lane «không chắc» KHÔNG phải điểm gần cạnh nói chung: bộ lọc là tương đối (|det| so với |detleft| + |detright|, tính trên hiệu
// tọa độ so với p) nên điểm lệch cạnh 1e-9 độ vẫn chắc chắn. Thực đo (tools/fallback_probe, khối lượng bám biên của E3): lane
// không chắc chỉ đến từ điểm SUY BIẾN — p trùng đỉnh (đúng 2 cạnh/điểm), p nằm đúng trên cạnh ngang/đứng — nơi det = 0 thật và không
// bộ lọc nào quyết được. Vì vậy đường chính xác phải rẻ ở chính các ca đó (xem orient2d_adaptive, ExactFallback).
//
// Đọc quá cuối mảng: lane cuối có thể tải tới L-1 phần tử sau cạnh cuối (bị che bằng mặt nạ `n`); người gọi phải
// đảm bảo 4 mảng có ít nhất kSimdSlack phần tử đệm sau phần tử hợp lệ cuối cùng.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#if defined(__SSE2__)
#include <emmintrin.h>
#endif

#include "pip/core/exact_predicates.hpp"
#include "pip/core/types.hpp"

namespace pip::s2 {

inline constexpr std::size_t kSimdSlack = 8;  // số double đệm cuối mỗi mảng SoA (đủ cho vector 8 lane)

inline constexpr double kEpsU = 1.1102230246251565e-16;  // 2^-53
inline constexpr double kCcwErrBoundA = (3.0 + 16.0 * kEpsU) * kEpsU;

enum class SimdLevel : std::uint8_t { Auto, Scalar, Avx2, Avx512 };

// Đường chính xác cho lane «không chắc» (bộ lọc tĩnh không quyết được). Hai cài đặt cho CÙNG một dấu chính xác, chỉ khác tốc độ:
//   Adaptive  (mặc định): orient2d_adaptive — ca hiệu tọa độ bằng 0 (p trùng đỉnh, cạnh ngang/đứng qua p) chỉ cần dấu, ca hiệu chính
//             xác dùng hai tích không sai số; khai triển đầy đủ chỉ còn cho ca hiếm (ô vắt qua kinh tuyến gốc / xích đạo).
//   Expansion (như Pha 0–6, giữ để đo ablation): orient2d — bộ lọc lặp lại rồi khai triển đầy đủ 6 tích (~75 ns khi p trùng đỉnh).
// Công tắc TOÀN CỤC của tiến trình (nguyên tử, đọc ở đường hiếm): chỉ dùng để đo A/B trong cùng phiên; không đổi kết quả.
// Áp cho mọi phương pháp chính xác đi qua lớp này (Tri-State Fast/Compact, slab, R-tree) nên so sánh giữa chúng vẫn công bằng; ground
// truth (AcceleratedPip, point_in_polygon_exact) và tham chiếu scan_scalar luôn dùng orient2d.
enum class ExactFallback : std::uint8_t { Adaptive, Expansion };
void set_exact_fallback(ExactFallback mode);
ExactFallback exact_fallback();
const char* name(ExactFallback mode);
int orient_unsure(Point a, Point b, Point c);  // theo chế độ hiện hành (định nghĩa ở stage2_kernel.cpp, TU thường)

// Các hàm dùng chung giữa TU thường và TU biên dịch với -mavx2/-mavx512 được đặt `static inline` (liên kết nội bộ): nếu là
// `inline` thường, bản không được inline trong TU AVX2 là COMDAT yếu và trình liên kết có thể chọn NÓ cho cả người gọi ở TU thường
// (rồi sập "illegal instruction" trên CPU không có AVX2). Mỗi TU có bản riêng với đúng cờ của nó.
//
// Áp dấu định hướng o của p so với cạnh (x0 ≤ x1, px ∈ [x0, x1]). Cập nhật *parity; trả true nếu p nằm trên cạnh.
static inline bool edge_apply(int o, double ax, double ay, double bx, double by, double px, double py, bool* parity) {
  if (o == 0 && py >= std::min(ay, by) && py <= std::max(ay, by)) return true;  // nằm trên cạnh
  if (o < 0 && ax != bx && px < bx) *parity = !*parity;                          // nửa mở [x0, x1)
  return false;
}

// Một cạnh (x0 ≤ x1), kiểm vô hướng CHÍNH XÁC bằng orient2d của Shewchuk (tham chiếu). Cập nhật *parity; trả true nếu p nằm trên cạnh.
static inline bool edge_exact_pts(double ax, double ay, double bx, double by, double px, double py, bool* parity) {
  if (px < ax || px > bx) return false;  // ngoài khoảng x đóng: không thể trên cạnh, không thể cắt tia
  return edge_apply(orient2d({ax, ay}, {bx, by}, {px, py}), ax, ay, bx, by, px, py, parity);
}

// Như edge_exact_pts nhưng cho cạnh mà bộ lọc tĩnh đã KHÔNG quyết được: đi qua đường chính xác hiện hành (orient_unsure).
static inline bool edge_unsure_pts(double ax, double ay, double bx, double by, double px, double py, bool* parity) {
  if (px < ax || px > bx) return false;
  return edge_apply(orient_unsure({ax, ay}, {bx, by}, {px, py}), ax, ay, bx, by, px, py, parity);
}

// Như trên nhưng thử bộ lọc tĩnh nội tuyến trước (không gọi hàm): chỉ khi |det| ≤ cận mới gọi đường chính xác.
// Cùng quyết định với edge_exact_pts trên mọi đầu vào (bộ lọc chính là bước đầu của orient2d).
static inline bool edge_filtered(double ax, double ay, double bx, double by, double px, double py, bool* parity) {
  if (px < ax || px > bx) return false;
  const double dl = (ax - px) * (by - py), dr = (ay - py) * (bx - px);
  const double det = dl - dr;
  if (std::fabs(det) > kCcwErrBoundA * (std::fabs(dl) + std::fabs(dr))) {  // dấu chắc chắn, det ≠ 0 => không nằm trên cạnh
    if (det < 0.0 && ax != bx && px < bx) *parity = !*parity;
    return false;
  }
  return edge_unsure_pts(ax, ay, bx, by, px, py, parity);
}

// Một cạnh, KHÔNG RẼ NHÁNH (dùng cho cạnh nhúng, nơi dự đoán nhánh sai tốn hơn chính phép tính). Trả mặt nạ bit:
//   bit 0 = cạnh đảo parity (p chắc chắn dưới đường thẳng, trong [x0, x1), cạnh không đứng)
//   bit 1 = KHÔNG CHẮC CHẮN (p x-active nhưng |det| <= cận lọc): người gọi phải tính lại bằng đường chính xác.
// Cạnh "lính canh" (x0 = +inf, x1 = -inf) luôn cho 0 (không bao giờ x-active với px hữu hạn).
static inline unsigned edge_flags(const double* e, double px, double py) {
  const double ax = e[0], ay = e[1], bx = e[2], by = e[3];
  const bool active = (px >= ax) & (px <= bx);
  const double dl = (ax - px) * (by - py), dr = (ay - py) * (bx - px);
  const double det = dl - dr;
  const bool certain = std::fabs(det) > kCcwErrBoundA * (std::fabs(dl) + std::fabs(dr));
  const bool toggle = active & certain & (det < 0.0) & (ax != bx) & (px < bx);
  const bool unsure = active & !certain;
  return static_cast<unsigned>(toggle) | (static_cast<unsigned>(unsure) << 1U);
}

// Hai cạnh nhúng liền nhau e[0..3], e[4..7] cùng lúc (hướng 2a, §12.4): bit 0 = parity của hai bit đảo, bit 1 = có cạnh KHÔNG CHẮC.
// Bằng hệt (edge_flags(e) ^ edge_flags(e + 4)) & 1 và ((edge_flags(e) | edge_flags(e + 4)) & 2): mỗi lane SSE2 chạy đúng dãy phép IEEE
// của edge_flags (trừ, nhân, |·|, cộng, nhân, so sánh có thứ tự; != là so sánh không thứ tự như toán tử C++), nên cho cùng quyết định
// trên mọi đầu vào, kể cả cạnh lính canh (lane không x-active luôn cho 0 bất kể NaN). Chừng 25 lệnh thay ~80 lệnh của hai lần
// edge_flags vô hướng (phép AND giữa các bool bị dịch thành chuỗi setcc). e phải căn 16 byte (vùng cạnh nhúng của bản ghi căn 64).
// edge_flags2p: cùng phép tính cho hai cạnh [x0, y0, x1, y1] ở hai địa chỉ rời nhau (bảng cạnh dùng chung của bố cục Succinct, §21);
// mỗi con trỏ căn 16 byte.
static inline unsigned edge_flags2p(const double* e, const double* f, double px, double py) {
#if defined(__SSE2__)
  const __m128d a0 = _mm_load_pd(e), a1 = _mm_load_pd(e + 2), b0 = _mm_load_pd(f), b1 = _mm_load_pd(f + 2);
  const __m128d ax = _mm_unpacklo_pd(a0, b0), ay = _mm_unpackhi_pd(a0, b0);  // (x0, x0'), (y0, y0')
  const __m128d bx = _mm_unpacklo_pd(a1, b1), by = _mm_unpackhi_pd(a1, b1);  // (x1, x1'), (y1, y1')
  const __m128d vpx = _mm_set1_pd(px), vpy = _mm_set1_pd(py);
  const __m128d absm = _mm_castsi128_pd(_mm_set1_epi64x(0x7fffffffffffffffLL));
  const __m128d active = _mm_and_pd(_mm_cmpge_pd(vpx, ax), _mm_cmple_pd(vpx, bx));
  const __m128d dl = _mm_mul_pd(_mm_sub_pd(ax, vpx), _mm_sub_pd(by, vpy));
  const __m128d dr = _mm_mul_pd(_mm_sub_pd(ay, vpy), _mm_sub_pd(bx, vpx));
  const __m128d det = _mm_sub_pd(dl, dr);
  const __m128d bound = _mm_mul_pd(_mm_set1_pd(kCcwErrBoundA), _mm_add_pd(_mm_and_pd(dl, absm), _mm_and_pd(dr, absm)));
  const __m128d certain = _mm_cmpgt_pd(_mm_and_pd(det, absm), bound);
  const __m128d below = _mm_and_pd(_mm_and_pd(_mm_cmplt_pd(det, _mm_setzero_pd()), _mm_cmpneq_pd(ax, bx)), _mm_cmplt_pd(vpx, bx));
  const unsigned t = static_cast<unsigned>(_mm_movemask_pd(_mm_and_pd(_mm_and_pd(active, certain), below)));
  const unsigned u = static_cast<unsigned>(_mm_movemask_pd(_mm_andnot_pd(certain, active)));
  return ((t ^ (t >> 1U)) & 1U) | (u != 0 ? 2U : 0U);
#else
  const unsigned a = edge_flags(e, px, py), b = edge_flags(f, px, py);
  return ((a ^ b) & 1U) | ((a | b) & 2U);
#endif
}
static inline unsigned edge_flags2(const double* e, double px, double py) { return edge_flags2p(e, e + 4, px, py); }

// Cạnh thứ j của SoA, kiểm vô hướng chính xác (tham chiếu orient2d / đường cho lane không chắc).
static inline bool edge_exact(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t j, double px,
                       double py, bool* parity) {
  return edge_exact_pts(X0[j], Y0[j], X1[j], Y1[j], px, py, parity);
}
static inline bool edge_unsure(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t j, double px,
                               double py, bool* parity) {
  return edge_unsure_pts(X0[j], Y0[j], X1[j], Y1[j], px, py, parity);
}

// Tham chiếu vô hướng kiểu Pha 3: gọi orient2d chính xác cho MỌI cạnh x-active (đúng ngữ nghĩa, chậm). Dùng làm chuẩn trong
// test và làm đường cơ sở "Pha 3" trong benchmark.
static inline bool scan_scalar(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px,
                               double py, bool parity) {
  for (std::size_t i = 0; i < n; ++i)
    if (edge_exact(X0, Y0, X1, Y1, i, px, py, &parity)) return true;
  return parity;
}

// Đường vô hướng cho sản xuất (SimdLevel::Scalar): cùng quyết định với scan_scalar nhưng thử bộ lọc tĩnh nội tuyến trước và chỉ
// gọi orient2d chính xác khi không chắc chắn. Là đường cơ sở CÔNG BẰNG cho phép đo tăng tốc scalar -> SIMD.
static inline bool scan_filtered(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px,
                                 double py, bool parity) {
  for (std::size_t i = 0; i < n; ++i)
    if (edge_filtered(X0[i], Y0[i], X1[i], Y1[i], px, py, &parity)) return true;
  return parity;
}

// V: lane double (ScalarD / Avx2D / Avx512D).
template <class V>
inline bool scan_simd(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px,
                      double py, bool parity) {
  using Vec = typename V::Vec;
  constexpr unsigned L = static_cast<unsigned>(V::kLanes);
  constexpr unsigned kAllLanes = (1U << L) - 1U;
  const Vec vpx = V::set1(px), vpy = V::set1(py), vbound = V::set1(kCcwErrBoundA), vzero = V::set1(0.0);
  alignas(64) static constexpr double kIota[8] = {0, 1, 2, 3, 4, 5, 6, 7};
  const Vec iota = V::load(kIota);
  unsigned crossings = 0;
  for (std::size_t i = 0; i < n; i += L) {
    const Vec ax = V::load(X0 + i), bx = V::load(X1 + i);
    auto active = V::mand(V::ge(vpx, ax), V::le(vpx, bx));  // x0 ≤ px ≤ x1
    if (n - i < L) active = V::mand(active, V::lt(iota, V::set1(static_cast<double>(n - i))));  // lane ngoài n
    const unsigned am = V::movemask(active);
    if (am == 0) continue;  // không cạnh nào phủ px: bỏ qua toàn bộ phần định hướng

    const Vec ay = V::load(Y0 + i), by = V::load(Y1 + i);
    const Vec dl = V::mul(V::sub(ax, vpx), V::sub(by, vpy));
    const Vec dr = V::mul(V::sub(ay, vpy), V::sub(bx, vpx));
    const Vec det = V::sub(dl, dr);
    const Vec bound = V::mul(vbound, V::add(V::abs(dl), V::abs(dr)));
    const auto certain = V::gt(V::abs(det), bound);
    // p dưới đường thẳng (det < 0), cạnh không đứng, px < x1 (nửa mở)
    const auto below = V::mand(V::lt(det, vzero), V::mand(V::ne(ax, bx), V::lt(vpx, bx)));
    crossings += static_cast<unsigned>(std::popcount(V::movemask(V::mand(V::mand(active, certain), below))));

    unsigned unsure = am & ~V::movemask(certain) & kAllLanes;  // gần đường thẳng: để đường chính xác quyết định
    while (unsure != 0) {
      const unsigned lane = static_cast<unsigned>(std::countr_zero(unsure));
      unsure &= unsure - 1;
      bool flip = false;
      if (edge_unsure(X0, Y0, X1, Y1, i + lane, px, py, &flip)) return true;
      crossings += flip ? 1U : 0U;
    }
  }
  return parity ^ ((crossings & 1U) != 0U);
}

// Kernel lai (hướng 2b, §12.4). Đo ở §12.3: nhánh `am == 0` của scan_simd (bỏ qua nhóm L cạnh không cạnh nào phủ px) và nhánh đuôi gây
// 2–3 lần đoán sai mỗi lần quét. Danh sách ≤ kHybridPrefix khe — gần như mọi ô của dữ liệu thật — chạy KHÔNG rẽ nhánh theo dữ liệu: mọi
// nhóm luôn được tính đủ, lane ngoài n bị che bằng bộ đếm ngược `left`, parity tích lũy bằng XOR các mặt nạ (một popcount ở cuối: tổng
// các popcount và popcount của XOR cùng tính chẵn lẻ). Danh sách dài hơn đi nguyên đường scan_simd: với chúng phần lớn nhóm không phủ px
// nên bỏ qua vẫn rẻ hơn tính đủ (docs/results/opt2_ab: bản «tính đủ mọi nhóm» run1_full chậm ×0.86 ở F100K res 10, ~86 khe; bản «16 khe
// đầu tính đủ rồi bỏ qua» run2_prefix vẫn ×0.97). Cùng quyết định với scan_simd trên mọi đầu vào: lane mà scan_simd bỏ qua không x-active,
// nên không bao giờ đảo parity hay không chắc chắn.
inline constexpr std::size_t kHybridPrefix = 16;

template <class V>
inline bool scan_simd_hybrid(const double* X0, const double* Y0, const double* X1, const double* Y1, std::size_t n, double px,
                             double py, bool parity) {
  using Vec = typename V::Vec;
  constexpr unsigned L = static_cast<unsigned>(V::kLanes);
  constexpr unsigned kAllLanes = (1U << L) - 1U;
  const Vec vpx = V::set1(px), vpy = V::set1(py), vbound = V::set1(kCcwErrBoundA), vzero = V::set1(0.0);
  alignas(64) static constexpr double kIota[8] = {0, 1, 2, 3, 4, 5, 6, 7};
  const Vec iota = V::load(kIota);
  unsigned odd = 0;  // XOR các mặt nạ đảo parity
  // Định hướng cho nhóm bắt đầu ở i (lane trong `active`): cộng parity, gọi đường chính xác cho lane không chắc. true = p nằm trên cạnh.
  auto group = [&](std::size_t i, Vec ax, Vec bx, auto active) -> bool {
    const Vec ay = V::load(Y0 + i), by = V::load(Y1 + i);
    const Vec dl = V::mul(V::sub(ax, vpx), V::sub(by, vpy));
    const Vec dr = V::mul(V::sub(ay, vpy), V::sub(bx, vpx));
    const Vec det = V::sub(dl, dr);
    const Vec bound = V::mul(vbound, V::add(V::abs(dl), V::abs(dr)));
    const auto certain = V::gt(V::abs(det), bound);
    const auto below = V::mand(V::lt(det, vzero), V::mand(V::ne(ax, bx), V::lt(vpx, bx)));
    odd ^= V::movemask(V::mand(V::mand(active, certain), below));
    unsigned unsure = V::movemask(active) & ~V::movemask(certain) & kAllLanes;
    while (unsure != 0) {
      const unsigned lane = static_cast<unsigned>(std::countr_zero(unsure));
      unsure &= unsure - 1;
      bool flip = false;
      if (edge_unsure(X0, Y0, X1, Y1, i + lane, px, py, &flip)) return true;
      odd ^= flip ? 1U : 0U;
    }
    return false;
  };
  if (n > kHybridPrefix) return scan_simd<V>(X0, Y0, X1, Y1, n, px, py, parity);  // danh sách dài: như Skip
  const Vec vstep = V::set1(static_cast<double>(L));
  Vec left = V::set1(static_cast<double>(n));  // số cạnh còn lại kể từ nhóm hiện tại: lane j hợp lệ khi j < left
  for (std::size_t i = 0; i < n; i += L) {     // danh sách ngắn: không rẽ nhánh theo dữ liệu
    const Vec ax = V::load(X0 + i), bx = V::load(X1 + i);
    const auto active = V::mand(V::mand(V::ge(vpx, ax), V::le(vpx, bx)), V::lt(iota, left));  // x0 ≤ px ≤ x1, lane trong n
    left = V::sub(left, vstep);
    if (group(i, ax, bx, active)) return true;
  }
  return parity ^ ((std::popcount(odd) & 1) != 0);
}

using ScanFn = bool (*)(const double*, const double*, const double*, const double*, std::size_t, double, double, bool);

// Quét theo CHỈ SỐ (bố cục Succinct, §21): cạnh j là E[4·ids[j] … 4·ids[j]+3] = [x0, y0, x1, y1] trong bảng cạnh AoS căn 32 byte; n chẵn
// (danh sách đã đệm bằng cạnh lính canh). Cùng ngữ nghĩa và cùng quyết định với scan_filtered trên các cạnh đó: lane không chắc đi đường
// chính xác của riêng cạnh đó. Bản chung: từng cặp cạnh bằng edge_flags2p (SSE2); bản AVX2: 4 cạnh một lượt (chuyển vị 4×4).
using IdsScanFn = bool (*)(const double* E, const std::uint32_t* ids, std::uint32_t n, double px, double py, bool parity);
static inline bool scan_ids_pairs(const double* E, const std::uint32_t* ids, std::uint32_t n, double px, double py, bool parity) {
  unsigned odd = 0;
  for (std::uint32_t j = 0; j < n; j += 2) {
    const double *e = E + 4 * static_cast<std::size_t>(ids[j]), *f = E + 4 * static_cast<std::size_t>(ids[j + 1]);
    const unsigned fl = edge_flags2p(e, f, px, py);
    if (__builtin_expect((fl & 2U) != 0, 0)) {  // lane không chắc: cả cặp qua đường chính xác (cạnh chắc chắn cho cùng kết quả)
      bool flip = false;
      if (edge_filtered(e[0], e[1], e[2], e[3], px, py, &flip)) return true;
      if (edge_filtered(f[0], f[1], f[2], f[3], px, py, &flip)) return true;
      odd ^= flip ? 1U : 0U;
    } else {
      odd ^= fl;
    }
  }
  return parity ^ ((odd & 1U) != 0U);
}
bool scan_ids_avx2(const double* E, const std::uint32_t* ids, std::uint32_t n, double px, double py, bool parity);
IdsScanFn ids_scan_fn(SimdLevel resolved);  // Avx2 / Avx512: scan_ids_avx2; Scalar: scan_ids_pairs

// Kernel quét SoA của tầng D (§12.4). Skip = scan_simd (như Pha 4: bỏ qua nhóm L cạnh không cạnh nào phủ px); Hybrid = scan_simd_hybrid
// (danh sách ≤ kHybridPrefix khe không rẽ nhánh theo dữ liệu, dài hơn như Skip). Mức Scalar dùng scan_filtered cho cả hai (từng cạnh).
enum class ScanKernel : std::uint8_t { Skip, Hybrid };
const char* name(ScanKernel kernel);

// Định nghĩa trong stage2_avx2.cpp / stage2_avx512.cpp (cờ biên dịch riêng). Chỉ gọi sau khi kiểm tra CPU.
bool scan_avx2(const double*, const double*, const double*, const double*, std::size_t, double, double, bool);
bool scan_avx512(const double*, const double*, const double*, const double*, std::size_t, double, double, bool);
bool scan_avx2_hybrid(const double*, const double*, const double*, const double*, std::size_t, double, double, bool);
bool scan_avx512_hybrid(const double*, const double*, const double*, const double*, std::size_t, double, double, bool);

bool avx2_supported();     // đã biên dịch kernel AVX2 và CPU hỗ trợ avx2+fma
bool avx512_supported();   // đã biên dịch kernel AVX-512 và CPU hỗ trợ avx512f/dq/bw/vl
// Giải quyết mức SIMD yêu cầu (Auto = rộng nhất khả dụng); ném std::runtime_error nếu mức yêu cầu không khả dụng.
SimdLevel resolve(SimdLevel requested);
ScanFn scan_fn(SimdLevel resolved, ScanKernel kernel = ScanKernel::Skip);
const char* name(SimdLevel resolved);

}  // namespace pip::s2
