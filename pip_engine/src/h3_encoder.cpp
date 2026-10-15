#include "pip/dggs/h3_encoder.hpp"

#include <h3api.h>

#include <algorithm>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <vector>

#include "pip/core/simd_scalar.hpp"
#include "pip/dggs/h3_coarse_kernel.hpp"
#include "pip/dggs/h3_digits_kernel.hpp"
#include "pip/dggs/h3_encoder_internal.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"
#include "pip/dggs/h3_encoder_testing.hpp"

// Phần ghép chữ số/ô gốc (số nguyên) của libh3. Header nội bộ của H3 không có extern "C".
extern "C" {
#include "baseCells.h"
#include "faceijk.h"
#include "h3Index.h"
}

namespace pip::enc {
namespace {

// lround(x / 7.0) với x nguyên: x/7 không bao giờ rơi đúng .5 (mẫu số lẻ) nên bằng floor((x + 3) / 7).
inline int round7(int x) {
  const int y = x + 3;
  int q = y / 7;
  q -= (y - q * 7) < 0;  // floor thay vì cắt về 0 với y âm
  return q;
}

// Xoay 60° ngược chiều kim đồng hồ cho từng chữ số 3 bit, áp dụng n lần, tra bảng theo cụm 3 chữ số (9 bit).
struct RotLut {
  std::uint16_t t[6][512];
  RotLut() {
    static const int perm[8] = {0, 5, 3, 1, 6, 4, 2, 7};  // _rotate60ccw: K->IK->I->IJ->J->JK->K
    for (int n = 0; n < 6; ++n)
      for (int v = 0; v < 512; ++v) {
        int out = 0;
        for (int d = 0; d < 3; ++d) {
          int digit = (v >> (3 * d)) & 7;
          for (int r = 0; r < n; ++r) digit = perm[digit];
          out |= digit << (3 * d);
        }
        t[n][v] = static_cast<std::uint16_t>(out);
      }
  }
};
const RotLut& rot_lut() {
  static const RotLut lut;
  return lut;
}

// Bảng (mặt, i, j, k) -> (ô gốc, số lần xoay 60°) dựng một lần từ chính hàm của libh3 (nên luôn khớp libh3),
// để vòng chữ số vector không phải gọi hàm libh3 cho từng điểm.
struct BaseLut {
  std::uint8_t cell[NUM_ICOSA_FACES][3][3][3];
  std::uint8_t rots[NUM_ICOSA_FACES][3][3][3];
  bool pentagon[NUM_BASE_CELLS];
  BaseLut() {
    for (int f = 0; f < NUM_ICOSA_FACES; ++f)
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
          for (int k = 0; k < 3; ++k) {
            FaceIJK fb;
            fb.face = f;
            fb.coord.i = i;
            fb.coord.j = j;
            fb.coord.k = k;
            cell[f][i][j][k] = static_cast<std::uint8_t>(_faceIjkToBaseCell(&fb));
            rots[f][i][j][k] = static_cast<std::uint8_t>(_faceIjkToBaseCellCCWrot60(&fb));
          }
    for (int c = 0; c < NUM_BASE_CELLS; ++c) pentagon[c] = _isBaseCellPentagon(c) != 0;
  }
};
const BaseLut& base_lut() {
  static const BaseLut lut;
  return lut;
}

}  // namespace

// Xoay mọi chữ số của h `steps` bước ngược chiều kim đồng hồ (0..5), tra bảng theo cụm 9 bit. Các cụm thấp (cấp > res) chỉ
// chứa chữ số 7 — bất biến qua phép xoay — nên được giữ nguyên, không tra bảng.
[[gnu::always_inline]] static inline std::uint64_t rotate_digits(std::uint64_t h, const RotLut& rl, int first_chunk, int steps) {
  constexpr std::uint64_t kDigits = (std::uint64_t{1} << 45) - 1;
  const std::uint16_t* lut = rl.t[steps];
  std::uint64_t out = h & (~kDigits | ((std::uint64_t{1} << (9 * first_chunk)) - 1));
  for (int c = first_chunk; c < 5; ++c) out |= static_cast<std::uint64_t>(lut[(h >> (9 * c)) & 511]) << (9 * c);
  return out;
}

// Chữ số khác 0 đầu tiên (cấp thấp nhất) trong `res` chữ số của h; 0 nếu mọi chữ số bằng 0.
static inline unsigned leading_nonzero_digit(std::uint64_t h, int res) {
  const std::uint64_t d = (h >> (3 * (15 - res))) & ((std::uint64_t{1} << (3 * res)) - 1);  // cấp 1 ở trên cùng
  const std::uint64_t t = (d | (d >> 1) | (d >> 2)) & 0x1249249249249ULL;                    // bit 3k bật nếu trường k khác 0
  if (t == 0) return 0;
  return static_cast<unsigned>((d >> (63 - __builtin_clzll(t))) & 7U);
}

// Phần vô hướng sau vòng chữ số vector: (mặt, tọa độ res 0, chữ số) -> chỉ số H3. Trả 0 nếu đầu vào ngoài miền
// (nơi gọi rơi về libh3). Ngữ nghĩa giống hệt nửa sau của `fast_face_ijk_to_h3` / `_faceIjkToH3`.
// Các bảng tra và hằng theo res được gom một lần cho cả lô (FinishCtx) thay vì tra tĩnh từng điểm; phép xoay chỉ áp lên các
// cụm 9 bit thực sự chứa chữ số (res 9 chỉ cần 3 cụm thay vì 5).
FinishCtx::FinishCtx(int res_in) : res(res_in) {
  base = &base_lut();
  rot = &rot_lut();
  fill = res < 15 ? (std::uint64_t{1} << (3 * (15 - res))) - 1 : 0;  // cấp > res: chữ số 7
  first_chunk = res == 0 ? 5 : (15 - res) / 3;                         // cụm 9 bit đầu tiên có chữ số thật
  header = H3_INIT;
  H3_SET_MODE(header, H3_CELL_MODE);
  H3_SET_RESOLUTION(header, res);
}

// §16.4: bản ép inline dùng trong vòng của H3VecEncoder::encode (gcc không tự inline: một lệnh call + nạp lại ctx cho mỗi điểm);
// finish_cell bên dưới giữ nguyên chữ ký cho test / công cụ đo.
[[gnu::always_inline]] inline std::uint64_t finish_cell_inl(const FinishCtx& ctx, int face, int a0, int b0, std::uint32_t lo, std::uint32_t hi) {
  const int m = std::min({a0, b0, 0});
  const int i = a0 - m, j = b0 - m, k = -m;  // chuẩn hóa ijk: trừ min
  if (i > MAX_FACE_COORD || j > MAX_FACE_COORD || k > MAX_FACE_COORD) return 0;
  const BaseLut& bl = *static_cast<const BaseLut*>(ctx.base);
  const int base_cell = bl.cell[face][i][j][k];
  if (base_cell >= NUM_BASE_CELLS) return 0;

  constexpr std::uint64_t kDigits = (std::uint64_t{1} << 45) - 1;
  H3Index h = ctx.header;
  H3_SET_BASE_CELL(h, base_cell);
  h = (h & ~kDigits) | ((static_cast<std::uint64_t>(hi) << 30) | lo | ctx.fill);
  if (ctx.res == 0) return h;  // libh3: độ phân giải 0 không xoay

  const int num_rots = bl.rots[face][i][j][k];
  const RotLut& rl = *static_cast<const RotLut*>(ctx.rot);
  if (__builtin_expect(bl.pentagon[base_cell], 0)) {
    // Ô gốc ngũ giác, "k-axes bị xóa" (cùng ngữ nghĩa với _h3RotatePent60ccw của libh3, nhưng bằng bảng tra):
    // một lần xoay ccw của chỉ số ngũ giác = xoay mọi chữ số 1 bước, hoặc 2 bước nếu chữ số khác 0 đầu tiên là JK
    // (vì khi đó sau bước đầu chữ số dẫn đầu sẽ là K, libh3 xoay thêm cả chỉ số một bước nữa).
    if (leading_nonzero_digit(h, ctx.res) == K_AXES_DIGIT)
      h = rotate_digits(h, rl, ctx.first_chunk, _baseCellIsCwOffset(base_cell, face) ? 5 : 1);
    for (int n = 0; n < num_rots; ++n)
      h = rotate_digits(h, rl, ctx.first_chunk, leading_nonzero_digit(h, ctx.res) == JK_AXES_DIGIT ? 2 : 1);
  } else if (num_rots != 0) {
    h = rotate_digits(h, rl, ctx.first_chunk, num_rots % 6);
  }
  return h;
}

std::uint64_t finish_cell(const FinishCtx& ctx, int face, int a0, int b0, std::uint32_t lo, std::uint32_t hi) {
  return finish_cell_inl(ctx, face, a0, b0, lo, hi);
}

std::uint64_t finish_cell(int face, int a0, int b0, std::uint32_t lo, std::uint32_t hi, int res) {
  return finish_cell(FinishCtx(res), face, a0, b0, lo, hi);
}

// Thay thế _faceIjkToH3 của libh3 bằng số nguyên thuần (không lround, không gọi hàm trong vòng lặp chữ số).
// Ô gốc ngũ giác dùng nguyên các hàm xoay của libh3 để giữ đúng ngữ nghĩa phần "k-axes bị xóa".
std::uint64_t fast_face_ijk_to_h3(int face, int i, int j, int k, int res) {
  H3Index h = H3_INIT;
  H3_SET_MODE(h, H3_CELL_MODE);
  H3_SET_RESOLUTION(h, res);

  for (int r = res - 1; r >= 0; --r) {
    const int li = i, lj = j, lk = k;
    const int a = i - k, b = j - k;
    const bool class3 = ((r + 1) & 1) != 0;
    int ni, nj;
    if (class3) {  // _upAp7 (ngược chiều kim đồng hồ)
      ni = round7(3 * a - b);
      nj = round7(a + 2 * b);
    } else {       // _upAp7r (cùng chiều kim đồng hồ)
      ni = round7(2 * a + b);
      nj = round7(3 * b - a);
    }
    const int m = std::min({ni, nj, 0});  // chuẩn hóa (ni, nj, 0): trừ min
    i = ni - m;
    j = nj - m;
    k = -m;
    int ci, cj, ck;  // tâm ô cha ở độ phân giải mịn hơn (_downAp7 / _downAp7r)
    if (class3) {
      ci = 3 * i + j; cj = 3 * j + k; ck = i + 3 * k;
    } else {
      ci = 3 * i + k; cj = i + 3 * j; ck = j + 3 * k;
    }
    const int mc = std::min({ci, cj, ck});
    int di = li - (ci - mc), dj = lj - (cj - mc), dk = lk - (ck - mc);
    const int md = std::min({di, dj, dk});
    di -= md; dj -= md; dk -= md;
    if ((di | dj | dk) > 1) return 0;  // không phải vector đơn vị: để libh3 xử lý
    const int digit = 4 * di + 2 * dj + dk;  // UNIT_VECS: K=1, J=2, JK=3, I=4, IK=5, IJ=6
    if (digit == 7) return 0;
    H3_SET_INDEX_DIGIT(h, r + 1, digit);
  }

  if (i > MAX_FACE_COORD || j > MAX_FACE_COORD || k > MAX_FACE_COORD) return 0;
  FaceIJK fb;
  fb.face = face;
  fb.coord.i = i; fb.coord.j = j; fb.coord.k = k;
  const int base_cell = _faceIjkToBaseCell(&fb);
  H3_SET_BASE_CELL(h, base_cell);
  if (res == 0) return h;  // libh3: độ phân giải 0 không xoay

  const int num_rots = _faceIjkToBaseCellCCWrot60(&fb);
  if (_isBaseCellPentagon(base_cell)) {
    if (_h3LeadingNonZeroDigit(h) == K_AXES_DIGIT) {
      h = _baseCellIsCwOffset(base_cell, fb.face) ? _h3Rotate60cw(h) : _h3Rotate60ccw(h);
    }
    for (int n = 0; n < num_rots; ++n) h = _h3RotatePent60ccw(h);
  } else if (num_rots != 0) {
    constexpr std::uint64_t kDigits = (std::uint64_t{1} << 45) - 1;
    const std::uint16_t* lut = rot_lut().t[num_rots % 6];
    std::uint64_t out = 0;
    for (int c = 0; c < 5; ++c) out |= static_cast<std::uint64_t>(lut[(h >> (9 * c)) & 511]) << (9 * c);
    h = (h & ~kDigits) | out;
  }
  return h;
}

}  // namespace pip::enc

namespace pip {
namespace enc {
// Hook kiểm thử (h3_encoder_testing.hpp): kernel theo ISA.
void sincos_scalar(const double* x, double* s, double* c, std::size_t n) { sincos_scalar_raw(x, s, c, n); }

bool sincos_scalar_fma(const double* x, double* s, double* c, std::size_t n) {
#if defined(PIP_HAVE_SCALAR_FMA_KERNEL)
  if (!H3VecEncoder::scalar_fma_available()) return false;
  sincos_scalar_fma_raw(x, s, c, n);
  return true;
#else
  (void)x; (void)s; (void)c; (void)n;
  return false;
#endif
}

bool sincos_avx2(const double* x, double* s, double* c, std::size_t n) {
#if defined(PIP_HAVE_AVX2_KERNEL)
  if (!H3VecEncoder::avx2_available()) return false;
  sincos_avx2_raw(x, s, c, n);
  return true;
#else
  (void)x; (void)s; (void)c; (void)n;
  return false;
#endif
}

bool sincos_avx512(const double* x, double* s, double* c, std::size_t n) {
#if defined(PIP_HAVE_AVX512_KERNEL)
  if (!H3VecEncoder::avx512_available()) return false;
  sincos_avx512_raw(x, s, c, n);
  return true;
#else
  (void)x; (void)s; (void)c; (void)n;
  return false;
#endif
}

std::uint64_t cell_from_face_ij(int res, int face, int I, int J) {
  FaceIJK f;
  f.face = face;
  const int mn = std::min({I, J, 0});
  f.coord.i = I - mn;
  f.coord.j = J - mn;
  f.coord.k = -mn;
  return _faceIjkToH3(&f, res);
}

bool digits_backend(EncoderBackend backend, int res, const std::int32_t* a, const std::int32_t* b, std::size_t n,
                std::uint32_t* dlo, std::uint32_t* dhi, std::int32_t* a0, std::int32_t* b0) {
  switch (backend) {
    case EncoderBackend::Scalar: digits_scalar(res, a, b, n, dlo, dhi, a0, b0); return true;
    case EncoderBackend::ScalarFma:
#if defined(PIP_HAVE_SCALAR_FMA_KERNEL)
      if (!H3VecEncoder::scalar_fma_available()) return false;
      digits_scalar_fma(res, a, b, n, dlo, dhi, a0, b0);
      return true;
#else
      return false;
#endif
    case EncoderBackend::Avx2:
#if defined(PIP_HAVE_AVX2_KERNEL)
      if (!H3VecEncoder::avx2_available()) return false;
      digits_avx2(res, a, b, n, dlo, dhi, a0, b0);
      return true;
#else
      return false;
#endif
    case EncoderBackend::Avx512:
#if defined(PIP_HAVE_AVX512_KERNEL)
      if (!H3VecEncoder::avx512_available()) return false;
      digits_avx512(res, a, b, n, dlo, dhi, a0, b0);
      return true;
#else
      return false;
#endif
    case EncoderBackend::Auto: break;
  }
  return false;
}

bool div7_check(EncoderBackend backend, std::int64_t limit, std::int64_t& bad) {
  switch (backend) {
    case EncoderBackend::Scalar: bad = div7_mismatches_scalar(limit); return true;
    case EncoderBackend::ScalarFma: bad = div7_mismatches_scalar(limit); return true;  // cùng mã số nguyên
    case EncoderBackend::Avx2:
#if defined(PIP_HAVE_AVX2_KERNEL)
      if (!H3VecEncoder::avx2_available()) return false;
      bad = div7_mismatches_avx2(limit);
      return true;
#else
      return false;
#endif
    case EncoderBackend::Avx512:
#if defined(PIP_HAVE_AVX512_KERNEL)
      if (!H3VecEncoder::avx512_available()) return false;
      bad = div7_mismatches_avx512(limit);
      return true;
#else
      return false;
#endif
    case EncoderBackend::Auto: break;
  }
  return false;
}
}  // namespace enc

bool H3VecEncoder::scalar_fma_available() {
#if defined(PIP_HAVE_SCALAR_FMA_KERNEL) && (defined(__x86_64__) || defined(__i386__))
  return __builtin_cpu_supports("fma");
#else
  return false;
#endif
}

bool H3VecEncoder::avx2_available() {
#if defined(PIP_HAVE_AVX2_KERNEL) && (defined(__x86_64__) || defined(__i386__))
  return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma");
#else
  return false;
#endif
}

bool H3VecEncoder::avx512_available() {
#if defined(PIP_HAVE_AVX512_KERNEL) && (defined(__x86_64__) || defined(__i386__))
  return __builtin_cpu_supports("avx512f") && __builtin_cpu_supports("avx512dq") &&
         __builtin_cpu_supports("avx512bw") && __builtin_cpu_supports("avx512vl") && __builtin_cpu_supports("avx2") &&
         __builtin_cpu_supports("fma");
#else
  return false;
#endif
}

bool cell_face_ij(CellId c, int& face, std::int32_t& I, std::int32_t& J) {
  if (!isValidCell(c)) return false;
  FaceIJK f;
  if (_h3ToFaceIjk(c, &f) != E_SUCCESS) return false;
  face = f.face;
  I = f.coord.i - f.coord.k;
  J = f.coord.j - f.coord.k;
  return true;
}

namespace {
int checked_res(int res) {  // kiểm TRƯỚC khi khởi tạo hằng số theo res (tra bảng theo res)
  if (res < 0 || res > 15) throw std::invalid_argument("H3 resolution phải trong [0,15]");
  return res;
}
}  // namespace

H3VecEncoder::H3VecEncoder(int res, EncoderBackend backend, DigitAssembly digits)
    : res_(checked_res(res)), backend_(backend), digits_(digits), kp_(enc::make_kernel_params(res)), cp_(enc::make_coarse_params(res)), fin_(res) {
  if (backend_ == EncoderBackend::Auto)
    backend_ = avx512_available() ? EncoderBackend::Avx512 : (avx2_available() ? EncoderBackend::Avx2 : EncoderBackend::Scalar);
  switch (backend_) {
    case EncoderBackend::Scalar:
      lanes_ = 1;
      front_ = &enc::kernel_scalar;
      digits_fn_ = &enc::digits_scalar;
      break;
    case EncoderBackend::ScalarFma:
#if defined(PIP_HAVE_SCALAR_FMA_KERNEL)
      if (!scalar_fma_available()) throw std::runtime_error("backend ScalarFma không khả dụng (CPU thiếu fma)");
      lanes_ = 1;
      front_ = &enc::kernel_scalar_fma;
      digits_fn_ = &enc::digits_scalar_fma;
      break;
#else
      throw std::runtime_error("backend ScalarFma không khả dụng (chưa biên dịch)");
#endif
    case EncoderBackend::Avx2:
#if defined(PIP_HAVE_AVX2_KERNEL)
      if (!avx2_available()) throw std::runtime_error("backend AVX2 không khả dụng (CPU thiếu avx2/fma)");
      lanes_ = 4;
      front_ = &enc::kernel_avx2;
      digits_fn_ = &enc::digits_avx2;
      break;
#else
      throw std::runtime_error("backend AVX2 không khả dụng (chưa biên dịch)");
#endif
    case EncoderBackend::Avx512:
#if defined(PIP_HAVE_AVX512_KERNEL)
      if (!avx512_available()) throw std::runtime_error("backend AVX-512 không khả dụng (CPU thiếu avx512f/dq/bw/vl)");
      lanes_ = 8;
      front_ = &enc::kernel_avx512;
      digits_fn_ = &enc::digits_avx512;
      break;
#else
      throw std::runtime_error("backend AVX-512 không khả dụng (chưa biên dịch)");
#endif
    case EncoderBackend::Auto: break;  // đã giải quyết ở trên
  }
#if defined(PIP_HAVE_AVX2_KERNEL)
  if (avx2_available()) {  // lưới thô độc lập với backend của encoder chính xác
    coarse_fn_ = &enc::coarse_raw_avx2;
    coarse_fused_fn_ = &enc::coarse_fused_avx2;
  }
#endif
}

void H3VecEncoder::run_kernel(const double* lon, const double* lat, std::size_t n, std::int32_t* face,
                              std::int32_t* I, std::int32_t* J, std::uint8_t* flags, double* dx, double* dy,
                              double* de) const {
  const enc::KernelParams& P = kp_;
  const std::size_t lanes = lanes_;
  const std::size_t full = n / lanes * lanes;
  if (full > 0) front_(P, lon, lat, full, face, I, J, flags, dx, dy, de);
  if (full < n) {  // phần dư: đệm bằng điểm cuối để đủ một vector
    alignas(64) double lo[8], la[8], x[8], y[8], e[8];
    alignas(64) std::int32_t f[8], i[8], j[8];
    alignas(64) std::uint8_t fl[8];
    const std::size_t rem = n - full;
    for (std::size_t k = 0; k < lanes; ++k) {
      lo[k] = lon[full + std::min(k, rem - 1)];
      la[k] = lat[full + std::min(k, rem - 1)];
    }
    front_(P, lo, la, lanes, f, i, j, fl, dx ? x : nullptr, dx ? y : nullptr, dx ? e : nullptr);
    for (std::size_t k = 0; k < rem; ++k) {
      face[full + k] = f[k]; I[full + k] = i[k]; J[full + k] = j[k]; flags[full + k] = fl[k];
      if (dx) { dx[full + k] = x[k]; dy[full + k] = y[k]; de[full + k] = e[k]; }
    }
  }
}

void H3VecEncoder::front_end(const double* lon, const double* lat, std::size_t n, std::int32_t* face,
                             std::int32_t* I, std::int32_t* J, std::uint8_t* flags) const {
  run_kernel(lon, lat, n, face, I, J, flags, nullptr, nullptr, nullptr);
}

void H3VecEncoder::run_coarse(const double* lon, const double* lat, std::size_t n, std::int32_t* face, std::int32_t* Ib, std::int32_t* Jb,
                               std::uint8_t* ok) const {
  constexpr std::size_t kLanes = 8;
  const std::size_t full = n / kLanes * kLanes;
  if (full > 0) coarse_fn_(cp_, nullptr, lon, lat, full, enc::CoarseOut{face, Ib, Jb, ok, nullptr, nullptr});
  if (full < n) {  // phần dư: đệm bằng điểm cuối để đủ một vector
    alignas(64) double lo[kLanes], la[kLanes];
    alignas(64) std::int32_t f[kLanes], ib[kLanes], jb[kLanes];
    alignas(64) std::uint8_t o[kLanes];
    const std::size_t rem = n - full;
    for (std::size_t k = 0; k < kLanes; ++k) {
      lo[k] = lon[full + std::min(k, rem - 1)];
      la[k] = lat[full + std::min(k, rem - 1)];
    }
    coarse_fn_(cp_, nullptr, lo, la, kLanes, enc::CoarseOut{f, ib, jb, o, nullptr, nullptr});
    for (std::size_t k = 0; k < rem; ++k) {
      face[full + k] = f[k];
      Ib[full + k] = ib[k];
      Jb[full + k] = jb[k];
      ok[full + k] = o[k];
    }
  }
}

void H3VecEncoder::run_coarse_fused(const double* lon, const double* lat, std::size_t n, const CoarseView& cv, std::uint8_t* res,
                                    std::uint8_t* unres) const {
  constexpr std::size_t kLanes = 8;
  const std::size_t full = n / kLanes * kLanes;
  if (full > 0) coarse_fused_fn_(cp_, &cv, lon, lat, full, enc::CoarseOut{nullptr, nullptr, nullptr, nullptr, res, unres});
  if (full < n) {  // phần dư: đệm bằng điểm cuối; chỉ các lane thật được giữ lại (mặt nạ cắt về rem bit)
    alignas(64) double lo[kLanes], la[kLanes];
    alignas(64) std::uint8_t r[kLanes];
    std::uint8_t u = 0;
    const std::size_t rem = n - full;
    for (std::size_t k = 0; k < kLanes; ++k) {
      lo[k] = lon[full + std::min(k, rem - 1)];
      la[k] = lat[full + std::min(k, rem - 1)];
    }
    coarse_fused_fn_(cp_, &cv, lo, la, kLanes, enc::CoarseOut{nullptr, nullptr, nullptr, nullptr, r, &u});
    for (std::size_t k = 0; k < rem; ++k) res[full + k] = r[k];
    unres[full / kLanes] = static_cast<std::uint8_t>(u & ((1U << rem) - 1U));
  }
}

void H3VecEncoder::set_coarse_seam_units(double units) { cp_ = enc::make_coarse_params(res_, units); }

void H3VecEncoder::front_end_coarse(const double* lon, const double* lat, std::size_t n, std::int32_t* face, std::int32_t* Ib, std::int32_t* Jb,
                                    std::uint8_t* ok) const {
  run_coarse(lon, lat, n, face, Ib, Jb, ok);
}

void H3VecEncoder::probe(const double* lon, const double* lat, std::size_t n, Probe* out) const {
  std::vector<std::int32_t> f(n), i(n), j(n);
  std::vector<std::uint8_t> fl(n);
  std::vector<double> x(n), y(n), e(n);
  run_kernel(lon, lat, n, f.data(), i.data(), j.data(), fl.data(), x.data(), y.data(), e.data());
  for (std::size_t k = 0; k < n; ++k) out[k] = Probe{f[k], i[k], j[k], fl[k], x[k], y[k], e[k]};
}

namespace {
CellId libh3_encode(double lon_deg, double lat_deg, int res) {
  LatLng ll{lat_deg * enc::kDeg2Rad, lon_deg * enc::kDeg2Rad};
  H3Index h = 0;
  if (latLngToCell(&ll, res, &h) != E_SUCCESS) return 0;
  return h;
}
}  // namespace

template <bool kSrc>
void H3VecEncoder::finish_run(const std::int32_t* face, std::int32_t* I, std::int32_t* J, const std::uint8_t* flags,
                              const std::uint32_t* src, std::size_t m, const double* lon, const double* lat, CellId* out,
                              EncodeStats* stats, EncodeStats& st) const {
  constexpr std::size_t kBlock = 512;
  constexpr std::size_t kPad = 16;  // bội chung của số lane số nguyên (1, 8, 16)
  alignas(64) std::int32_t a0[kBlock + kPad], b0[kBlock + kPad];
  alignas(64) std::uint32_t dlo[kBlock + kPad], dhi[kBlock + kPad];
  const bool vec_digits = digits_ == DigitAssembly::Vector;
  const enc::FinishCtx& fin = fin_;
  if (vec_digits) {  // vòng chữ số cho cả lô cùng lúc; lô đệm 0 tới bội của kPad
    const std::size_t mp = (m + kPad - 1) / kPad * kPad;
    for (std::size_t k = m; k < mp; ++k) I[k] = J[k] = 0;
    digits_fn_(res_, I, J, mp, dlo, dhi, a0, b0);
  }
  for (std::size_t k = 0; k < m; ++k) {
    const std::uint8_t fl = flags[k];
    if (stats != nullptr) {  // §16.4: không đếm khi không ai đọc (đường truy vấn thường không truyền stats)
      st.fb_domain += (fl & enc::kFlagDomain) != 0;
      st.fb_face_tie += (fl & enc::kFlagFaceTie) != 0;
      st.fb_hex_boundary += (fl & enc::kFlagHexBoundary) != 0;
      st.near_center += (fl & enc::kFlagNearCenter) != 0;
    }
    if (__builtin_expect((fl & enc::kFlagDomain) != 0, 0)) {  // §19: ngoài miền lon/lat (hoặc NaN): ô 0, không để libh3 quấn kinh độ
      out[k] = 0;
      continue;
    }
    if ((fl & enc::kFlagFallbackMask) == 0) {
      H3Index h = 0;
      if (vec_digits) {
        if (std::abs(I[k]) < enc::kMaxDigitCoord && std::abs(J[k]) < enc::kMaxDigitCoord)
          h = enc::finish_cell_inl(fin, face[k], a0[k], b0[k], dlo[k], dhi[k]);
      } else if (digits_ == DigitAssembly::Fast) {
        const int mn = std::min({I[k], J[k], 0});  // chuẩn hóa ijk: min(i,j,k) = 0
        h = enc::fast_face_ijk_to_h3(face[k], I[k] - mn, J[k] - mn, -mn, res_);
      }
      if (h == 0) {
        FaceIJK f;
        f.face = face[k];
        const int mn = std::min({I[k], J[k], 0});
        f.coord.i = I[k] - mn;
        f.coord.j = J[k] - mn;
        f.coord.k = -mn;
        h = _faceIjkToH3(&f, res_);
      }
      if (h != 0) {
        out[k] = h;
        continue;
      }
      ++st.fb_backend;
    }
    ++st.fb_total;
    const std::size_t p = kSrc ? src[k] : k;
    out[k] = libh3_encode(lon[p], lat[p], res_);
  }
}

void H3VecEncoder::encode(const double* lon, const double* lat, std::size_t n, CellId* out,
                          EncodeStats* stats) const {
  constexpr std::size_t kBlock = 512;
  constexpr std::size_t kPad = 16;
  alignas(64) std::int32_t face[kBlock], I[kBlock + kPad], J[kBlock + kPad];
  std::uint8_t flags[kBlock];
  EncodeStats st;
  for (std::size_t base = 0; base < n; base += kBlock) {
    const std::size_t m = std::min(kBlock, n - base);
    run_kernel(lon + base, lat + base, m, face, I, J, flags, nullptr, nullptr, nullptr);
    finish_run<false>(face, I, J, flags, nullptr, m, lon + base, lat + base, out + base, stats, st);
  }
  st.n = n;
  if (stats) stats->merge(st);
}

std::size_t H3VecEncoder::encode_coarse(const double* lon, const double* lat, std::size_t n, const CoarseView& cv,
                                        std::uint8_t* resolved, std::uint32_t* sel, CellId* cells) const {
  constexpr std::size_t kBlock = 512;
  constexpr std::size_t kPad = 16;
  alignas(64) std::uint8_t unres[kBlock / 8];
  alignas(64) double clon[kBlock], clat[kBlock];  // tọa độ các điểm chưa giải quyết, nén liền nhau
  alignas(64) std::int32_t face[kBlock], I[kBlock + kPad], J[kBlock + kPad];
  std::uint8_t flags[kBlock];
  EncodeStats st;
  std::size_t total = 0;
  for (std::size_t base = 0; base < n; base += kBlock) {
    const std::size_t m = std::min(kBlock, n - base);
    // pass 1: float32 + tra lưới thô cho mọi điểm; resolved[base + k] đã có kết quả của điểm đã giải quyết, unres là mặt nạ điểm chưa giải quyết
    run_coarse_fused(lon + base, lat + base, m, cv, resolved + base, unres);
    std::size_t nu = 0;
    for (std::size_t g = 0; g < (m + 7) / 8; ++g)
      for (unsigned mk = unres[g]; mk != 0; mk &= mk - 1) {
        const std::size_t k = base + g * 8 + static_cast<unsigned>(__builtin_ctz(mk));
        sel[total + nu] = static_cast<std::uint32_t>(k);
        clon[nu] = lon[k];
        clat[nu] = lat[k];
        ++nu;
      }
    // pass 2: mã hóa chính xác (double + dải bảo vệ + libh3) chỉ cho các điểm chưa giải quyết
    run_kernel(clon, clat, nu, face, I, J, flags, nullptr, nullptr, nullptr);
    finish_run<true>(face, I, J, flags, sel + total, nu, lon, lat, cells + total, nullptr, st);
    total += nu;
  }
  return total;
}

void H3VecEncoder::encode(const Point* pts, std::size_t n, CellId* out, EncodeStats* stats) const {
  constexpr std::size_t kBlock = 512;
  double lon[kBlock], lat[kBlock];
  for (std::size_t base = 0; base < n; base += kBlock) {
    const std::size_t m = std::min(kBlock, n - base);
    for (std::size_t k = 0; k < m; ++k) {
      lon[k] = pts[base + k].x;
      lat[k] = pts[base + k].y;
    }
    encode(lon, lat, m, out + base, stats);
  }
}

CellId H3VecEncoder::encode_one(Point p) const {
  CellId c = 0;
  encode(&p.x, &p.y, 1, &c, nullptr);
  return c;
}

}  // namespace pip
