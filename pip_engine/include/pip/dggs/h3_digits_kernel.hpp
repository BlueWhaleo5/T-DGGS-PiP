#pragma once
// Vòng chữ số H3 vector hóa THEO NHIỀU ĐIỂM (Pha 4). Thay phần lặp theo cấp của `_faceIjkToH3` (libh3) và của
// `fast_face_ijk_to_h3` (Pha 2, vô hướng, ~8 ns/cấp/điểm): mọi điểm trong một lô có cùng độ phân giải nên cùng số
// cấp và cùng lớp (II/III) ở từng cấp => luồng điều khiển đồng nhất, SIMD chạy trên 8 (AVX2) / 16 (AVX-512) điểm.
//
// ---- Rút gọn toán học (kiểm chứng vét cạn trong tests/test_h3_digits.cpp) ----------------------------------------
// Trạng thái mỗi cấp chỉ cần (a, b) = (i - k, j - k): chuẩn hóa ijk (trừ min) không đổi hiệu số.
// Cấp con L lẻ (lớp III, `_upAp7`):   u = a + 2b,  nj = round7(u),  ni = round7(3a - b)
// Cấp con L chẵn (lớp II, `_upAp7r`): w = 2a + b,  ni = round7(w),  nj = round7(3b - a)
// với round7(x) = floor((x + 3) / 7). Vì 3(a + 2b) = (3a - b) + 7b và 3(2a + b) = (3b - a) + 7a, dư của dạng thứ
// hai suy ra từ dư của dạng thứ nhất. Đặt t = (u + 3) mod 7 ∈ [0, 6] (u = a + 2b hoặc 2a + b):
//   * chữ số của cấp = DIG[t]            (tâm ô cha + một trong 6 láng giềng: 7 giá trị <-> 7 dư)
//   * lớp III: ni = 3·nj - b + COR[t];   lớp II: nj = 3·ni - a + COR[t]      (COR[t] = round7(3·(t-3)))
// => mỗi cấp CHỈ MỘT phép chia cho 7 (nhân với ceil(2^32/7) rồi lấy nửa cao), hai phép tra bảng 7 phần tử
// (vpermd), vài phép cộng/trừ. Độ lệch kDivBias (bội của 7) đưa số chia về không âm để dùng phép nhân không dấu.
//
// Đầu vào (a, b) = (I, J) của front end (k = 0). Điều kiện miền: |a|, |b| < kMaxDigitCoord (res 15 lớn nhất ≈ 4.9e6);
// ngoài miền kết quả vô nghĩa nhưng không gây UB; nơi gọi lọc và rơi về libh3.
#include <cstddef>
#include <cstdint>

namespace pip::enc {

inline constexpr std::int32_t kMaxDigitCoord = 1 << 23;
inline constexpr std::int32_t kQuotBias = 1 << 22;
inline constexpr std::int32_t kDivBias = 7 * kQuotBias;  // 29,360,128 >= 3·kMaxDigitCoord + 3

// Chữ số H3 (UNIT_VECS: K=1, J=2, JK=3, I=4, IK=5, IJ=6) theo t = 0..6 (16 phần tử cho AVX-512).
alignas(64) inline constexpr std::int32_t kDigitTabIII[16] = {1, 5, 3, 0, 4, 2, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0};
alignas(64) inline constexpr std::int32_t kDigitTabII[16] = {1, 3, 5, 0, 2, 4, 6, 0, 0, 0, 0, 0, 0, 0, 0, 0};
// COR[t] - 3·kQuotBias: gộp luôn phần bù của thương đã cộng lệch (q' = q + kQuotBias) vào hiệu chỉnh.
alignas(64) inline constexpr std::int32_t kCorrTab[16] = {
    -1 - 3 * kQuotBias, -1 - 3 * kQuotBias, 0 - 3 * kQuotBias, 0 - 3 * kQuotBias,
    0 - 3 * kQuotBias,  1 - 3 * kQuotBias,  1 - 3 * kQuotBias, 0,
    0, 0, 0, 0, 0, 0, 0, 0};

// I: kiểu lane số nguyên (ScalarI32 / Avx2I32 / Avx512I32). n phải là bội của I::kLanes.
// Đầu ra mỗi điểm: dlo (chữ số các cấp 15..6 ở bit 0..29), dhi (cấp 5..1 ở bit 0..14), (a0, b0) = tọa độ ở res 0.
// Chữ số của cấp L nằm ở bit 3·(15-L) của trường 45 bit của chỉ số H3 (dlo | dhi << 30).
template <class I>
void digits_kernel(int res, const std::int32_t* a_in, const std::int32_t* b_in, std::size_t n, std::uint32_t* dlo,
                   std::uint32_t* dhi, std::int32_t* a_out, std::int32_t* b_out) {
  using Vec = typename I::Vec;
  const auto t3 = I::table(kDigitTabIII), t2 = I::table(kDigitTabII), tc = I::table(kCorrTab);
  const Vec bias = I::set1(kDivBias + 3), qbias = I::set1(kQuotBias);
  for (std::size_t i = 0; i < n; i += I::kLanes) {
    Vec a = I::load(a_in + i), b = I::load(b_in + i);
    Vec lo = I::set1(0), hi = I::set1(0);
    for (int lvl = res; lvl >= 1; --lvl) {
      Vec y, q, t, dig;
      if ((lvl & 1) != 0) {  // cấp con lớp III
        y = I::add(I::add(a, I::add(b, b)), bias);  // a + 2b + 3 + bias
        q = I::div7(y);                              // nj + kQuotBias
        t = I::sub(y, I::mul7(q));
        dig = I::lookup(t3, t);
        const Vec na = I::add(I::sub(I::add(I::add(q, q), q), b), I::lookup(tc, t));  // 3·nj - b + COR
        b = I::sub(q, qbias);
        a = na;
      } else {  // cấp con lớp II
        y = I::add(I::add(I::add(a, a), b), bias);  // 2a + b + 3 + bias
        q = I::div7(y);                              // ni + kQuotBias
        t = I::sub(y, I::mul7(q));
        dig = I::lookup(t2, t);
        const Vec nb = I::add(I::sub(I::add(I::add(q, q), q), a), I::lookup(tc, t));  // 3·ni - a + COR
        a = I::sub(q, qbias);
        b = nb;
      }
      const int shift = 3 * (15 - lvl);
      if (shift < 30) lo = I::or_(lo, I::shl(dig, shift));
      else hi = I::or_(hi, I::shl(dig, shift - 30));
    }
    I::store(dlo + i, lo);
    I::store(dhi + i, hi);
    I::store(a_out + i, a);
    I::store(b_out + i, b);
  }
}

// Kiểm tra phép chia 7 của lane I trên [0, limit) và 200k mẫu ngẫu nhiên tới 1.3e9; trả số giá trị sai (chỉ cho test).
template <class I>
std::int64_t div7_mismatches(std::int64_t limit) {
  alignas(64) std::int32_t in[I::kLanes], out[I::kLanes];
  std::int64_t bad = 0;
  for (std::int64_t y = 0; y < limit; y += I::kLanes) {
    for (int l = 0; l < I::kLanes; ++l) in[l] = static_cast<std::int32_t>(y + l);
    I::store(out, I::div7(I::load(in)));
    for (int l = 0; l < I::kLanes; ++l) bad += out[l] != in[l] / 7;
  }
  std::uint64_t x = 0x9E3779B97F4A7C15ULL;  // xorshift64
  for (int rep = 0; rep < 200000 / I::kLanes; ++rep) {
    for (int l = 0; l < I::kLanes; ++l) {
      x ^= x << 13; x ^= x >> 7; x ^= x << 17;
      in[l] = static_cast<std::int32_t>(x % 1300000000ULL);
    }
    I::store(out, I::div7(I::load(in)));
    for (int l = 0; l < I::kLanes; ++l) bad += out[l] != in[l] / 7;
  }
  return bad;
}

}  // namespace pip::enc
