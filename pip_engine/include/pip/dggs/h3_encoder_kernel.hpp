#pragma once
// Kernel mã hóa H3 vector hóa, không rẽ nhánh, viết dạng template theo "lane type" V
// (simd_scalar.hpp / simd_avx2.hpp). Cùng một mã nguồn cho mọi backend => kết quả giống hệt từng bit.
//
// Đầu vào : lon/lat theo độ. Đầu ra mỗi điểm: (mặt, I, J) của ô lục giác trên lưới hex2d của mặt đó
//           cùng cờ "cần rơi về libh3". Phần ghép chữ số/ô gốc (số nguyên) do h3_encoder.cpp đảm nhiệm.
//
// Toán học (rút gọn phép chiếu gnomonic của libh3, xem tools/gen_h3_tables.py):
//   v = (cos φ cos λ, cos φ sin λ, sin φ);  mặt f = argmax v·c_f;  d = v·c_f
//   x = S_res·(v·P_f)/d,   y = S_res·(v·Q_f)/d           (không còn acos/atan2/tan)
// Chỉ còn sin/cos của φ và λ: thu hẹp miền Cody-Waite + đa thức Chebyshev (sincos_coeffs.hpp).
//
// Cận sai số ("guard band"): nếu điểm cách biên ô hex < eps (hoặc hai mặt gần hòa) thì đánh cờ và
// để libh3 quyết định, nên kết quả luôn trùng libh3:
//   eps = u·S·(Ka + Kb / sin r),  u = 2^-53
//   Ka: sai số của chính hai bên (đa thức, tích vô hướng, nhân √7 lặp `res` lần của libh3, làm tròn
//       trong _hex2dToCoordIJK). Kb/sin r: libh3 tính r = acos(1 - sqd/2) nên mất chính xác gần tâm mặt.
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/h3_face_tables.hpp"
#include "pip/dggs/sincos_coeffs.hpp"

namespace pip::enc {

// Quy ước của engine: radian = độ * (π/180) tính bằng double, giống hệt chỗ gọi latLngToCell.
inline constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;

inline constexpr double kUnitRoundoff = 1.1102230246251565e-16;  // 2^-53
inline constexpr double kGuardKa = 256.0;
inline constexpr double kGuardKb = 16.0;
inline constexpr double kFaceGap = 1e-12;       // chênh lệch v·c giữa hai mặt tốt nhất để coi là "hòa"
inline constexpr double kAngleLimit = 8.0;      // |góc| (rad) tối đa mà thu hẹp miền của sincos_cw đảm bảo (miền encoder ±π nằm trong)
inline constexpr double kInvSqrt3 = 0.57735026918962576451;
inline constexpr double kTwoOverSqrt3 = 1.15470053837925152902;

// Đối cực của mặt f (f = 0..9 là mặt đại diện của mỗi cặp): tâm mặt kAntipode[f] ≈ −tâm mặt f (kiểm trong test H3Encoder.FaceCentersAreAntipodalPairs).
inline constexpr int kAntipode[10] = {17, 18, 19, 15, 16, 12, 13, 14, 10, 11};

// kMaskBytes[m]: byte l = bit l của m (m < 256), để biến mặt nạ lane thành byte cờ bằng một lần tra bảng.
inline constexpr std::array<std::uint64_t, 256> kMaskBytes = [] {
  std::array<std::uint64_t, 256> t{};
  for (unsigned m = 0; m < 256; ++m)
    for (unsigned l = 0; l < 8; ++l) t[m] |= static_cast<std::uint64_t>((m >> l) & 1U) << (8 * l);
  return t;
}();

enum : std::uint8_t {
  kFlagDomain = 1,       // không hữu hạn hoặc |góc| quá lớn
  kFlagFaceTie = 2,      // hai mặt icosahedron gần hòa
  kFlagHexBoundary = 4,  // gần biên ô hex (trong dải eps)
  kFlagNearCenter = 8,   // chỉ để thống kê: gần tâm mặt (sin r < 1e-3); không tự gây fallback
  kFlagFallbackMask = kFlagDomain | kFlagFaceTie | kFlagHexBoundary
};

static inline KernelParams make_kernel_params(int res) {
  KernelParams p;
  p.tab = &h3tab::kTab[res & 1][0][0];
  p.scale = h3tab::kScale[res];
  p.eps_a = kGuardKa * kUnitRoundoff * p.scale;
  p.eps_b = kGuardKb * kUnitRoundoff * p.scale;
  return p;
}

// sin/cos của x (rad): x = k·π/2 + r (Cody-Waite 3 phần), đa thức Chebyshev cho sin r, cos r,
// rồi quay về góc phần tư k mod 4. Không rẽ nhánh. Sai số tuyệt đối ≲ 2.5e-16 (đo trong test).
template <class V>
inline void sincos_cw(typename V::Vec x, typename V::Vec& sin_x, typename V::Vec& cos_x) {
  using Vec = typename V::Vec;
  const Vec kf = V::round_nearest(V::mul(x, V::set1(coeffs::kTwoOverPi)));
  Vec r = V::fnma(kf, V::set1(coeffs::kPio2Hi), x);
  r = V::fnma(kf, V::set1(coeffs::kPio2Mid), r);
  r = V::fnma(kf, V::set1(coeffs::kPio2Lo), r);
  const Vec t = V::mul(r, r);

  Vec ps = V::set1(coeffs::kSinP[5]);
  for (int j = 4; j >= 0; --j) ps = V::fma(ps, t, V::set1(coeffs::kSinP[j]));
  const Vec s = V::fma(V::mul(r, t), ps, r);  // r + r·t·P(t)

  Vec pc = V::set1(coeffs::kCosP[5]);
  for (int j = 4; j >= 0; --j) pc = V::fma(pc, t, V::set1(coeffs::kCosP[j]));
  const Vec c = V::fma(V::mul(t, t), pc, V::fnma(t, V::set1(0.5), V::set1(1.0)));  // 1 - t/2 + t²·P(t)

  // q = k mod 4 ∈ {0,1,2,3}: sin x = [s, c, -s, -c][q], cos x = [c, -s, -c, s][q]
  const Vec q = V::fnma(V::set1(4.0), V::floor(V::mul(kf, V::set1(0.25))), kf);
  const auto swap = V::mor(V::eq(q, V::set1(1.0)), V::eq(q, V::set1(3.0)));
  const auto neg_s = V::ge(q, V::set1(2.0));
  const auto neg_c = V::mor(V::eq(q, V::set1(1.0)), V::eq(q, V::set1(2.0)));
  Vec sx = V::select(swap, c, s);
  Vec cx = V::select(swap, s, c);
  sin_x = V::select(neg_s, V::neg(sx), sx);
  cos_x = V::select(neg_c, V::neg(cx), cx);
}

// Làm tròn tọa độ lập phương (q, r, s = -q-r) về tâm lục giác gần nhất; trả (rq, rr). Dùng cho cả ô mịn lẫn ô thô.
template <class V>
[[gnu::always_inline]] inline void cube_round(typename V::Vec q, typename V::Vec r, typename V::Vec s, typename V::Vec& out_q,
                                              typename V::Vec& out_r) {
  using Vec = typename V::Vec;
  const Vec rq = V::round_nearest(q), rr = V::round_nearest(r);
  const Vec rs = V::round_nearest(s);
  const Vec dq = V::abs(V::sub(rq, q)), dr = V::abs(V::sub(rr, r)), ds = V::abs(V::sub(rs, s));
  const auto fix_q = V::mand(V::gt(dq, dr), V::gt(dq, ds));
  const auto fix_r = V::mand(V::mnot(fix_q), V::gt(dr, ds));
  out_q = V::select(fix_q, V::neg(V::add(rr, rs)), rq);
  out_r = V::select(fix_r, V::neg(V::add(rq, rs)), rr);
}

// Xử lý n điểm (n là bội của V::kLanes). dbg_* có thể là nullptr.
template <class V>
void encode_kernel(const KernelParams& P, const double* lon_deg, const double* lat_deg, std::size_t n,
                   std::int32_t* face_out, std::int32_t* i_out, std::int32_t* j_out, std::uint8_t* flags_out,
                   double* dbg_x, double* dbg_y, double* dbg_eps) {
  using Vec = typename V::Vec;
  constexpr int L = V::kLanes;
  const double* c_x = P.tab + 0 * 20;
  const double* c_y = P.tab + 1 * 20;
  const double* c_z = P.tab + 2 * 20;

  for (std::size_t i = 0; i < n; i += L) {
    const Vec lat_d = V::load(lat_deg + i), lng_d = V::load(lon_deg + i);
    const Vec lat = V::mul(lat_d, V::set1(kDeg2Rad));
    const Vec lng = V::mul(lng_d, V::set1(kDeg2Rad));
    // §19: miền của encoder là lon [-180, 180] × lat [-90, 90] (NaN -> sai). Ngoài miền libh3 vẫn mã hóa (quấn kinh độ) nhưng đó là ô của một
    // điểm khác với điểm phẳng (lon, lat) mà engine xét, nên lane bị cờ miền và encoder trả ô 0 (người gọi đưa về exact). Cùng số lệnh như
    // phép kiểm |góc| <= kAngleLimit trước đây (miền mới chặt hơn nên vẫn bảo đảm thu hẹp góc của sincos_cw).
    const auto in_domain = V::mand(V::le(V::abs(lat_d), V::set1(90.0)), V::le(V::abs(lng_d), V::set1(180.0)));

    Vec slat, clat, slng, clng;
    sincos_cw<V>(lat, slat, clat);
    sincos_cw<V>(lng, slng, clng);
    const Vec vx = V::mul(clng, clat);
    const Vec vy = V::mul(slng, clat);
    const Vec vz = slat;

    // ---- mặt gần nhất = argmax v·c_f, kèm khoảng cách tới mặt tốt thứ hai ----------------------
    // 20 tâm mặt của khối 20 mặt đi theo 10 cặp đối cực (c, −c) (kAntipode), nên max_f v·c_f = max_p |v·c_p| và mặt thắng là mặt
    // đại diện của cặp p (d ≥ 0) hoặc đối cực của nó (d < 0): 10 tích vô hướng thay vì 20 (§16.4). Mặt thứ hai: mọi cặp khác có |d| ≥ 0
    // lớn hơn giá trị âm của đối cực mặt thắng, nên «tốt thứ hai» = |d| lớn thứ nhì giữa các cặp. Tâm mặt trong bảng của libh3 chỉ là âm
    // bản của nhau đến ~1e-16 (không từng bit), nên `best` có thể lệch ≤ 1 ulp so với tích vô hướng với tâm đối cực thật; sai lệch đó nằm
    // trong ngân sách Ka của dải bảo vệ (eps), còn điểm gần hòa (< kFaceGap) hay gần biên ô vẫn rơi về libh3 → kết quả cuối vẫn trùng libh3.
    // (Đã thử tách thành 2 và 4 chuỗi độc lập rồi gộp để phá chuỗi phụ thuộc max: chậm hơn 25% và 14% do chi phí gộp và áp lực
    //  thanh ghi; vòng tuần tự là tối ưu ở đây vì bị chặn bởi thông lượng, không phải độ trễ.)
    Vec best = V::set1(-2.0), second = V::set1(-2.0), fidx = V::set1(0.0), dsel = V::set1(0.0), fneg = V::set1(0.0);
    for (int f = 0; f < 10; ++f) {
      const Vec d = V::fma(vz, V::set1(c_z[f]), V::fma(vy, V::set1(c_y[f]), V::mul(vx, V::set1(c_x[f]))));
      const Vec ad = V::abs(d);
      const auto gt = V::gt(ad, best);
      second = V::max(second, V::min(best, ad));
      best = V::max(best, ad);
      fidx = V::select(gt, V::set1(static_cast<double>(f)), fidx);
      fneg = V::select(gt, V::set1(static_cast<double>(kAntipode[f])), fneg);
      dsel = V::select(gt, d, dsel);
    }
    fidx = V::select(V::lt(dsel, V::set1(0.0)), fneg, fidx);

    // ---- chiếu gnomonic về hệ hex2d của mặt đó ----------------------------------------------------
    // 6 phép gather (đắt, đặc biệt trên Zen) chỉ cần khi các lane rơi vào MẶT KHÁC NHAU; dữ liệu có tính cục bộ (một đa giác) thường cho
    // cả vector cùng một mặt, khi đó quảng bá sáu hằng số của mặt đó (cùng giá trị bảng ⇒ kết quả giống hệt từng bit). Nhánh dễ đoán ở cả
    // hai chế độ: dữ liệu cục bộ gần như luôn «cùng mặt», dữ liệu toàn cầu ngẫu nhiên gần như luôn «khác mặt» (§16.9).
    alignas(64) double face_lane[8];
    V::store(face_lane, fidx);
    Vec px, py, pz, qx, qy, qz;
    if (V::movemask(V::eq(fidx, V::set1(face_lane[0]))) == (1U << L) - 1U) {
      const int fc = static_cast<int>(face_lane[0]);
      px = V::set1(P.tab[3 * 20 + fc]);
      py = V::set1(P.tab[4 * 20 + fc]);
      pz = V::set1(P.tab[5 * 20 + fc]);
      qx = V::set1(P.tab[6 * 20 + fc]);
      qy = V::set1(P.tab[7 * 20 + fc]);
      qz = V::set1(P.tab[8 * 20 + fc]);
    } else {
      px = V::gather(P.tab + 3 * 20, fidx);
      py = V::gather(P.tab + 4 * 20, fidx);
      pz = V::gather(P.tab + 5 * 20, fidx);
      qx = V::gather(P.tab + 6 * 20, fidx);
      qy = V::gather(P.tab + 7 * 20, fidx);
      qz = V::gather(P.tab + 8 * 20, fidx);
    }
    const Vec a = V::fma(vz, pz, V::fma(vy, py, V::mul(vx, px)));  // v·P
    const Vec b = V::fma(vz, qz, V::fma(vy, qy, V::mul(vx, qx)));  // v·Q
    const Vec inv = V::div(V::set1(P.scale), best);                // S / d
    const Vec x = V::mul(a, inv);
    const Vec y = V::mul(b, inv);
    const Vec sinr = V::sqrt(V::fma(a, a, V::mul(b, b)));         // |v - d·c| = sin r
    const Vec eps = V::add(V::set1(P.eps_a), V::div(V::set1(P.eps_b), sinr));  // sinr = 0 -> +inf

    // ---- làm tròn về tâm lục giác gần nhất (tọa độ lập phương) ------------------------------------
    // I = x + y/√3, J = 2y/√3 (hệ ij của libh3, k = 0). Lập phương: q = I, r = -J, s = J - I.
    const Vec q = V::fma(y, V::set1(kInvSqrt3), x);
    const Vec jj = V::mul(y, V::set1(kTwoOverSqrt3));
    const Vec r = V::neg(jj);
    const Vec s = V::sub(jj, q);
    Vec rq, rr;
    cube_round<V>(q, r, s, rq, rr);

    // ---- khoảng cách tới biên lục giác: (1 - max|u_i|)/2 với u1=Δq-Δr, u2=Δr-Δs, u3=Δs-Δq -------------
    const Vec dqq = V::sub(q, rq), drr = V::sub(r, rr);
    const Vec u1 = V::sub(dqq, drr);
    const Vec u2 = V::add(dqq, V::add(drr, drr));
    const Vec u3 = V::neg(V::add(dqq, V::add(dqq, drr)));
    const Vec um = V::max(V::abs(u1), V::max(V::abs(u2), V::abs(u3)));
    const auto hex_flag = V::gt(um, V::sub(V::set1(1.0), V::add(eps, eps)));

    const auto tie_flag = V::lt(V::sub(best, second), V::set1(kFaceGap));
    const auto near_center = V::lt(sinr, V::set1(1e-3));
    // Tọa độ ô phải hữu hạn và nằm trong int32 trước khi ép kiểu (NaN/Inf -> cờ miền, giá trị 0):
    // tránh hành vi không xác định của static_cast<int32_t>(NaN).
    const Vec rj = V::neg(rr);
    const auto sane = V::mand(V::le(V::abs(rq), V::set1(1e9)), V::le(V::abs(rj), V::set1(1e9)));
    const auto dom_flag = V::mor(V::mnot(in_domain), V::mnot(sane));

    // Đầu ra dạng vector (§16.4): 3 lệnh đổi double -> int32 + một từ cờ ghép từ 4 mặt nạ, thay vì vòng vô hướng theo từng lane.
    V::store_i32(face_out + i, fidx);
    V::store_i32(i_out + i, V::select(sane, rq, V::set1(0.0)));
    V::store_i32(j_out + i, V::select(sane, rj, V::set1(0.0)));
    const std::uint64_t fw = kMaskBytes[V::movemask(dom_flag)] | (kMaskBytes[V::movemask(tie_flag)] << 1) |
                             (kMaskBytes[V::movemask(hex_flag)] << 2) | (kMaskBytes[V::movemask(near_center)] << 3);
    static_assert(L <= 8, "từ cờ 64 bit chứa tối đa 8 lane");
    std::memcpy(flags_out + i, &fw, L);  // little-endian: lane l là byte l
    if (dbg_x) {
      alignas(64) double tx[8], ty[8], te[8];
      V::store(tx, x);
      V::store(ty, y);
      V::store(te, eps);
      for (int l = 0; l < L; ++l) {
        dbg_x[i + l] = tx[l];
        dbg_y[i + l] = ty[l];
        dbg_eps[i + l] = te[l];
      }
    }
  }
}

}  // namespace pip::enc
