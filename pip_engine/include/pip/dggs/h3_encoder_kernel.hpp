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
#include <cstddef>
#include <cstdint>

#include "pip/dggs/h3_face_tables.hpp"
#include "pip/dggs/sincos_coeffs.hpp"

namespace pip::enc {

// Quy ước của engine: radian = độ * (π/180) tính bằng double, giống hệt chỗ gọi latLngToCell.
inline constexpr double kDeg2Rad = 3.14159265358979323846 / 180.0;

inline constexpr double kUnitRoundoff = 1.1102230246251565e-16;  // 2^-53
inline constexpr double kGuardKa = 256.0;
inline constexpr double kGuardKb = 16.0;
inline constexpr double kFaceGap = 1e-12;       // chênh lệch v·c giữa hai mặt tốt nhất để coi là "hòa"
inline constexpr double kAngleLimit = 8.0;      // |lat|,|lng| (rad) tối đa mà thu hẹp miền đảm bảo
inline constexpr double kInvSqrt3 = 0.57735026918962576451;
inline constexpr double kTwoOverSqrt3 = 1.15470053837925152902;

enum : std::uint8_t {
  kFlagDomain = 1,       // không hữu hạn hoặc |góc| quá lớn
  kFlagFaceTie = 2,      // hai mặt icosahedron gần hòa
  kFlagHexBoundary = 4,  // gần biên ô hex (trong dải eps)
  kFlagNearCenter = 8,   // chỉ để thống kê: gần tâm mặt (sin r < 1e-3); không tự gây fallback
  kFlagFallbackMask = kFlagDomain | kFlagFaceTie | kFlagHexBoundary
};

struct KernelParams {
  const double* tab;  // &h3tab::kTab[lop][0][0]: 9 hàng x 20 mặt (c, P, Q)
  double scale;       // S_res
  double eps_a;       // Ka·u·S
  double eps_b;       // Kb·u·S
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
    const Vec lat = V::mul(V::load(lat_deg + i), V::set1(kDeg2Rad));
    const Vec lng = V::mul(V::load(lon_deg + i), V::set1(kDeg2Rad));
    const auto in_domain = V::mand(V::le(V::abs(lat), V::set1(kAngleLimit)), V::le(V::abs(lng), V::set1(kAngleLimit)));

    Vec slat, clat, slng, clng;
    sincos_cw<V>(lat, slat, clat);
    sincos_cw<V>(lng, slng, clng);
    const Vec vx = V::mul(clng, clat);
    const Vec vy = V::mul(slng, clat);
    const Vec vz = slat;

    // ---- mặt gần nhất = argmax v·c_f, kèm khoảng cách tới mặt tốt thứ hai ----------------------
    // (Đã thử tách thành 2 và 4 chuỗi độc lập rồi gộp để phá chuỗi phụ thuộc max: chậm hơn 25% và 14% do chi phí gộp và áp lực
    //  thanh ghi; vòng tuần tự là tối ưu ở đây vì bị chặn bởi thông lượng, không phải độ trễ.)
    Vec best = V::set1(-2.0), second = V::set1(-2.0), fidx = V::set1(0.0);
    for (int f = 0; f < 20; ++f) {
      const Vec d = V::fma(vz, V::set1(c_z[f]), V::fma(vy, V::set1(c_y[f]), V::mul(vx, V::set1(c_x[f]))));
      const auto gt = V::gt(d, best);
      second = V::max(second, V::min(best, d));
      best = V::max(best, d);
      fidx = V::select(gt, V::set1(static_cast<double>(f)), fidx);
    }

    // ---- chiếu gnomonic về hệ hex2d của mặt đó ----------------------------------------------------
    const Vec px = V::gather(P.tab + 3 * 20, fidx), py = V::gather(P.tab + 4 * 20, fidx),
              pz = V::gather(P.tab + 5 * 20, fidx);
    const Vec qx = V::gather(P.tab + 6 * 20, fidx), qy = V::gather(P.tab + 7 * 20, fidx),
              qz = V::gather(P.tab + 8 * 20, fidx);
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
    Vec rq = V::round_nearest(q), rr = V::round_nearest(r);
    const Vec rs = V::round_nearest(s);
    const Vec dq = V::abs(V::sub(rq, q)), dr = V::abs(V::sub(rr, r)), ds = V::abs(V::sub(rs, s));
    const auto fix_q = V::mand(V::gt(dq, dr), V::gt(dq, ds));
    const auto fix_r = V::mand(V::mnot(fix_q), V::gt(dr, ds));
    const Vec rq2 = V::select(fix_q, V::neg(V::add(rr, rs)), rq);
    const Vec rr2 = V::select(fix_r, V::neg(V::add(rq, rs)), rr);
    rq = rq2;
    rr = rr2;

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

    alignas(64) double t_face[8], t_i[8], t_j[8];
    V::store(t_face, fidx);
    V::store(t_i, V::select(sane, rq, V::set1(0.0)));
    V::store(t_j, V::select(sane, rj, V::set1(0.0)));
    const unsigned m_dom = V::movemask(dom_flag), m_tie = V::movemask(tie_flag), m_hex = V::movemask(hex_flag),
                   m_nc = V::movemask(near_center);
    for (int l = 0; l < L; ++l) {
      face_out[i + l] = static_cast<std::int32_t>(t_face[l]);
      i_out[i + l] = static_cast<std::int32_t>(t_i[l]);
      j_out[i + l] = static_cast<std::int32_t>(t_j[l]);
      flags_out[i + l] = static_cast<std::uint8_t>(((m_dom >> l) & 1U) * kFlagDomain |
                                                   ((m_tie >> l) & 1U) * kFlagFaceTie |
                                                   ((m_hex >> l) & 1U) * kFlagHexBoundary |
                                                   ((m_nc >> l) & 1U) * kFlagNearCenter);
    }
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
