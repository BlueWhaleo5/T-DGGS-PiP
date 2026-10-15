#pragma once
// Kernel lưới thô float32 (§17): (lon, lat) độ -> (mặt, I, J của ô res-2 gần nhất trên lưới hex2d của mặt đó, cờ «tra được»).
//
// Lưới thô chỉ cần vị trí XẤP XỈ: ô mịn của điểm có khối nằm trong vòng-1 của ô thô K(p) với mọi điểm p' cách p không quá e đơn vị mịn,
//   |khối - K| ≤ (1 + √7) + 1/√3 + e + 7/√3 < 7√3  ⇔  e < 3.85 đơn vị hex2d của res (xem coarse_raster.hpp),
// nên toàn bộ pha này chạy bằng float32 8 lane (độ chính xác ~1e-7 rad): sai số vị trí ≲ 9e-7·S đơn vị (S = hệ số tỉ lệ của res) < 0.3 đơn vị
// với res ≤ kCoarseMaxRes = 12 (h3_encoder.hpp; res cao hơn: đơn vị ô mịn nhỏ hơn sai số float). Phần mã hóa chính xác (double, dải bảo vệ, libh3) chỉ chạy cho điểm KHÔNG giải quyết được.
//
// Cờ «tra được» (ok): điểm trong miền và cách biên mặt icosahedron ≥ kCoarseSeamUnits đơn vị mịn, để mọi khối quanh nó có tâm nằm cùng mặt
// (tâm khối cách điểm ≤ 1 + √7 + 1/√3 ≈ 4.2 đơn vị; thực nghiệm §17.2: biểu diễn khối đúng từ 3 đơn vị, mặc định 8). Mặt tốt thứ hai của mọi
// điểm luôn kề mặt tốt nhất (kiểm 900 nghìn điểm gồm sát biên và sát đỉnh), nên cách biên mặt θ rad thì best - second = chord·sin θ, chord =
// |c_a - c_b| = 0.7136 giữa hai mặt kề (lấy 0.7137), và khoảng cách trên mặt phẳng gnomonic ≥ S·sin θ đơn vị mịn.
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

#include "pip/dggs/h3_encoder.hpp"
#include "pip/dggs/h3_encoder_kernel.hpp"
#include "pip/dggs/h3_face_tables.hpp"

namespace pip::enc {

inline constexpr double kCoarseSeamUnits = 8.0;
inline constexpr double kCoarseChord = 0.7137;

// Mỗi hàng bảng theo mặt có kRow = 24 float (20 mặt + đệm 0) để tra bằng ba lần nạp vector 8 float (Avx2F::lookup).
inline constexpr int kRow = 24;

// Bảng (c, P, Q) dạng float cho lớp res chẵn / lẻ: hàng c (0..8) mặt f ở [c·kRow + f], cùng thứ tự h3tab::kTab[lop][thành phần][mặt].
inline constexpr std::array<std::array<float, 9 * kRow>, 2> kTabF = [] {
  std::array<std::array<float, 9 * kRow>, 2> t{};
  for (int lop = 0; lop < 2; ++lop)
    for (int c = 0; c < 9; ++c)
      for (int f = 0; f < 20; ++f) t[lop][c * kRow + f] = static_cast<float>(h3tab::kTab[lop][c][f]);
  return t;
}();

// Ba mặt kề (chung cạnh) của từng mặt: hai tâm mặt kề nhau có tích vô hướng √5/3. Biên giữa mặt f và mặt kề g nằm trên mặt phẳng v·(c_f - c_g) = 0,
// nên f là mặt gần nhất của v khi v·c_f > v·c_g với cả ba mặt kề g (tam giác mặt = giao ba nửa không gian), và khi đó mặt tốt thứ hai là một mặt kề.
inline constexpr std::array<std::array<int, 3>, 20> kFaceNeighbors = [] {
  std::array<std::array<int, 3>, 20> nb{};
  for (int a = 0; a < 20; ++a) {
    int k = 0;
    for (int b = 0; b < 20; ++b) {
      if (a == b) continue;
      const double d = h3tab::kTab[0][0][a] * h3tab::kTab[0][0][b] + h3tab::kTab[0][1][a] * h3tab::kTab[0][1][b] +
                       h3tab::kTab[0][2][a] * h3tab::kTab[0][2][b];
      if (d > 0.7453559924999299 - 1e-6 && d < 0.7453559924999299 + 1e-6 && k < 3) nb[a][k++] = b;
    }
  }
  return nb;
}();
static_assert(kFaceNeighbors[0][2] != 0 || kFaceNeighbors[0][1] != 0, "mỗi mặt phải có đủ ba mặt kề");

inline CoarseParams make_coarse_params(int res, double seam_units = kCoarseSeamUnits) {
  CoarseParams p;
  p.tab = kTabF[res & 1].data();
  p.scale = static_cast<float>(h3tab::kScale[res] / 7.0);  // hệ số tỉ lệ của ô thô (res-2): S_res / 7
  p.gap = static_cast<float>(kCoarseChord * seam_units / h3tab::kScale[res]);
  return p;
}

// sin / cos của x (rad, |x| ≤ 8): x = k·π/2 + r (Cody-Waite 3 phần trong float), đa thức Cephes (sinf / cosf) cho |r| ≤ π/4, rồi quay về góc
// phần tư k mod 4 như sincos_cw. Sai số tuyệt đối ≲ 1.5e-7.
template <class VF>
inline void sincos_f(typename VF::Vec x, typename VF::Vec& sin_x, typename VF::Vec& cos_x) {
  using Vec = typename VF::Vec;
  const Vec kf = VF::round_nearest(VF::mul(x, VF::set1(0.63661977236758134f)));
  Vec r = VF::fnma(kf, VF::set1(1.5703125f), x);
  r = VF::fnma(kf, VF::set1(4.837512969970703125e-4f), r);
  r = VF::fnma(kf, VF::set1(7.54978995489188216e-8f), r);
  const Vec t = VF::mul(r, r);

  Vec ps = VF::set1(-1.9515295891e-4f);
  ps = VF::fma(ps, t, VF::set1(8.3321608736e-3f));
  ps = VF::fma(ps, t, VF::set1(-1.6666654611e-1f));
  const Vec s = VF::fma(VF::mul(r, t), ps, r);  // r + r·t·P(t)

  Vec pc = VF::set1(2.443315711809948e-5f);
  pc = VF::fma(pc, t, VF::set1(-1.388731625493765e-3f));
  pc = VF::fma(pc, t, VF::set1(4.166664568298827e-2f));
  const Vec c = VF::fma(VF::mul(t, t), pc, VF::fnma(t, VF::set1(0.5f), VF::set1(1.0f)));  // 1 - t/2 + t²·P(t)

  // q = k mod 4: sin x = [s, c, -s, -c][q], cos x = [c, -s, -c, s][q]
  const Vec q = VF::fnma(VF::set1(4.0f), VF::floor(VF::mul(kf, VF::set1(0.25f))), kf);
  const auto swap = VF::mor(VF::eq(q, VF::set1(1.0f)), VF::eq(q, VF::set1(3.0f)));
  const auto neg_s = VF::ge(q, VF::set1(2.0f));
  const auto neg_c = VF::mor(VF::eq(q, VF::set1(1.0f)), VF::eq(q, VF::set1(2.0f)));
  const Vec sx = VF::select(swap, c, s);
  const Vec cx = VF::select(swap, s, c);
  sin_x = VF::select(neg_s, VF::neg(sx), sx);
  cos_x = VF::select(neg_c, VF::neg(cx), cx);
}

// Xử lý n điểm (n là bội của VF::kLanes = 8). kFused = false: ghi (face, ib, jb, ok) của từng điểm. kFused = true: tra luôn raster cv và ghi
// (res, unres): kết quả 0/1 của điểm đã giải quyết và mặt nạ lane chưa giải quyết (điểm không tra được hoặc ô thô kMixed).
// Hằng số theo mặt (tâm / P / Q, cửa sổ raster): quảng bá khi cả vector cùng một mặt (dữ liệu cục bộ), ngược lại tra bảng bằng hoán vị thanh ghi.
template <class VF, bool kFused>
void coarse_kernel(const CoarseParams& P, const CoarseView* cv, const double* lon_deg, const double* lat_deg, std::size_t n, const CoarseOut& o) {
  using Vec = typename VF::Vec;
  constexpr int L = VF::kLanes;
  static_assert(L == 8, "cờ ghép trong một từ 64 bit: đúng 8 lane");
  const float* c_x = P.tab + 0 * kRow;
  const float* c_y = P.tab + 1 * kRow;
  const float* c_z = P.tab + 2 * kRow;
  const Vec zero = VF::set1(0.0f), one = VF::set1(1.0f), two = VF::set1(2.0f);
  int prev_face = -1;  // mặt của vector trước nếu cả vector cùng một mặt (dữ liệu cục bộ gần như luôn vậy)

  for (std::size_t i = 0; i < n; i += L) {
    const Vec lat = VF::load_rad(lat_deg + i);
    const Vec lng = VF::load_rad(lon_deg + i);
    // §19: chỉ điểm chắc chắn trong miền lon [-180, 180] × lat [-90, 90] mới đi lưới thô (NaN -> sai). load_rad sai ≤ 1.6·2^-24 rad, nên ngưỡng
    // chặt hơn π/2, π một khoảng 1e-5 rad loại mọi điểm ngoài miền; điểm hợp lệ trong dải 1e-5 rad sát ±90° / ±180° chỉ chuyển sang lượt double
    // (ở đó encoder trả ô 0 cho điểm ngoài miền). Cùng số lệnh như phép kiểm |góc| <= 8 trước đây.
    const auto in_domain = VF::mand(VF::le(VF::abs(lat), VF::set1(1.5707863f)), VF::le(VF::abs(lng), VF::set1(3.1415827f)));

    Vec slat, clat, slng, clng;
    sincos_f<VF>(lat, slat, clat);
    sincos_f<VF>(lng, slng, clng);
    const Vec vx = VF::mul(clng, clat);
    const Vec vy = VF::mul(slng, clat);
    const Vec vz = slat;

    // Đường tắt «cùng mặt với vector trước»: mặt prev_face thắng cả ba mặt kề với chênh lệch ≥ gap cho CẢ vector thì nó là mặt gần nhất, điểm cách mọi
    // biên mặt đủ xa (best - second = min chênh lệch với mặt kề ≥ gap), không cần quét 10 cặp mặt. Ngược lại: mặt gần nhất theo 10 cặp đối cực và
    // mặt tốt thứ hai như encode_kernel (h3_encoder_kernel.hpp).
    Vec best = zero, second = zero, fidx = zero;
    bool fast = false;
    if (prev_face >= 0) {
      auto dot_face = [&](int f) { return VF::fma(vz, VF::set1(c_z[f]), VF::fma(vy, VF::set1(c_y[f]), VF::mul(vx, VF::set1(c_x[f])))); };
      const Vec d0 = dot_face(prev_face);
      const Vec g = VF::set1(P.gap);
      const auto win = VF::mand(VF::gt(VF::sub(d0, dot_face(kFaceNeighbors[prev_face][0])), g),
                                VF::mand(VF::gt(VF::sub(d0, dot_face(kFaceNeighbors[prev_face][1])), g),
                                         VF::gt(VF::sub(d0, dot_face(kFaceNeighbors[prev_face][2])), g)));
      fast = VF::movemask(win) == (1U << L) - 1U;
      best = d0;
      fidx = VF::set1(static_cast<float>(prev_face));
    }
    if (!fast) {
      best = VF::set1(-2.0f);
      second = VF::set1(-2.0f);
      fidx = zero;
      Vec dsel = zero, fneg = zero;
      for (int f = 0; f < 10; ++f) {
        const Vec d = VF::fma(vz, VF::set1(c_z[f]), VF::fma(vy, VF::set1(c_y[f]), VF::mul(vx, VF::set1(c_x[f]))));
        const Vec ad = VF::abs(d);
        const auto gt = VF::gt(ad, best);
        second = VF::max(second, VF::min(best, ad));
        best = VF::max(best, ad);
        fidx = VF::select(gt, VF::set1(static_cast<float>(f)), fidx);
        fneg = VF::select(gt, VF::set1(static_cast<float>(kAntipode[f])), fneg);
        dsel = VF::select(gt, d, dsel);
      }
      fidx = VF::select(VF::lt(dsel, zero), fneg, fidx);
    }

    // chiếu gnomonic về hệ hex2d của mặt đó, như encode_kernel
    alignas(32) float face_lane[8];
    VF::store(face_lane, fidx);
    const bool same_face = fast || VF::movemask(VF::eq(fidx, VF::set1(face_lane[0]))) == (1U << L) - 1U;
    prev_face = same_face ? static_cast<int>(face_lane[0]) : -1;
    typename VF::Idx fx{};
    Vec px, py, pz, qx, qy, qz;
    if (same_face) {
      const int fc = static_cast<int>(face_lane[0]);
      px = VF::set1(P.tab[3 * kRow + fc]);
      py = VF::set1(P.tab[4 * kRow + fc]);
      pz = VF::set1(P.tab[5 * kRow + fc]);
      qx = VF::set1(P.tab[6 * kRow + fc]);
      qy = VF::set1(P.tab[7 * kRow + fc]);
      qz = VF::set1(P.tab[8 * kRow + fc]);
    } else {
      fx = VF::make_idx(fidx);
      px = VF::lookup(P.tab + 3 * kRow, fx);
      py = VF::lookup(P.tab + 4 * kRow, fx);
      pz = VF::lookup(P.tab + 5 * kRow, fx);
      qx = VF::lookup(P.tab + 6 * kRow, fx);
      qy = VF::lookup(P.tab + 7 * kRow, fx);
      qz = VF::lookup(P.tab + 8 * kRow, fx);
    }
    const Vec a = VF::fma(vz, pz, VF::fma(vy, py, VF::mul(vx, px)));  // v·P
    const Vec b = VF::fma(vz, qz, VF::fma(vy, qy, VF::mul(vx, qx)));  // v·Q
    const Vec inv = VF::div(VF::set1(P.scale), best);                  // S_(res-2) / d
    const Vec xb = VF::mul(a, inv);
    const Vec yb = VF::mul(b, inv);

    // ô thô = tâm lục giác gần nhất của (xb, yb): I = x + y/√3, J = 2y/√3; lập phương q = I, r = -J, s = J - I
    const Vec q = VF::fma(yb, VF::set1(static_cast<float>(kInvSqrt3)), xb);
    const Vec jj = VF::mul(yb, VF::set1(static_cast<float>(kTwoOverSqrt3)));
    Vec rq, rr;
    cube_round<VF>(q, VF::neg(jj), VF::sub(jj, q), rq, rr);

    // đường tắt: biên mặt đã được bảo đảm bởi ba phép so với mặt kề (second không được tính)
    const auto ok = fast ? in_domain : VF::mand(in_domain, VF::gt(VF::sub(best, second), VF::set1(P.gap)));
    const Vec ibf = VF::select(ok, rq, zero);
    const Vec jbf = VF::select(ok, VF::neg(rr), zero);
    if constexpr (!kFused) {
      VF::store_i32(o.face + i, fidx);  // luôn trong [0, 19]
      VF::store_i32(o.ib + i, ibf);
      VF::store_i32(o.jb + i, jbf);
      const std::uint64_t w = kMaskBytes[VF::movemask(ok)];
      std::memcpy(o.ok + i, &w, L);  // little-endian: lane l là byte l
    } else {
      // Cửa sổ raster của mặt (i0, j0, w-1, h-1, w, off): chỉ số ô tính bằng float (mọi số nguyên < 2^24 nên chính xác), kẹp vào hàng / cột đệm
      // (luôn kOut) rồi off + v·w + u.
      Vec i0, j0, wm1, hm1, w, off;
      if (same_face) {
        const CoarseView::Win& W = cv->win[static_cast<int>(face_lane[0])];
        i0 = VF::set1(static_cast<float>(W.i0));
        j0 = VF::set1(static_cast<float>(W.j0));
        wm1 = VF::set1(static_cast<float>(W.w - 1U));
        hm1 = VF::set1(static_cast<float>(W.h - 1U));
        w = VF::set1(static_cast<float>(W.w));
        off = VF::set1(static_cast<float>(W.off));
      } else {
        i0 = VF::lookup(cv->wtab + 0 * kRow, fx);
        j0 = VF::lookup(cv->wtab + 1 * kRow, fx);
        wm1 = VF::lookup(cv->wtab + 2 * kRow, fx);
        hm1 = VF::lookup(cv->wtab + 3 * kRow, fx);
        w = VF::lookup(cv->wtab + 4 * kRow, fx);
        off = VF::lookup(cv->wtab + 5 * kRow, fx);
      }
      const Vec u = VF::min(VF::max(VF::sub(ibf, i0), zero), wm1);
      const Vec v = VF::min(VF::max(VF::sub(jbf, j0), zero), hm1);
      const Vec state = VF::bits2(cv->bits, VF::fma(v, w, VF::add(u, off)));
      const auto done = VF::mand(ok, VF::mnot(VF::eq(state, two)));
      const std::uint64_t rw = kMaskBytes[VF::movemask(VF::mand(done, VF::eq(state, one)))];
      std::memcpy(o.res + i, &rw, L);
      o.unres[i / L] = static_cast<std::uint8_t>(~VF::movemask(done) & 0xFFU);
    }
  }
}

}  // namespace pip::enc
