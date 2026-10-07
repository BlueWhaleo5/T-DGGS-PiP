// SINH TỰ ĐỘNG bởi tools/gen_poly_coeffs.py — không sửa tay.
#pragma once

namespace pip::coeffs {

// Thu hẹp miền Cody-Waite: x = k*(pi/2) + r, k = round(x * 2/pi), r = x - k*Hi - k*Mid - k*Lo.
inline constexpr double kTwoOverPi = 0.6366197723675814;
inline constexpr double kPio2Hi = 1.5707963267948966;
inline constexpr double kPio2Mid = 6.123233995736766e-17;
inline constexpr double kPio2Lo = -1.4973849048591698e-33;

// sin r = r + r*t*P(t), t = r*r, P bậc 5 theo t (đa thức bậc 13 theo r).
// Sai số cắt cụt cực đại trên |r| <= 0.79: 1.53e-17.
inline constexpr double kSinP[6] = {-0.16666666666666666, 0.008333333333330806, -0.00019841269836543094, 2.755731599143529e-06, -2.505110882200661e-08, 1.5916480269048027e-10};

// cos r = 1 - t/2 + t*t*P(t), P bậc 5 theo t (đa thức bậc 14 theo r).
// Sai số cắt cụt cực đại trên |r| <= 0.79: 9.25e-19.
inline constexpr double kCosP[6] = {0.041666666666666664, -0.0013888888888887309, 2.480158729863089e-05, -2.755731720221659e-07, 2.0876131865438917e-09, -1.1381600803648663e-11};

}  // namespace pip::coeffs
