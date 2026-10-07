#!/usr/bin/env python3
"""Sinh hằng số Cody-Waite và hệ số đa thức Chebyshev cho sin/cos (Pha 2).

  python tools/gen_poly_coeffs.py --out include/pip/dggs/sincos_coeffs.hpp

Phương pháp
  * Thu hẹp miền (Cody-Waite) theo phần tư: x = k·π/2 + r, |r| ≤ π/4 (+ lề).
    π/2 được tách thành ba hằng số double Hi + Mid + Lo (độ chính xác ~2^-160).
  * Với t = r²:
        sin r ≈ r + r·t·Ps(t)          Ps = nội suy Chebyshev của (sin(√t)/√t − 1)/t
        cos r ≈ 1 − t/2 + t²·Pc(t)     Pc = nội suy Chebyshev của (cos(√t) − 1 + t/2)/t²
    Nội suy tại các nút Chebyshev cho sai số cực đại chỉ vài lần sai số minimax.
  * Bài báo nói "bậc 7, sai số < 1e-11": không đúng (bậc 7 trên [-π/4, π/4] chỉ đạt ~1e-8..1e-7).
    Script này chọn bậc nhỏ nhất đạt sai số cắt cụt ≤ TARGET và in bảng sai số theo bậc.

Sai số cắt cụt được đo bằng mpmath (80 chữ số) với CÁC HỆ SỐ ĐÃ LÀM TRÒN VỀ double.
"""
import argparse
import sys

import mpmath as mp

mp.mp.dps = 80

RANGE_MAX = mp.mpf("0.79")  # π/4 = 0.7853981...; lề cho sai số làm tròn của k = round(2x/π)
TARGET = mp.mpf("2e-17")    # sai số cắt cụt mục tiêu (≈ 0.15 ulp của giá trị ~0.7)
# Sàn thực tế ≈ 4.5e-18 do làm tròn hệ số về double (vd. -1/6 sai 1.4e-17), không phải do bậc.
GRID = 6001


def cheb_interp(f, a, b, n):
    """Đa thức bậc n-1 nội suy f tại n nút Chebyshev trên [a,b]; trả hệ số tăng dần."""
    nodes = [(a + b) / 2 + (b - a) / 2 * mp.cos(mp.pi * (2 * k + 1) / (2 * n)) for k in range(n)]
    A = mp.matrix(n, n)
    y = mp.matrix(n, 1)
    for i, x in enumerate(nodes):
        for j in range(n):
            A[i, j] = x ** j
        y[i] = f(x)
    c = mp.lu_solve(A, y)
    return [c[i] for i in range(n)]


def horner(coeffs, t):
    p = mp.mpf(0)
    for c in reversed(coeffs):
        p = p * t + c
    return p


def fs(t):
    r = mp.sqrt(t)
    return (mp.sin(r) / r - 1) / t


def fc(t):
    r = mp.sqrt(t)
    return (mp.cos(r) - 1 + t / 2) / (t * t)


def to_double(x):
    return float(x)  # mpf -> float: làm tròn đúng về double


def max_error(kind, coeffs_d):
    """Sai số tuyệt đối cực đại của sin/cos (đa thức, hệ số đã làm tròn) trên [0, RANGE_MAX]."""
    worst = mp.mpf(0)
    cd = [mp.mpf(c) for c in coeffs_d]
    for i in range(1, GRID + 1):
        r = RANGE_MAX * i / GRID
        t = r * r
        if kind == "sin":
            approx = r + r * t * horner(cd, t)
            ex = mp.sin(r)
        else:
            approx = 1 - t / 2 + t * t * horner(cd, t)
            ex = mp.cos(r)
        e = abs(approx - ex)
        if e > worst:
            worst = e
    return worst


def choose(kind):
    f = fs if kind == "sin" else fc
    T = RANGE_MAX ** 2
    rows = []
    chosen = None
    for n in range(3, 10):
        # nút Chebyshev trên [0, T]; f được định nghĩa bằng giới hạn tại t→0 nên không chạm t=0
        coeffs = [to_double(c) for c in cheb_interp(f, mp.mpf(0), T, n)]
        err = max_error(kind, coeffs)
        rows.append((n - 1, n, err))
        if chosen is None and err <= TARGET:
            chosen = (n, coeffs, err)
    return rows, chosen


def fmt(x):
    return repr(float(x))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    pio2 = mp.pi / 2
    hi = to_double(pio2)
    mid = to_double(pio2 - mp.mpf(hi))
    lo = to_double(pio2 - mp.mpf(hi) - mp.mpf(mid))
    two_over_pi = to_double(2 / mp.pi)

    print("== Cody-Waite ==")
    print(f"  pi/2 = Hi + Mid + Lo ; sai số biểu diễn ≈ {mp.nstr(abs(pio2 - mp.mpf(hi) - mp.mpf(mid) - mp.mpf(lo)), 3)}")

    out = {}
    for kind in ("sin", "cos"):
        rows, chosen = choose(kind)
        print(f"== {kind}: sai số cắt cụt theo bậc của P(t) (bậc r = {'2n+3' if kind == 'sin' else '2n+4'}) ==")
        for deg_t, n, err in rows:
            print(f"  deg_t={deg_t} ({n} hệ số): max|err| = {mp.nstr(err, 4)}")
        if chosen is None:
            sys.exit(f"không có bậc nào đạt {TARGET} cho {kind}")
        n, coeffs, err = chosen
        n_use = n
        top = 2 * (n_use - 1) + (3 if kind == "sin" else 4)
        print(f"  -> dùng {n_use} hệ số (bậc r = {top}); max|err| = {mp.nstr(err, 4)}")
        out[kind] = (coeffs, err, top)

    sin_c, sin_err, sin_deg = out["sin"]
    cos_c, cos_err, cos_deg = out["cos"]
    with open(args.out, "w", encoding="utf-8") as f:
        f.write("// SINH TỰ ĐỘNG bởi tools/gen_poly_coeffs.py — không sửa tay.\n")
        f.write("#pragma once\n\nnamespace pip::coeffs {\n\n")
        f.write("// Thu hẹp miền Cody-Waite: x = k*(pi/2) + r, k = round(x * 2/pi), r = x - k*Hi - k*Mid - k*Lo.\n")
        f.write(f"inline constexpr double kTwoOverPi = {fmt(two_over_pi)};\n")
        f.write(f"inline constexpr double kPio2Hi = {fmt(hi)};\n")
        f.write(f"inline constexpr double kPio2Mid = {fmt(mid)};\n")
        f.write(f"inline constexpr double kPio2Lo = {fmt(lo)};\n\n")
        f.write(f"// sin r = r + r*t*P(t), t = r*r, P bậc {len(sin_c) - 1} theo t (đa thức bậc {sin_deg} theo r).\n")
        f.write(f"// Sai số cắt cụt cực đại trên |r| <= {mp.nstr(RANGE_MAX, 3)}: {mp.nstr(sin_err, 3)}.\n")
        f.write("inline constexpr double kSinP[%d] = {%s};\n\n" % (len(sin_c), ", ".join(fmt(c) for c in sin_c)))
        f.write(f"// cos r = 1 - t/2 + t*t*P(t), P bậc {len(cos_c) - 1} theo t (đa thức bậc {cos_deg} theo r).\n")
        f.write(f"// Sai số cắt cụt cực đại trên |r| <= {mp.nstr(RANGE_MAX, 3)}: {mp.nstr(cos_err, 3)}.\n")
        f.write("inline constexpr double kCosP[%d] = {%s};\n\n" % (len(cos_c), ", ".join(fmt(c) for c in cos_c)))
        f.write("}  // namespace pip::coeffs\n")
    print("đã ghi", args.out)


if __name__ == "__main__":
    main()
