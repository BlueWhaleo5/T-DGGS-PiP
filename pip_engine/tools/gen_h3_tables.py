#!/usr/bin/env python3
"""Sinh bảng hằng số cho encoder H3 vector hóa (Pha 2), trực tiếp từ nguồn libh3.

  python tools/gen_h3_tables.py --h3-src build/_deps/h3-src --out include/pip/dggs/h3_face_tables.hpp

Đọc faceijk.c (faceCenterGeo, faceCenterPoint, faceAxesAzRadsCII), rồi dựng với độ chính xác 60 chữ số:

  c_f   = faceCenterPoint[f]                      (3 double, đúng bảng của libh3, dùng cho d = v·c và chọn mặt)
  n_f,e_f = hướng bắc / đông tại faceCenterGeo[f]  (cơ sở tiếp tuyến)
  P_f   = cos(α')·n_f + sin(α')·e_f
  Q_f   = sin(α')·n_f − cos(α')·e_f               (α' = α_f hoặc α_f − AP7 cho lớp III / res lẻ)

Khi đó phép chiếu gnomonic của libh3 (acos, atan2, tan, sin, cos) rút gọn còn:
  x = S_res · (v·P_f) / (v·c_f),   y = S_res · (v·Q_f) / (v·c_f),   S_res = sqrt(7)^res / RES0_U_GNOMONIC
Chứng minh: cos A = (v·n)/sin r, sin A = (v·e)/sin r, tan r = sin r / cos r, theta = α' − A.
Các hằng số double lấy đúng giá trị mà trình biên dịch C gán cho literal trong faceijk.c.
"""
import argparse
import re

import mpmath as mp

mp.mp.dps = 60

# Từ include/constants.h của H3 v4.1.0 (literal long double -> dùng nguyên chuỗi thập phân)
AP7_ROT = mp.mpf("0.333473172251832115336090755351601070065900389")
RES0_U = mp.mpf("0.38196601125010500003")
SQRT7 = mp.mpf("2.6457513110645905905016157536392604257102")


def d(x):
    return float(x)


def parse_block(text, name, ncols):
    m = re.search(r"%s[^=]*=\s*\{(.*?)\n\};" % re.escape(name), text, re.S)
    if not m:
        raise SystemExit(f"không tìm thấy bảng {name}")
    body = re.sub(r"//[^\n]*", "", m.group(1))
    nums = [float(x) for x in re.findall(r"[-+]?\d+\.\d+(?:[eE][-+]?\d+)?", body)]
    assert len(nums) % ncols == 0, (name, len(nums))
    return [nums[i:i + ncols] for i in range(0, len(nums), ncols)]


def fmt_arr(vals):
    return "{" + ", ".join(repr(float(v)) for v in vals) + "}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h3-src", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    text = open(f"{args.h3_src}/src/h3lib/lib/faceijk.c", encoding="utf-8").read()
    geo = parse_block(text, "faceCenterGeo", 2)       # (lat, lng) rad
    pts = parse_block(text, "faceCenterPoint", 3)     # (x, y, z)
    az = parse_block(text, "faceAxesAzRadsCII", 3)    # [f][0] dùng cho tọa độ i
    assert len(geo) == len(pts) == len(az) == 20

    tabs = []  # tabs[cls] = dict(cx,cy,cz,px,py,pz,qx,qy,qz) -> list 20
    for cls in (0, 1):
        t = {k: [] for k in ("cx", "cy", "cz", "px", "py", "pz", "qx", "qy", "qz")}
        for f in range(20):
            lat, lng = mp.mpf(geo[f][0]), mp.mpf(geo[f][1])
            alpha = mp.mpf(az[f][0]) - (AP7_ROT if cls == 1 else 0)
            n = [-mp.sin(lat) * mp.cos(lng), -mp.sin(lat) * mp.sin(lng), mp.cos(lat)]
            e = [-mp.sin(lng), mp.cos(lng), mp.mpf(0)]
            ca, sa = mp.cos(alpha), mp.sin(alpha)
            P = [ca * n[i] + sa * e[i] for i in range(3)]
            Q = [sa * n[i] - ca * e[i] for i in range(3)]
            for k, v in zip(("cx", "cy", "cz"), pts[f]):
                t[k].append(v)
            for k, v in zip(("px", "py", "pz"), P):
                t[k].append(d(v))
            for k, v in zip(("qx", "qy", "qz"), Q):
                t[k].append(d(v))
        tabs.append(t)

    scales = [d(SQRT7 ** r / RES0_U) for r in range(16)]

    with open(args.out, "w", encoding="utf-8") as f:
        f.write("// SINH TỰ ĐỘNG bởi tools/gen_h3_tables.py từ faceijk.c của uber/h3 v4.1.0 — không sửa tay.\n")
        f.write("// Dữ liệu gốc: Copyright Uber Technologies, Inc., Apache License 2.0.\n")
        f.write("#pragma once\n\nnamespace pip::h3tab {\n\n")
        f.write("// kTab[lop][thanh_phan][mat]: lop 0 = Class II (res chẵn), lop 1 = Class III (res lẻ).\n")
        f.write("// thanh_phan: 0..2 = c (tâm mặt), 3..5 = P, 6..8 = Q. Bố cục SoA để gather theo chỉ số mặt.\n")
        f.write("inline constexpr double kTab[2][9][20] = {\n")
        for cls in (0, 1):
            f.write("  {\n")
            for k in ("cx", "cy", "cz", "px", "py", "pz", "qx", "qy", "qz"):
                f.write("    " + fmt_arr(tabs[cls][k]) + ",\n")
            f.write("  },\n")
        f.write("};\n\n")
        f.write("// S_res = sqrt(7)^res / RES0_U_GNOMONIC.\n")
        f.write("inline constexpr double kScale[16] = " + fmt_arr(scales) + ";\n\n")
        f.write("}  // namespace pip::h3tab\n")
    print("đã ghi", args.out)

    # Kiểm tra trực giao: P, Q ⟂ c_geo đến ~1e-16 (c_point và c_geo có thể lệch ~1e-16)
    worst = 0.0
    for cls in (0, 1):
        for fi in range(20):
            cvec = [tabs[cls][k][fi] for k in ("cx", "cy", "cz")]
            pvec = [tabs[cls][k][fi] for k in ("px", "py", "pz")]
            qvec = [tabs[cls][k][fi] for k in ("qx", "qy", "qz")]
            for a, b in ((cvec, pvec), (cvec, qvec), (pvec, qvec)):
                worst = max(worst, abs(sum(x * y for x, y in zip(a, b))))
    print(f"max |dot| giữa c,P,Q (kỳ vọng ~1e-16): {worst:.3e}")


if __name__ == "__main__":
    main()
