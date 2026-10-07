#!/usr/bin/env python3
"""Sinh src/tables.rs từ header C++ của pip_engine (bảng mặt icosahedron của H3 và hệ số sin/cos).

Đọc thẳng từ header C++ để hai bản dùng CÙNG các số double: mỗi literal được đọc thành float của Python (gần nhất, như trình
biên dịch C++) rồi ghi lại bằng repr (chuỗi ngắn nhất đọc lại đúng số đó), nên rustc đọc ra đúng từng bit như g++.

Dùng: python3 tools/gen_tables.py [đường_dẫn_pip_engine]   (mặc định ../pip_engine cạnh thư mục này)
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent.parent
SRC = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE.parent / "pip_engine"
NUM = re.compile(r"[-+]?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")


def body_of(text: str, name: str) -> str:
    """Phần giữa cặp ngoặc nhọn ngoài cùng sau `name ... =`."""
    i = text.index(name)
    i = text.index("=", i)
    i = text.index("{", i)
    depth, j = 0, i
    while True:
        if text[j] == "{":
            depth += 1
        elif text[j] == "}":
            depth -= 1
            if depth == 0:
                return text[i + 1 : j]
        j += 1


def numbers(s: str) -> list:
    return [float(x) for x in NUM.findall(s)]


def scalar(text: str, name: str) -> float:
    m = re.search(name + r"\s*=\s*(" + NUM.pattern + r")\s*;", text)
    if not m:
        raise SystemExit(f"không thấy {name}")
    return float(m.group(1))


def lit(x: float) -> str:
    r = repr(x)
    return r if ("." in r or "e" in r or "inf" in r or "nan" in r) else r + ".0"


def main() -> None:
    faces = (SRC / "include/pip/dggs/h3_face_tables.hpp").read_text(encoding="utf-8")
    coeffs = (SRC / "include/pip/dggs/sincos_coeffs.hpp").read_text(encoding="utf-8")

    tab = numbers(body_of(faces, "kTab[2][9][20]"))
    if len(tab) != 2 * 9 * 20:
        raise SystemExit(f"kTab: {len(tab)} số, cần 360")
    scale = numbers(body_of(faces, "kScale[16]"))
    if len(scale) != 16:
        raise SystemExit(f"kScale: {len(scale)} số, cần 16")
    sin_p = numbers(body_of(coeffs, "kSinP[6]"))
    cos_p = numbers(body_of(coeffs, "kCosP[6]"))
    if len(sin_p) != 6 or len(cos_p) != 6:
        raise SystemExit("kSinP / kCosP phải có 6 hệ số")

    out = []
    out.append("// SINH TỰ ĐỘNG bởi tools/gen_tables.py từ pip_engine/include/pip/dggs/{h3_face_tables.hpp, sincos_coeffs.hpp}")
    out.append("// — không sửa tay. Dữ liệu bảng mặt: Copyright Uber Technologies, Inc., Apache License 2.0 (uber/h3 v4.1.0).")
    out.append("")
    out.append("/// FACE_TAB[lớp][thành_phần][mặt]: lớp 0 = Class II (res chẵn), 1 = Class III (res lẻ);")
    out.append("/// thành phần 0..2 = c (tâm mặt), 3..5 = P, 6..8 = Q. Bố cục SoA để gather theo chỉ số mặt.")
    out.append("pub static FACE_TAB: [[[f64; 20]; 9]; 2] = [")
    for c in range(2):
        out.append("    [")
        for r in range(9):
            row = tab[(c * 9 + r) * 20 : (c * 9 + r + 1) * 20]
            out.append("        [" + ", ".join(lit(x) for x in row) + "],")
        out.append("    ],")
    out.append("];")
    out.append("")
    out.append("/// S_res = sqrt(7)^res / RES0_U_GNOMONIC.")
    out.append("pub const SCALE: [f64; 16] = [" + ", ".join(lit(x) for x in scale) + "];")
    out.append("")
    out.append("// Thu hẹp miền Cody-Waite: x = k*(pi/2) + r, k = round(x * 2/pi), r = x - k*Hi - k*Mid - k*Lo.")
    for name, rust in (("kTwoOverPi", "TWO_OVER_PI"), ("kPio2Hi", "PIO2_HI"), ("kPio2Mid", "PIO2_MID"), ("kPio2Lo", "PIO2_LO")):
        out.append(f"pub const {rust}: f64 = {lit(scalar(coeffs, name))};")
    out.append("/// sin r = r + r*t*P(t), t = r*r.")
    out.append("pub const SIN_P: [f64; 6] = [" + ", ".join(lit(x) for x in sin_p) + "];")
    out.append("/// cos r = 1 - t/2 + t*t*P(t).")
    out.append("pub const COS_P: [f64; 6] = [" + ", ".join(lit(x) for x in cos_p) + "];")
    out.append("")
    dst = HERE / "src/tables.rs"
    dst.write_text("\n".join(out), encoding="utf-8", newline="\n")
    print(f"đã ghi {dst} ({len(tab)} + {len(scale)} + {len(sin_p) + len(cos_p) + 4} hằng)")


if __name__ == "__main__":
    main()
