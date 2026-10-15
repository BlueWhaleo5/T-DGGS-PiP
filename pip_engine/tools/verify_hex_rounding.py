"""Chứng minh bằng máy (số hữu tỉ chính xác) rằng phép làm tròn ô của libh3 là "tâm lục giác gần nhất" (§19.6).

_hex2dToCoordIJK (libh3 v4.1.0, src/h3lib/lib/coordijk.c, lấy từ DGGRID) đưa điểm (x, y) của góc phần tư thứ nhất về hệ xiên
x2 = y / sin60, x1 = x + x2 / 2, tách phần nguyên m1, m2 và phần lẻ (r1, r2) ∈ [0, 1)², rồi chọn một trong bốn góc ô thoi
(m1 + di, m2 + dj), di, dj ∈ {0, 1}, bằng một cây so sánh tuyến tính (chép ở LEAVES dưới đây, đúng thứ tự nhánh của mã C).

Trong lưới tam giác của các tâm lục giác, điểm thuộc một ô thoi (hai tam giác đều) luôn có tâm gần nhất là một trong bốn góc ô thoi
(tính chất Delaunay của lưới tam giác), với khoảng cách bình phương tới góc (a, b) trong hệ xiên:
    d(a, b) = (r1 − a)² − (r1 − a)(r2 − b) + (r2 − b)².
Mỗi lá của cây là giao của ô thoi với các nửa mặt phẳng — một đa giác lồi. Tập điểm mà góc C gần nhất (ô Voronoi ∩ ô thoi) cũng lồi,
nên lá được chứng minh đúng khi MỌI ĐỈNH của bao đóng lá thỏa d(C) ≤ d(góc khác) — kiểm bằng phân số chính xác. Ranh giới (bằng nhau)
chỉ có độ đo không; ở đó hai tâm cùng gần nhất và hộp ô của cả hai đều chứa điểm.

Phần gập về các góc phần tư khác (x < 0, y < 0) là phép đối xứng gương của chính lưới (tâm (i − j/2, j·sin60): đổi dấu x hoặc y vẫn
cho tâm lưới), nên giữ tính "gần nhất"; mã C của phép gập được kiểm riêng bằng test C++ H3Geometry.Hex2dRoundingIsNearestCenter.

Chạy: python tools/verify_hex_rounding.py  (chỉ thư viện chuẩn). Thoát mã 0 nếu mọi lá đúng.
"""
from fractions import Fraction as Fr
import sys

H = Fr(1, 2)
T1, T2 = Fr(1, 3), Fr(2, 3)

# Nửa mặt phẳng (a, b, c): a·r1 + b·r2 <= c (bao đóng; chặt hay không chặt không ảnh hưởng đỉnh của bao đóng).
def lt(a, b, c):  # a r1 + b r2 < c
    return (Fr(a), Fr(b), Fr(c))


def ge(a, b, c):  # a r1 + b r2 >= c  <=>  -a r1 - b r2 <= -c
    return (-Fr(a), -Fr(b), -Fr(c))


# Các lá của cây so sánh trong _hex2dToCoordIJK (coordijk.c dòng "if (r1 < 0.5L)" trở xuống), mỗi lá: (tên, [nửa mặt phẳng], (di, dj)).
LEAVES = [
    # r1 < 1/2, r1 < 1/3
    ("A: r2 < (1+r1)/2", [lt(1, 0, T1), lt(-H, 1, H)], (0, 0)),
    ("B: r2 >= (1+r1)/2", [lt(1, 0, T1), ge(-H, 1, H)], (0, 1)),
    # 1/3 <= r1 < 1/2: j = (r2 < 1 - r1) ? m2 : m2 + 1; i = (1 - r1 <= r2 && r2 < 2 r1) ? m1 + 1 : m1
    ("C1: r2 < 1-r1", [ge(1, 0, T1), lt(1, 0, H), lt(1, 1, 1)], (0, 0)),
    ("C2: 1-r1 <= r2 < 2r1", [ge(1, 0, T1), lt(1, 0, H), ge(1, 1, 1), lt(-2, 1, 0)], (1, 1)),
    ("C3: r2 >= 1-r1, r2 >= 2r1", [ge(1, 0, T1), lt(1, 0, H), ge(1, 1, 1), ge(-2, 1, 0)], (0, 1)),
    # 1/2 <= r1 < 2/3: j = (r2 < 1 - r1) ? m2 : m2 + 1; i = (2 r1 - 1 < r2 && r2 < 1 - r1) ? m1 : m1 + 1
    ("D1: 2r1-1 < r2 < 1-r1", [ge(1, 0, H), lt(1, 0, T2), lt(1, 1, 1), ge(-2, 1, -1)], (0, 0)),
    ("D2: r2 < 1-r1, r2 <= 2r1-1", [ge(1, 0, H), lt(1, 0, T2), lt(1, 1, 1), lt(-2, 1, -1)], (1, 0)),
    ("D3: r2 >= 1-r1", [ge(1, 0, H), lt(1, 0, T2), ge(1, 1, 1)], (1, 1)),
    # r1 >= 2/3
    ("E1: r2 < r1/2", [ge(1, 0, T2), lt(-H, 1, 0)], (1, 0)),
    ("E2: r2 >= r1/2", [ge(1, 0, T2), ge(-H, 1, 0)], (1, 1)),
]


def clip(poly, hp):
    """Sutherland–Hodgman: giữ phần của đa giác lồi thỏa a x + b y <= c."""
    a, b, c = hp
    out = []
    n = len(poly)
    for k in range(n):
        p, q = poly[k], poly[(k + 1) % n]
        fp, fq = a * p[0] + b * p[1] - c, a * q[0] + b * q[1] - c
        if fp <= 0:
            out.append(p)
        if (fp < 0 < fq) or (fq < 0 < fp):
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    return out


def d2(r1, r2, a, b):
    u, v = r1 - a, r2 - b
    return u * u - u * v + v * v


def main():
    square = [(Fr(0), Fr(0)), (Fr(1), Fr(0)), (Fr(1), Fr(1)), (Fr(0), Fr(1))]
    corners = [(0, 0), (1, 0), (0, 1), (1, 1)]
    ok = True
    area_total = Fr(0)
    for name, hps, corner in LEAVES:
        poly = square
        for hp in hps:
            poly = clip(poly, hp)
        area = abs(sum(poly[k][0] * poly[(k + 1) % len(poly)][1] - poly[(k + 1) % len(poly)][0] * poly[k][1] for k in range(len(poly)))) / 2 if poly else Fr(0)
        area_total += area
        bad = [(v, c) for v in poly for c in corners if d2(v[0], v[1], *corner) > d2(v[0], v[1], *c)]
        status = "đúng" if not bad else f"SAI tại {bad[:2]}"
        print(f"  lá {name:28s} -> góc {corner}: {len(poly)} đỉnh, diện tích {area}  {status}")
        ok &= not bad
    print(f"tổng diện tích các lá = {area_total} (phải bằng 1: các lá phủ kín ô thoi)")
    ok &= area_total == 1
    print("KẾT LUẬN:", "mọi lá chọn đúng tâm gần nhất" if ok else "CÓ LÁ SAI")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
