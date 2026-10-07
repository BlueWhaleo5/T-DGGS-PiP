#!/usr/bin/env python3
"""Xuất đa giác từ Natural Earth (shapefile) sang định dạng text của engine.

  python tools/export_ne.py --shp <ne_10m_admin_0_countries.shp> --out <dir> VNM GBR NOR ...
  python tools/export_ne.py --shp <ne_10m_urban_areas.shp> --out <dir> --at -0.1276,51.5072 --name LON_URBAN

Dạng 1 lọc theo mã ADM0_A3 (hoặc ISO_A3). Dạng 2 (--at LON,LAT --name TÊN) lấy bản ghi đầu tiên có hình chứa điểm đó (quy tắc
chẵn-lẻ trên mọi vòng), dùng cho lớp không có mã như vùng đô thị (urban areas). Mỗi vòng (exterior và hole của mọi phần) thành một
"ring"; engine dùng quy tắc chẵn-lẻ nên multipolygon và lỗ đúng tự nhiên. Chỉ dùng pyshp (pip install pyshp).
"""
import argparse
from pathlib import Path

import shapefile  # pyshp


def rings_of(shp):
    pts = shp.points
    parts = list(shp.parts) + [len(pts)]
    rings = [pts[parts[i]:parts[i + 1]] for i in range(len(parts) - 1)]
    rings = [r[:-1] if len(r) > 1 and r[0] == r[-1] else r for r in rings]
    return [r for r in rings if len(r) >= 3]


def contains(rings, x, y):
    inside = False
    for r in rings:
        n = len(r)
        for i in range(n):
            (x1, y1), (x2, y2) = r[i], r[(i + 1) % n]
            if (y1 > y) != (y2 > y) and x < x1 + (y - y1) * (x2 - x1) / (y2 - y1):
                inside = not inside
    return inside


def write(out, name, rings):
    with open(out / f"{name}.txt", "w") as f:
        f.write(f"{len(rings)}\n")
        for r in rings:
            f.write(f"{len(r)}\n")
            for x, y in r:
                f.write(f"{x!r} {y!r}\n")
    print(f"{name}: {len(rings)} vòng, {sum(len(r) for r in rings)} đỉnh")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--shp", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--at", help="LON,LAT: lấy bản ghi có hình chứa điểm này (cần --name)")
    ap.add_argument("--name", help="tên tệp ra (không đuôi) khi dùng --at")
    ap.add_argument("codes", nargs="*", help="ADM0_A3 (VD: VNM NOR IDN)")
    args = ap.parse_args()

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    sf = shapefile.Reader(args.shp, encoding="utf-8")
    if args.at:
        if not args.name:
            ap.error("--at cần --name")
        x, y = (float(v) for v in args.at.split(","))
        for shp in sf.shapes():
            b = shp.bbox
            if b[0] <= x <= b[2] and b[1] <= y <= b[3] and contains(rings_of(shp), x, y):
                write(out, args.name, rings_of(shp))
                return
        raise SystemExit(f"Không có bản ghi nào chứa điểm {x},{y}")

    fields = [f[0] for f in sf.fields[1:]]
    a3 = fields.index("ADM0_A3") if "ADM0_A3" in fields else fields.index("ISO_A3")
    wanted = set(args.codes)
    found = set()
    for rec, shp in zip(sf.records(), sf.shapes()):
        code = rec[a3]
        if code not in wanted:
            continue
        write(out, code, rings_of(shp))
        found.add(code)
    missing = wanted - found
    if missing:
        print("Không tìm thấy:", ", ".join(sorted(missing)))


if __name__ == "__main__":
    main()
