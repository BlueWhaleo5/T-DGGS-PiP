#!/usr/bin/env python3
"""Đối chiếu ground truth C++ (gt_cli) với shapely/GEOS.

Dùng: python tools/validate_ground_truth.py --gt-cli build/gt_cli [--n 1000000]

shapely.covers == boundary-inclusive, đúng với ngữ nghĩa của engine.
Điểm gồm: đều ngẫu nhiên + điểm bám biên (lệch 0, 1e-k) + đỉnh. GEOS dùng robust
predicates nên khác biệt (nếu có) chỉ được chấp nhận ở điểm lệch < ~1e-13 và phải
được kiểm tra thủ công; mục tiêu Pha 0 là 0 khác biệt.
"""
import argparse
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import shapely
from shapely.geometry import Polygon


def star_ring(rng, n, cx, cy, r, jitter):
    a = np.unique(np.sort(rng.uniform(0, 2 * np.pi, n)))
    rad = r * (1 + jitter * rng.uniform(-1, 1, a.size))
    return np.column_stack([cx + rad * np.cos(a), cy + rad * np.sin(a)])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gt-cli", required=True)
    ap.add_argument("--n", type=int, default=1_000_000)
    ap.add_argument("--vertices", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=1)
    args = ap.parse_args()

    rng = np.random.default_rng(args.seed)
    outer = star_ring(rng, args.vertices, 105.8, 21.0, 0.5, 0.4)  # vùng gần Hà Nội, tọa độ độ
    holes = [star_ring(rng, 64, 105.8 + 0.12 * np.cos(t), 21.0 + 0.12 * np.sin(t), 0.02, 0.3)
             for t in np.linspace(0, 2 * np.pi, 5)[:-1]]
    poly = Polygon(outer, holes)
    assert poly.is_valid, "đa giác sinh ra không hợp lệ"

    # điểm: 60% đều, 40% bám biên
    n_uni = int(args.n * 0.6)
    n_edge = args.n - n_uni
    minx, miny, maxx, maxy = poly.bounds
    uni = np.column_stack([rng.uniform(minx, maxx, n_uni), rng.uniform(miny, maxy, n_uni)])
    rings = [np.asarray(poly.exterior.coords)[:-1]] + [np.asarray(h.coords)[:-1] for h in poly.interiors]
    seg_a = np.vstack([np.roll(r, 0, axis=0) for r in rings])
    seg_b = np.vstack([np.roll(r, -1, axis=0) for r in rings])
    idx = rng.integers(0, len(seg_a), n_edge)
    t = rng.uniform(0, 1, n_edge)[:, None]
    q = seg_a[idx] + t * (seg_b[idx] - seg_a[idx])
    d = seg_b[idx] - seg_a[idx]
    nrm = np.column_stack([-d[:, 1], d[:, 0]]) / np.linalg.norm(d, axis=1, keepdims=True)
    off = (10.0 ** -rng.integers(1, 15, n_edge)) * rng.choice([-1.0, 1.0], n_edge)
    kind = rng.uniform(0, 1, n_edge)
    q = np.where((kind < 0.2)[:, None], q, q + nrm * off[:, None])  # 20%: đúng trên đường thẳng
    q = np.where((kind < 0.1)[:, None], seg_a[idx], q)               # 10%: đúng đỉnh
    pts = np.vstack([uni, q]).astype(np.float64)

    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        with open(td / "poly.txt", "w") as f:
            f.write(f"{len(rings)}\n")
            for r in rings:
                f.write(f"{len(r)}\n")
                for x, y in r:
                    f.write(f"{float(x)!r} {float(y)!r}\n")
        pts.tofile(td / "pts.f64")
        subprocess.run([args.gt_cli, str(td / "poly.txt"), str(td / "pts.f64"), str(td / "out.u8")], check=True)
        mine = np.fromfile(td / "out.u8", dtype=np.uint8).astype(bool)

    shapely.prepare(poly)
    ref = shapely.covers(poly, shapely.points(pts))
    diff = np.flatnonzero(mine != ref)
    print(f"điểm: {len(pts)}, inside(ref)={ref.sum()}, khác biệt={len(diff)}")
    if len(diff):
        for i in diff[:10]:
            print("  ", i, pts[i], "mine=", mine[i], "shapely=", ref[i])
        raise SystemExit(1)
    print("OK: khớp shapely/GEOS 100%")


if __name__ == "__main__":
    main()
