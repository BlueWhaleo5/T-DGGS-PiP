#!/usr/bin/env python3
"""Đo hiệu năng phía Python của Pha 6 (một luồng trừ mục GIL). Ghi bảng ra stdout và JSON (--out).

    python tools/phase6_bench.py --out docs/results/phase6_bench.json

  A. một đa giác (VNM, ~/pip_data/VNM.txt như E7 của Pha 5, res 9, 10M điểm đều trong hộp bao): join() và contains() qua Python
  B. nhiều đa giác: ASEAN (11 nước Natural Earth 50m, res 8, 10M điểm trong hộp bao Đông Nam Á) và mọi nước (res 7, 10M điểm
     đều trên toàn cầu) — thời gian dựng, bộ nhớ, ứng viên/điểm, phân rã thời gian lọc / mã hóa / truy vấn
  C. GIL: 1, 2, 4 luồng Python cùng join (mỗi luồng một phần dữ liệu) trên CÙNG một chỉ mục
  D. pipeline.py trên file mẫu 2M dòng: thời gian từng bước
Thông lượng lấy lần nhanh nhất trong --reps lượt (như Pha 5). Không chạy việc nặng khác song song.
"""
from __future__ import annotations

import argparse
import json
import sys
import threading
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "python"))
import pipeline as pl  # noqa: E402

import pip_engine as pe  # noqa: E402


def best(f, reps):
    t = []
    for _ in range(reps):
        t0 = time.perf_counter()
        r = f()
        t.append(time.perf_counter() - t0)
    return min(t), r


def section_a(n, reps, out):
    poly = pe.load_txt(Path.home() / "pip_data" / "VNM.txt")
    idx = pe.PolygonIndex.build([poly], 9, names=["VNM"])
    x0, y0, x1, y1 = idx.info(0)["bbox"]
    rng = np.random.default_rng(1)
    lon, lat = rng.uniform(x0, x1, n), rng.uniform(y0, y1, n)
    idx.join(lon, lat)
    idx.reset_stats()
    tj, (pt, _) = best(lambda: idx.join(lon, lat), reps)
    tc, mask = best(lambda: idx.contains(0, lon, lat), reps)
    s = idx.stats()
    calls = s["calls"]
    r = {"n": n, "vertices": idx.info(0)["n_vertices"], "join_mpts": n / tj / 1e6, "contains_mpts": n / tc / 1e6,
         "pairs": int(len(pt)), "same": bool(mask.sum() == len(pt)),
         "share_filter": s["seconds_filter"] / s["seconds_total"], "share_encode": s["seconds_encode"] / s["seconds_total"],
         "share_query": s["seconds_query"] / s["seconds_total"], "share_sample": s["seconds_sample"] / s["seconds_total"],
         "calls": calls}
    print(f"A  VNM res 9, {n:,} điểm: join {r['join_mpts']:.1f} Mpts/s, contains {r['contains_mpts']:.1f} Mpts/s; "
          f"lọc {r['share_filter']:.0%} mã hóa {r['share_encode']:.0%} truy vấn {r['share_query']:.0%} mẫu {r['share_sample']:.0%}")
    out["A"] = r
    return idx, lon, lat


def section_b(n, reps, out):
    out["B"] = []
    for label, codes, res, box in (("ASEAN", pl.ASEAN, 8, (92.0, -11.0, 141.0, 28.5)), ("mọi nước", None, 7, (-180, -90, 180, 90))):
        polys, names = pe.load_natural_earth(pl.DEFAULT_SHP, codes)
        t0 = time.perf_counter()
        idx = pe.PolygonIndex.build(polys, res, names=names)
        tb = time.perf_counter() - t0
        rng = np.random.default_rng(2)
        lon = rng.uniform(box[0], box[2], n)
        lat = np.degrees(np.arcsin(rng.uniform(np.sin(np.radians(box[1])), np.sin(np.radians(box[3])), n)))  # đều theo diện tích
        idx.join(lon, lat)
        idx.reset_stats()
        tj, (pt, _) = best(lambda: idx.join(lon, lat), reps)
        s = idx.stats()
        tot = s["seconds_total"]
        r = {"label": label, "polygons": len(idx), "vertices": int(sum(idx.info(i)["n_vertices"] for i in range(len(idx)))),
             "res": res, "build_s": tb, "memory_mb": idx.memory_bytes / 1e6, "n": n, "join_mpts": n / tj / 1e6,
             "pairs": int(len(pt)), "candidates_per_point": s["candidates"] / s["points"],
             "share_filter": s["seconds_filter"] / tot, "share_encode": s["seconds_encode"] / tot,
             "share_query": s["seconds_query"] / tot, "share_sample": s["seconds_sample"] / tot,
             "stage1_ratio": s["stage1_ratio"], "fallback_ratio": s["fallback_ratio"], "sample_mismatch": s["sample_mismatch"]}
        print(f"B  {label}: {r['polygons']} đa giác ({r['vertices']:,} đỉnh), res {res}, dựng {tb:.1f} s, {r['memory_mb']:.0f} MB; "
              f"join {r['join_mpts']:.1f} Mpts/s, {r['candidates_per_point']:.2f} ứng viên/điểm, {r['pairs']:,} cặp; "
              f"lọc {r['share_filter']:.0%} mã hóa {r['share_encode']:.0%} truy vấn {r['share_query']:.0%}; tự kiểm lệch {r['sample_mismatch']}")
        out["B"].append(r)


def section_c(idx, lon, lat, reps, out):
    out["C"] = []
    base = None
    for k in (1, 2, 4):
        parts = np.array_split(np.arange(len(lon)), k)
        chunks = [(np.ascontiguousarray(lon[p]), np.ascontiguousarray(lat[p])) for p in parts]

        def run():
            th = [threading.Thread(target=idx.join, args=c) for c in chunks]
            for t in th:
                t.start()
            for t in th:
                t.join()

        t, _ = best(run, reps)
        mpts = len(lon) / t / 1e6
        base = base or mpts
        print(f"C  {k} luồng Python: {mpts:.1f} Mpts/s (×{mpts / base:.2f})")
        out["C"].append({"threads": k, "mpts": mpts, "speedup": mpts / base})


def section_d(sample, out):
    if not Path(sample).exists():
        pl.make_sample(sample, 2_000_000)
    polys = pl.load_polygons(None, pl.ASEAN)
    _, rep = pl.run(sample, polys, res=8, batch=1_000_000, out=Path(sample).with_name("phase6_joined.parquet"),
                    log=lambda s: None)
    r = {"rows_in": rep.clean.rows_in, "rows_out": rep.clean.rows_out, "pairs": rep.pairs, "steps": rep.steps,
         "dropped": {"nan": rep.clean.dropped_nan, "domain": rep.clean.dropped_domain, "duplicate": rep.clean.dropped_duplicate}}
    print("D  pipeline 2M dòng: " + ", ".join(f"{k} {v:.2f} s" for k, v in rep.steps.items()) + f"; {rep.pairs:,} cặp")
    out["D"] = r


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--n", type=int, default=10_000_000)
    ap.add_argument("--reps", type=int, default=3)
    ap.add_argument("--sample", default=str(Path.home() / "pip_phase6" / "sample_points.parquet"))
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = {"simd": pe.simd_level(), "version": pe.__version__}
    idx, lon, lat = section_a(a.n, a.reps, out)
    section_c(idx, lon, lat, a.reps, out)
    section_b(a.n, a.reps, out)
    section_d(a.sample, out)
    if a.out:
        Path(a.out).write_text(json.dumps(out, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
