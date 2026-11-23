#!/usr/bin/env python3
"""Generate every measured number, table and plot of the paper from the canonical benchmark.

    python latex/scripts/sync_results.py            # reads pip_engine/docs/results/benchmark/, .../nyc/ and .../nesting/
    python latex/scripts/sync_results.py --check    # exit 1 if latex/generated/ is stale w.r.t. the data

Outputs (latex/generated/, never edit by hand):
    results.tex          \\R{key} macros; the key list with descriptions is the comment column of that file
    tab_throughput.tex   single-thread throughput per country and workload
    tab_resolution.tex   resolution trade-off (VNM)
    tab_onthefly.tex     on-the-fly / pre-indexed latency (Juhász's metrics)
    tab_nyc.tex          multi-polygon join on NYC taxi points vs S2ShapeIndex (tools/nyc_bench, spec §26 / §28 / §29); keys nyc.*
    tab_nesting.tex      wrong pairs of the cellToParent shortcut on stored res-15 cells per cell classification (tools/nesting_probe,
                         spec §29.5); keys nest.*
    fig_throughput.pdf   throughput of every method per workload (one dot per country)
    fig_threads.pdf      multi-thread scaling

All ratios reuse the functions of pip_engine/python/report_benchmark.py and report_juhasz.py, i.e. the same definitions as the
benchmark README. A missing key renders as a red ??key in the PDF.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
LATEX = HERE.parent
ROOT = LATEX.parent / "pip_engine"
BENCH = ROOT / "docs" / "results" / "benchmark"
NYC = ROOT / "docs" / "results" / "nyc"
NESTING = ROOT / "docs" / "results" / "nesting"
GEN = LATEX / "generated"
sys.path.insert(0, str(ROOT / "python"))
import report_benchmark as rb  # noqa: E402
import report_juhasz as rj  # noqa: E402
import report_style as rs  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

WL = {"uniform": "bbox", "inside": "inside", "boundary": "boundary"}  # workload in the CSV -> key part
WL_NAME = {"uniform": "Uniform in bounding box", "inside": "Uniform inside polygon", "boundary": "Near boundary"}
RATIOS = {
    "tri_div_juh": "Tri-State / Juhasz (hash table as in the paper)",
    "tri_div_juh_t": "Tri-State / Juhasz (tuned key-only table)",
    "tri_div_geos": "Tri-State / GEOS PreparedGeometry",
    "tri_div_s2": "Tri-State / S2ShapeIndex SI1 (S2Point precomputed)",
    "tri_div_flat": "Tri-State / Tri-State without coarse raster",
    "flat_div_juh_t": "Tri-State without coarse raster / Juhasz tuned",
    "juh_t_div_juh": "Juhasz tuned / Juhasz as in the paper",
}
NAME = {"tristate": "Tri-State", "tristate_flat": "Tri-State (no coarse)", "juhasz": "Juhász (paper table)",
        "juhasz_tuned": "Juhász (tuned table)", "geos": "GEOS prepared", "s2_si1": "S2ShapeIndex SI1"}
COL = {"tristate": "tri", "tristate_flat": "tri_flat", "juhasz": "juh", "juhasz_tuned": "juh_t", "geos": "geos", "s2_si1": "s2"}
COLOR = {k: rs.THEMES["light"]["series"][rs.SLOT[k]] for k in COL}  # same entity colours as the benchmark report
INK, INK2, GRID, BASE = (rs.THEMES["light"][k] for k in ("ink", "ink2", "grid", "base"))


def f2(v: float) -> str:
    return f"{v:.2f}"


def mb(b: float) -> str:
    return f"{b / 1e6:.2f}" if b < 1e7 else f"{b / 1e6:.1f}" if b < 1e8 else f"{b / 1e6:.0f}"


def stats(out, key, s: pd.Series, desc: str, fmt=f2) -> None:
    s = s.dropna()
    if len(s):
        out += [(f"{key}.med", fmt(s.median()), f"{desc}, median of {len(s)}"), (f"{key}.min", fmt(s.min()), "min"),
                (f"{key}.max", fmt(s.max()), "max"), (f"{key}.below1", str(int((s < 1).sum())), "count < 1")]


# ------------------------------------------------------------------------------------------------------------ macros
def macros(df, t, t2, t3, jz) -> list[tuple[str, str, str]]:
    out: list[tuple[str, str, str]] = []
    for wl, w in WL.items():
        q = t[t.workload == wl]
        if not len(q):
            continue
        for col, desc in RATIOS.items():
            stats(out, f"{col}.{w}", q[col], f"{desc}, {wl}")
        stats(out, f"tri.{w}", q.tri, f"Tri-State Mpts/s, 1 thread, {wl}", lambda v: f"{v:.1f}")
        stats(out, f"juh_t.{w}", q.juh_t, f"Juhasz tuned Mpts/s, 1 thread, {wl}", lambda v: f"{v:.1f}")
        stats(out, f"juh_err.{w}", 100 * q.juh_err, f"Juhasz error (%), {wl}", lambda v: f"{v:.3g}")
        stats(out, f"s2_err.{w}", 100 * q.s2_err, f"S2 SI1 points differing from the planar predicate (%), {wl}", lambda v: f"{v:.2g}")
        s1 = df[(df.experiment == "bench") & (df.method == "tristate") & (df.workload == wl)].stage1_resolved_ratio
        stats(out, f"s1.{w}", 100 * pd.to_numeric(s1, errors="coerce"), f"% of boundary-path points resolved by Stage-1 masks, {wl}",
              lambda v: f"{v:.2g}")
        out.append((f"inside_frac.{w}.med", f"{100 * q.inside.median():.0f}", f"% of points inside, {wl}, median"))
        if len(t3):
            for m, name in (("tristate", "tri"), ("juhasz_tuned", "juh_t"), ("geos", "geos")):
                r = t3[(t3.workload == wl) & (t3.method == m) & (t3.threads == t3.threads.max())]
                if len(r):
                    out += [(f"{name}_mt.{w}.mpts", f"{float(r.mpts.iloc[0]):.0f}", f"{m} Mpts/s at max threads, {wl}, median"),
                            (f"{name}_mt.{w}.speedup", f"{float(r.speedup.iloc[0]):.1f}", f"{m} speed-up max threads vs 1 thread")]
            r = t3[(t3.workload == wl) & (t3.method == "juhasz_tuned") & (t3.threads == t3.threads.max())]
            if len(r):
                out.append((f"tri_div_juh_t_mt.{w}.med", f2(float(r.tri_div.iloc[0])), f"Tri / Juhasz tuned at max threads, {wl}"))
    b = t[t.workload == "uniform"]
    out += [("tri_ram.min", mb(b.tri_ram.min()), "Tri-State index MB, min over countries"),
            ("tri_ram.max", mb(b.tri_ram.max()), "Tri-State index MB, max"),
            ("juh_ram.min", mb(b.juh_ram.min()), "Juhasz (paper) table MB, min"), ("juh_ram.max", mb(b.juh_ram.max()), "max"),
            ("juh_t_ram.min", mb(b.juh_t_ram.min()), "Juhasz tuned table MB, min"), ("juh_t_ram.max", mb(b.juh_t_ram.max()), "max"),
            ("geos_ram.min", mb(b.geos_ram.min()), "GEOS prepared geometry MB (heap growth), min"), ("geos_ram.max", mb(b.geos_ram.max()), "max"),
            ("s2_ram.min", mb(b.s2_ram.min()), "S2 SI1 MB (heap growth: S2Polygon + index), min"), ("s2_ram.max", mb(b.s2_ram.max()), "max"),
            ("threads.max", str(int(t3.threads.max())) if len(t3) else "?", "max thread count")]
    bt = df[(df.experiment == "bench") & (df.method == "tristate") & (df.workload == "uniform")].groupby("polygon").build_seconds.first()
    out += [("build_s.min", f"{bt.min():.2f}", "Tri-State build seconds (1 thread), min"), ("build_s.max", f"{bt.max():.2f}", "max")]
    for res in sorted(t2.res.unique()):
        for m, n in (("tristate", "tri"), ("juhasz", "juh"), ("juhasz_tuned", "juh_t")):
            r = t2[(t2.method == m) & (t2.res == res)]
            if len(r):
                r = r.iloc[0]
                out += [(f"vnm.{n}.r{res}.mb", mb(r.ram_bytes), f"VNM res {res} {m} memory MB"),
                        (f"vnm.{n}.r{res}.bbox", f"{r.uniform_mpts:.1f}", "Mpts/s uniform"),
                        (f"vnm.{n}.r{res}.err", f"{100 * r.uniform_err:.3g}", "error % uniform"),
                        (f"vnm.{n}.r{res}.berr", f"{100 * r.boundary_err:.3g}", "error % near boundary")]
    ex = df[~df.method.str.startswith("juhasz") & ~df.method.str.startswith("s2_")]  # S2: geodesic edges, another model
    distinct, evals = rb.point_counts(df)
    out += [("exact_errors", str(int((ex.fp + ex.fn).sum())), "misclassified points of all exact methods"),
            ("geos_mismatch", str(int(ex.vs_geos_mismatch.fillna(0).sum())), "points differing from GEOS, exact methods"),
            ("geos_rows", str(int(ex.vs_geos_mismatch.notna().sum())), "rows cross-checked against GEOS"),
            ("points_distinct_m", f"{distinct / 1e6:.0f}", "distinct points (millions)"),
            ("points_eval_m", f"{evals / 1e6:.0f}", "point evaluations (millions)"),
            ("countries", str(t.polygon.nunique()), "number of countries"),
            ("canary_ghz", f"{df.canary_ghz[df.threads == 1].median():.2f}", "estimated core clock, single-thread rows (GHz)"),
            ("canary_ghz_mt", f"{df.canary_ghz[df.threads > 1].median():.2f}", "estimated core clock, multi-thread rows (GHz)")]
    one = df[(pd.to_numeric(df.threads, errors="coerce") == 1) & df.experiment.isin(["bench", "bench_res"])]
    if "throughput_q1" in one:
        rel = 100 * (one.throughput_q3 - one.throughput_q1) / one[rb.T]
        out += [("rounds", str(int(one.rounds.max())), "rotated rounds per measurement (canonical run)"),
                ("disp.bench.med", f"{rel.median():.1f}", "% interquartile range / median, single-thread rows of bench + bench_res: median"),
                ("disp.bench.p90", f"{rel.quantile(0.9):.1f}", "90th percentile"), ("disp.bench.max", f"{rel.max():.0f}", "max"),
                ("disp.bench.rows", str(len(rel)), "rows")]
    out += [("clock.flag.bench", str(int((one.note.fillna("") != "").sum())), "single-thread canonical rows whose clock moved > 15% during the measurement"),
            ("canary.min", f"{one.canary_ghz.min():.2f}", "estimated core clock, single-thread canonical rows: min (GHz)"),
            ("canary.max", f"{one.canary_ghz.max():.2f}", "max")]
    rep = rb.repeatability(df)
    if len(rep):
        out += [("rep.med", f2(rep.median()), f"same 1-thread config measured twice in one run: ratio, median of {len(rep)} pairs"),
                ("rep.min", f2(rep.min()), "min"), ("rep.max", f2(rep.max()), "max"), ("rep.pairs", str(len(rep)), "pairs")]
    if len(jz):
        key = ["scenario", "polygon", "res", "n_points", "threads"]
        g = jz.pivot_table(index=key, columns="method", values=["onfly", "onfly1", "enc_rate"])
        for th, name in ((1, "1"), (int(jz.threads.max()), "mt")):
            s = g.xs(th, level="threads")
            out += [(f"otf.geos_wins_split.{name}", str(int((s[("onfly", "geos")] < s[("onfly", "tristate")]).sum())),
                     f"on-the-fly ({th} thr): configs where GEOS beats Tri-State, separate build"),
                    (f"otf.geos_wins_onecall.{name}", str(int((s[("onfly", "geos")] < s[("onfly1", "tristate")]).sum())),
                     f"on-the-fly ({th} thr): configs where GEOS beats Tri-State, one call"),
                    (f"otf.configs.{name}", str(len(s)), "on-the-fly configurations")]
        s1 = g.xs(1, level="threads")
        stats(out, "enc.vec", s1[("enc_rate", "tristate")], "vectorised H3 encode rate (M/s)", lambda v: f"{v:.0f}")
        stats(out, "enc.libh3", s1[("enc_rate", "juhasz_h3")], "libh3 latLngToCell encode rate (M/s)", lambda v: f"{v:.1f}")
        stats(out, "enc.speedup", s1[("enc_rate", "tristate")] / s1[("enc_rate", "juhasz_h3")], "vectorised / libh3 encode rate",
              lambda v: f"{v:.0f}")
        out.append(("clock.flag.otf", str(int((jz[jz.threads == 1].note.fillna("") != "").sum())),
                    "single-thread on-the-fly rows whose clock moved > 15% during the measurement"))
        lon = jz[(jz.scenario == "urban") & (jz.threads == 1) & (jz.method == "juhasz")].sort_values("res").iloc[0]
        out += [("london.res", str(int(lon.res)), "London urban: finest-coarse res used"),
                ("london.missed", f"{int(lon.missed):,}", "Juhasz missed points"), ("london.extra", f"{int(lon.extra):,}", "extra points"),
                ("london.true", f"{int(lon.vector_matched):,}", "true inside points")]
    return out


def adaptive_macros() -> list[tuple[str, str, str]]:
    """Spec §27.7: Level 2 with the same bounding-box prefilter on both sides (adaptive.csv, kind l2). Ratio = Tri-State throughput /
    tuned Juhasz throughput (= Juhasz time / Tri-State time): below 1 means Tri-State is slower."""
    p = BENCH / "adaptive.csv"
    if not p.exists():
        return []
    a = pd.read_csv(p)
    a = a[a.kind == "l2"]
    if not len(a):
        return []
    key = ["scenario", "polygon", "res", "n_points", "threads"]
    g = a.pivot_table(index=key, columns="method", values="seconds")
    w = a[a.method == "juhasz_tuned_join_bbox"].groupby(key)[["missed", "extra"]].sum().sum(axis=1)
    out: list[tuple[str, str, str]] = []
    for th, suf in ((1, ""), (int(a.threads.max()), "_mt")):
        s = g.xs(th, level="threads")
        for name, tri, juh, desc in (("join", "tri_join_bbox", "juhasz_tuned_join_bbox", "both bbox-prefiltered, cells precomputed, join only"),
                                     ("fused", "tri_fused_bbox", "juhasz_tuned_fused_bbox", "both bbox-prefiltered, raw lon/lat, encoding timed"),
                                     ("pure", "tri_join_nobbox", "juhasz_tuned_join", "cell ids only, no bbox filter on either side (§30)")):
            r = s[juh] / s[tri]
            out += [(f"l2fair.{name}{suf}.min", f2(r.min()), f"§27.7 Tri-State / tuned Juhasz throughput, {desc}, {th} thr: min of {len(r)}"),
                    (f"l2fair.{name}{suf}.max", f2(r.max()), "max"), (f"l2fair.{name}{suf}.below1", str(int((r < 1).sum())), "count < 1")]
    w1 = w.xs(1, level="threads")
    out += [("l2fair.configs", str(len(w1)), "§27.7 configurations"),
            ("l2fair.juh_wrong.min", f"{int(w1.min()):,}", "§27.7 tuned Juhasz (prefiltered): missed + extra points, min"),
            ("l2fair.juh_wrong.max", f"{int(w1.max()):,}", "max")]
    return out


# ------------------------------------------------------------------------------------------------------------ NYC (§26, §28)
NYC_LAYERS = ["boroughs", "neighborhoods", "census"]
NYC_NAME = {"boroughs": "Boroughs", "neighborhoods": "Neighborhoods", "census": "Census blocks"}


def nyc_load() -> tuple[pd.DataFrame, dict]:
    """results.csv of tools/nyc_bench plus (polygons, vertices) per layer parsed from log.txt."""
    import re
    if not (NYC / "results.csv").exists():
        return pd.DataFrame(), {}
    df = pd.read_csv(NYC / "results.csv")
    meta = {}
    for m in re.finditer(r"== (\w+): (\d+) \S+ \S+, (\d+) ", (NYC / "log.txt").read_text(encoding="utf-8")):
        meta[m.group(1)] = (int(m.group(2)), int(m.group(3)))
    return df, meta


def nyc_get(df, layer, method, res=None) -> pd.Series:
    q = df[(df.layer == layer) & (df.method == method)]
    if res is not None:
        q = q[q.res == res]
    return q.iloc[0]


def nyc_best_res(df, layer) -> int:
    q = df[(df.layer == layer) & (df.method == "tristate_shared")]
    return int(q.loc[q.throughput_mpts.idxmax()].res)


def nyc_truth_m() -> str:
    import re
    m = re.search(r"truth_points=(\d+)", (NYC / "env.txt").read_text(encoding="utf-8")) if (NYC / "env.txt").exists() else None
    return f"{int(m.group(1)) / 1e6:g}" if m else "?"


def nyc_macros(df, meta) -> list[tuple[str, str, str]]:
    out: list[tuple[str, str, str]] = []
    if not len(df):
        return out
    m1 = lambda b: f"{b / 1e6:.0f}" if b >= 1e8 else f"{b / 1e6:.1f}"  # noqa: E731  (MB)
    sp = lambda v: f"{v:.1f}"  # noqa: E731  (speed-up)
    best_div = []
    ratios: list[tuple[float, ...]] = []  # §29, per (layer, res): raw, heap, build, stored-cell gain, ×S2, ÷cells at res, ÷shortcut
    for layer in NYC_LAYERS:
        if layer not in set(df.layer):
            continue
        n_poly, n_vert = meta.get(layer, (0, 0))
        out += [(f"nyc.{layer}.polys", f"{n_poly:,}", f"NYC {layer}: polygons"), (f"nyc.{layer}.vertices", f"{n_vert:,}", "vertices")]
        s1, s10 = nyc_get(df, layer, "s2_si1"), nyc_get(df, layer, "s2_si10")
        s1l = nyc_get(df, layer, "s2_si1_latlng")
        for name, r in (("s2si1", s1), ("s2si10", s10)):
            out += [(f"nyc.{layer}.{name}", f"{r.throughput_mpts:.2f}", f"S2ShapeIndex {name.upper()} Mpts/s (S2Point precomputed)"),
                    (f"nyc.{layer}.{name}.heap", m1(r.heap_bytes), "heap MB (incl. S2Polygons)"),
                    (f"nyc.{layer}.{name}.build", f"{r.build_seconds:.2f}", "build seconds")]
        out.append((f"nyc.{layer}.s2si1_ll", f"{s1l.throughput_mpts:.2f}", "S2 SI1 Mpts/s with lat/lng -> S2Point inside the timing"))
        for res in sorted(df[(df.layer == layer) & (df.method == "tristate_shared")].res.unique()):
            sh, shc = nyc_get(df, layer, "tristate_shared", res), nyc_get(df, layer, "tristate_shared_cells", res)
            old = nyc_get(df, layer, "tristate", res)
            k = f"nyc.{layer}.r{int(res)}"
            out += [(f"{k}.shared", f"{sh.throughput_mpts:.2f}", f"Tri-State shared table Mpts/s, raw lon/lat, res {int(res)}"),
                    (f"{k}.shared_cells", f"{shc.throughput_mpts:.2f}", "same, precomputed H3 cells"),
                    (f"{k}.old", f"{old.throughput_mpts:.2f}", "per-polygon indexes + bbox grid (old path), raw lon/lat"),
                    (f"{k}.heap", m1(sh.heap_bytes), "shared: heap MB"), (f"{k}.old_heap", m1(old.heap_bytes), "old path: heap MB"),
                    (f"{k}.build", f"{sh.build_seconds:.2f}", "shared: build seconds (parallel per polygon + merge)"),
                    (f"{k}.div_s2si1", sp(sh.throughput_mpts / s1.throughput_mpts), "shared raw / S2 SI1 (S2Point precomputed)"),
                    (f"{k}.cells_div_s2si1", sp(shc.throughput_mpts / s1.throughput_mpts), "shared with cells / S2 SI1"),
                    (f"{k}.div_s2si10", sp(sh.throughput_mpts / s10.throughput_mpts), "shared raw / S2 SI10"),
                    (f"{k}.div_old", sp(sh.throughput_mpts / old.throughput_mpts), "shared / old path, same res"),
                    (f"{k}.heap_div_s2si1", f"{sh.heap_bytes / s1.heap_bytes:.2f}", "heap shared / S2 SI1"),
                    (f"{k}.build_div_s2si1", f"{sh.build_seconds / s1.build_seconds:.2f}", "build shared / S2 SI1")]
            if "tristate_shared_prefix" in set(df.method):  # §29: prefix-region classification and the cellToParent shortcut
                pr, ph = nyc_get(df, layer, "tristate_shared_prefix", res), nyc_get(df, layer, "tristate_shared_prefix_h3_15", res)
                an = nyc_get(df, layer, "tristate_shared_anc15", res)
                out += [(f"{k}.prefix", f"{pr.throughput_mpts:.2f}", "prefix-classified shared table, raw lon/lat"),
                        (f"{k}.prefix_h3", f"{ph.throughput_mpts:.2f}", "prefix-classified, input = stored res-15 cells (ancestor by bit mask)"),
                        (f"{k}.anc15", f"{an.throughput_mpts:.2f}", "geometric index probed with cellToParent(res-15 cell) (shortcut)"),
                        (f"{k}.anc15_wrong", f"{int(an.diff_vs_planar):,}", "shortcut: pairs differing from the exact planar predicate"),
                        (f"{k}.prefix_heap", m1(pr.heap_bytes), "prefix: heap MB"), (f"{k}.prefix_build", f"{pr.build_seconds:.2f}", "prefix: build s"),
                        (f"{k}.prefix_div_shared", f"{pr.throughput_mpts / sh.throughput_mpts:.2f}", "prefix raw / shared raw (cost on raw lon/lat)"),
                        (f"{k}.prefix_heap_div_shared", f"{pr.heap_bytes / sh.heap_bytes:.2f}", "heap prefix / shared"),
                        (f"{k}.prefix_build_div_shared", f"{pr.build_seconds / sh.build_seconds:.2f}", "build prefix / shared"),
                        (f"{k}.prefix_h3_div_shared", sp(ph.throughput_mpts / sh.throughput_mpts), "stored res-15 cells / re-encoding raw lon/lat"),
                        (f"{k}.prefix_h3_div_cells", f"{ph.throughput_mpts / shc.throughput_mpts:.2f}", "stored res-15 / cells at the index res"),
                        (f"{k}.prefix_h3_div_s2si1", sp(ph.throughput_mpts / s1.throughput_mpts), "stored res-15 / S2 SI1")]
                ratios.append((pr.throughput_mpts / sh.throughput_mpts, pr.heap_bytes / sh.heap_bytes, pr.build_seconds / sh.build_seconds,
                               ph.throughput_mpts / sh.throughput_mpts, ph.throughput_mpts / s1.throughput_mpts,
                               ph.throughput_mpts / shc.throughput_mpts, ph.throughput_mpts / an.throughput_mpts))
        b = nyc_best_res(df, layer)
        out.append((f"nyc.{layer}.best_res", str(b), "res with the highest shared raw throughput"))
        best_div.append(nyc_get(df, layer, "tristate_shared", b).throughput_mpts / s1.throughput_mpts)
    if best_div:
        out += [("nyc.best.div_s2si1.min", sp(min(best_div)), "shared raw / S2 SI1 at each layer's best res: min over layers"),
                ("nyc.best.div_s2si1.max", sp(max(best_div)), "max")]
    for j, (name, fmt, desc) in enumerate((("raw", "{:.2f}", "prefix raw / shared raw"), ("heap", "{:.2f}", "heap prefix / shared"),
                                           ("build", "{:.1f}", "build prefix / shared"), ("h3gain", "{:.1f}", "stored res-15 / re-encoding"),
                                           ("h3s2", "{:.1f}", "stored res-15 / S2 SI1"),
                                           ("h3cells", "{:.2f}", "stored res-15 / cells at the index res"),
                                           ("h3anc", "{:.2f}", "stored res-15 (prefix) / shortcut on the geometric index"))):
        if ratios:
            v = [r[j] for r in ratios]
            out += [(f"nyc.prefix.{name}.min", fmt.format(min(v)), f"§29 over all layers and res: {desc}, min"),
                    (f"nyc.prefix.{name}.max", fmt.format(max(v)), "max")]
    if "throughput_q1" in df:
        rel = 100 * (df.throughput_q3 - df.throughput_q1) / df.throughput_mpts
        out += [("nyc.reps", str(int(df.reps.max())), "repetitions per NYC measurement"),
                ("disp.nyc.med", f"{rel.median():.1f}", "% interquartile range / median, NYC rows: median"),
                ("disp.nyc.max", f"{rel.max():.0f}", "max")]
    tri = df[df.method.str.startswith("tristate") & ~df.method.str.contains("anc15")]  # the shortcut rows are wrong by design
    out += [("nyc.points_m", f"{df.n_points.iloc[0] / 1e6:g}", "NYC taxi points (millions)"),
            ("nyc.truth_m", nyc_truth_m(), "points checked against the exact planar predicate (millions, env.txt truth_points)"),
            ("nyc.tri_diff", str(int(tri.diff_vs_planar.sum())), "Tri-State pairs differing from the exact planar predicate, all rows except the shortcut"),
            ("nyc.s2_diff_census", str(int(nyc_get(df, "census", "s2_si1").diff_vs_planar)) if "census" in set(df.layer) else "?",
             "S2 SI1 pairs differing from the planar predicate on census (geodesic vs planar edges)")]
    return out


def tab_nyc(df, meta) -> str:
    L = ["% GENERATED by latex/scripts/sync_results.py -- do not edit.", "\\begin{table*}[t]", "\\centering",
         f"\\caption{{Multi-polygon join on {df.n_points.iloc[0] / 1e6:g}M NYC taxi pick-ups (one thread, median of {int(df.reps.max())} runs). Throughput in Mpts/s; "
         "heap is the measured heap growth of the whole structure, geometry included, for every method alike. Tri-State reads raw "
         "lon/lat (\\emph{cells}: precomputed H3 cells at the index resolution; \\emph{res-15}: stored res-15 cells probed through their "
         "ancestor with the prefix-classified index); S2 reads precomputed \\texttt{S2Point}s. \\emph{Per-polygon}: one Tri-State index "
         "per polygon behind a bounding-box grid. All Tri-State rows agree with the exact planar predicate on every pair.}",
         "\\label{tab:nyc}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{@{}llrrrrrrr@{}}", "\\toprule",
         "Layer (polygons, vertices) & Method & Mpts/s & cells & res-15 & per-polygon & $\\times$ S2 SI1 & heap MB & build s \\\\", "\\midrule"]
    has_h3 = "tristate_shared_prefix_h3_15" in set(df.method)
    m1 = lambda b: f"{b / 1e6:.0f}" if b >= 1e8 else f"{b / 1e6:.1f}"  # noqa: E731
    for li, layer in enumerate([x for x in NYC_LAYERS if x in set(df.layer)]):
        n_poly, n_vert = meta.get(layer, (0, 0))
        s1 = nyc_get(df, layer, "s2_si1")
        best = nyc_best_res(df, layer)
        first = True
        for res in sorted(df[(df.layer == layer) & (df.method == "tristate_shared")].res.unique()):
            sh, shc, old = (nyc_get(df, layer, m, res) for m in ("tristate_shared", "tristate_shared_cells", "tristate"))
            lab = f"{NYC_NAME[layer]} ({n_poly:,}, {n_vert:,})" if first else ""
            first = False
            v = f"\\textbf{{{sh.throughput_mpts:.1f}}}" if int(res) == best else f"{sh.throughput_mpts:.1f}"
            h3 = f"{nyc_get(df, layer, 'tristate_shared_prefix_h3_15', res).throughput_mpts:.1f}" if has_h3 else "--"
            L.append(f"{lab} & Tri-State r{int(res)} & {v} & {shc.throughput_mpts:.1f} & {h3} & {old.throughput_mpts:.1f} & "
                     f"{sh.throughput_mpts / s1.throughput_mpts:.1f} & {m1(sh.heap_bytes)} & {sh.build_seconds:.2f} \\\\")
        for name, mth in (("S2 SI1", "s2_si1"), ("S2 SI10", "s2_si10")):
            r = nyc_get(df, layer, mth)
            L.append(f" & {name} & {r.throughput_mpts:.2f} & -- & -- & -- & {r.throughput_mpts / s1.throughput_mpts:.2f} & {m1(r.heap_bytes)} & "
                     f"{r.build_seconds:.2f} \\\\")
        if li < 2:
            L.append("\\midrule")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table*}"]
    return "\n".join(L) + "\n"


# ------------------------------------------------------------------------------------------------------------ nesting (§29.5)
NEST_METHODS = [("hex", "hexagon core cells"), ("box", "Tri-State cell boxes"), ("prefix", "prefix regions")]


def nesting_load() -> pd.DataFrame:
    """nesting.csv of tools/nesting_probe: wrong pairs per (layer, res, cell classification, query)."""
    return pd.read_csv(NESTING / "nesting.csv") if (NESTING / "nesting.csv").exists() else pd.DataFrame()


def pct(v: float) -> str:
    """Percentage with two significant digits and no exponent."""
    for lim, d in ((1.0, 1), (0.1, 2), (0.01, 3), (0.001, 4)):
        if v >= lim:
            return f"{v:.{d}f}"
    return f"{v:.5f}"


def nesting_macros(nd) -> list[tuple[str, str, str]]:
    out: list[tuple[str, str, str]] = []
    if not len(nd):
        return out
    moved = nd.n_moved / nd.n_points * 100
    anc = nd[nd["query"] == "anc15"]
    out += [("nest.points_m", f"{nd.n_points.iloc[0] / 1e6:g}", "NYC taxi points in the nesting probe (millions)"),
            ("nest.truth_m", f"{nd.truth_pairs.iloc[0] / 1e6:.2f}", "true pairs per layer (millions)"),
            ("nest.moved.min", f"{moved.min():.1f}", "% of points whose res-15 ancestor differs from their own cell: min over res"),
            ("nest.moved.max", f"{moved.max():.1f}", "max"),
            ("nest.res.min", str(int(nd.res.min())), "lowest probed res"), ("nest.res.max", str(int(nd.res.max())), "highest probed res"),
            ("nest.cell.total", str(int(nd[nd["query"] == "cell"].wrong_pairs.sum())), "wrong pairs when probing with the point's own cell, all rows"),
            ("nest.prefix.total", str(int(anc[anc.method == "prefix"].wrong_pairs.sum())), "prefix regions: wrong pairs via the ancestor, all rows"),
            ("nest.prefix.rows", str(int((nd.method == "prefix").sum())), "prefix rows (layers x res x queries)")]
    for _, r in anc.iterrows():
        k = f"nest.{r.layer}.r{int(r.res)}.{r.method}"
        out += [(k, f"{int(r.wrong_pairs):,}", f"{r.method}: wrong pairs via cellToParent(res-15)"),
                (f"{k}.fp", f"{int(r.false_pos):,}", "false positives"), (f"{k}.fn", f"{int(r.false_neg):,}", "false negatives"),
                (f"{k}.pct", pct(r.wrong_pairs / r.truth_pairs * 100), "% of true pairs")]
        if r.method == "hex":
            box = anc[(anc.layer == r.layer) & (anc.res == r.res) & (anc.method == "box")]
            if len(box) and int(box.wrong_pairs.iloc[0]) > 0:
                out.append((f"nest.{r.layer}.r{int(r.res)}.hex_div_box", f"{r.wrong_pairs / box.wrong_pairs.iloc[0]:.0f}", "hex / box wrong pairs"))
    return out


def tab_nesting(nd) -> str:
    anc = nd[nd["query"] == "anc15"]
    ress = sorted(int(x) for x in anc.res.unique())
    L = ["% GENERATED by latex/scripts/sync_results.py -- do not edit.", "\\begin{table}[t]", "\\centering",
         f"\\caption{{Wrong (point, polygon) pairs when each of the {nd.n_points.iloc[0] / 1e6:g}M NYC points is keyed by its stored res-15 H3 "
         f"cell and the index is probed with the ancestor \\texttt{{cellToParent}} returns ({nd.truth_pairs.iloc[0] / 1e6:.2f}M true pairs per layer). "
         "\\emph{hex}: cells classified by their exact hexagon, core cells joined without a test, boundary cells refined exactly; "
         "\\emph{box}: Tri-State's certified cell boxes; \\emph{prefix}: prefix regions. Probing with the point's own cell gives "
         f"{int(nd[nd['query'] == 'cell'].wrong_pairs.sum())} wrong pairs for every method.}}",
         "\\label{tab:nesting}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{@{}ll" + "r" * len(ress) + "@{}}", "\\toprule",
         "Layer & Cells & " + " & ".join(f"r{r}" for r in ress) + " \\\\", "\\midrule"]
    layers = [x for x in NYC_LAYERS if x in set(anc.layer)]
    for li, layer in enumerate(layers):
        for mi, (m, _) in enumerate(NEST_METHODS):
            vals = []
            for r in ress:
                q = anc[(anc.layer == layer) & (anc.res == r) & (anc.method == m)]
                vals.append(f"{int(q.wrong_pairs.iloc[0]):,}" if len(q) else "--")
            L.append(f"{NYC_NAME[layer] if mi == 0 else ''} & {m} & " + " & ".join(vals) + " \\\\")
        if li < len(layers) - 1:
            L.append("\\midrule")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    return "\n".join(L) + "\n"


def render_macros(rows) -> str:
    env = (BENCH / "phase5_env.txt").read_text(encoding="utf-8").splitlines()
    nyc_env = (NYC / "env.txt").read_text(encoding="utf-8").splitlines() if (NYC / "env.txt").exists() else []
    nest_env = (NESTING / "env.txt").read_text(encoding="utf-8").splitlines() if (NESTING / "env.txt").exists() else []
    L = ["% GENERATED by latex/scripts/sync_results.py -- do not edit.",
         f"% Source: pip_engine/docs/results/benchmark/ ({env[1].strip() if len(env) > 1 else ''})",
         f"% NYC keys (nyc.*): pip_engine/docs/results/nyc/ ({nyc_env[1].strip() if len(nyc_env) > 1 else 'missing'})",
         f"% Nesting keys (nest.*): pip_engine/docs/results/nesting/ ({nest_env[1].strip() if len(nest_env) > 1 else 'missing'})",
         "% Use \\R{key}. A missing key renders as a red ??key.", "\\makeatletter",
         "\\providecommand{\\R}[1]{\\ifcsname pipR@#1\\endcsname\\csname pipR@#1\\endcsname\\else\\textcolor{red}{\\textbf{??\\detokenize{#1}}}\\fi}"]
    L += [f"\\expandafter\\def\\csname pipR@{k}\\endcsname{{{v}}}% {d}" for k, v, d in rows]
    return "\n".join(L + ["\\makeatother"]) + "\n"


# ------------------------------------------------------------------------------------------------------------ tables
def tab_throughput(t, rounds: int) -> str:
    wls = [w for w in WL if w in set(t.workload)]
    L = ["% GENERATED by latex/scripts/sync_results.py -- do not edit.", "\\begin{table*}[t]", "\\centering",
         "\\caption{Single-thread throughput (Mpts/s, median of " + str(rounds) + " rotated rounds) on the canonical benchmark. "
         "Tri-State and GEOS misclassify no point; \\emph{err.} is the share of points Juhász's cell join misclassifies (both of its hash "
         "tables return identical answers). \\emph{flat} is the same Tri-State index with the coarse raster disabled. S2 receives "
         "precomputed \\texttt{S2Point}s and answers with geodesic edges: it differs from the planar predicate on a median of "
         + ", ".join(f"{100 * t[t.workload == w].s2_err.median():.2g}\\%" for w in wls) + " of the points of the three workloads.}",
         "\\label{tab:throughput}", "\\footnotesize", "\\setlength{\\tabcolsep}{2.6pt}",
         "\\begin{tabular}{@{}l" + "|rrrrrr" * len(wls) + "@{}}", "\\toprule",
         " & " + " & ".join(f"\\multicolumn{{6}}{{c{'|' if i < len(wls) - 1 else ''}}}{{{WL_NAME[w]}}}" for i, w in enumerate(wls)) + " \\\\",
         "Country (res, vertices) & " + " & ".join(["Tri & flat & Juh.$^\\dagger$ & GEOS & S2 & err.\\%"] * len(wls)) + " \\\\", "\\midrule"]

    def row(label, q):
        cells = []
        for w in wls:
            r = q[w]
            cells += [f"\\textbf{{{r.tri:.1f}}}", f"{r.tri_flat:.1f}", f"{r.juh_t:.1f}", f"{r.geos:.2f}", f"{r.s2:.2f}", f"{100 * r.juh_err:.3g}"]
        return f"{label} & " + " & ".join(cells) + " \\\\"

    for code in [c for c in rb.COUNTRIES if c in set(t.polygon)]:
        q = {w: t[(t.polygon == code) & (t.workload == w)].iloc[0] for w in wls}
        r0 = q[wls[0]]
        L.append(row(f"{code} ({int(r0.res)}, {int(r0.n_vertices):,})", q))
    L.append("\\midrule")
    med = {w: t[t.workload == w][["tri", "tri_flat", "juh_t", "geos", "s2", "juh_err"]].median() for w in wls}
    L.append(row("Median", med))
    L += ["\\bottomrule", "\\end{tabular}",
          "\\\\[2pt]\\raggedright\\scriptsize $^\\dagger$Juhász with the tuned key-only hash table (the faster of the two tables).",
          "\\end{table*}"]
    return "\n".join(L) + "\n"


def tab_resolution(t2) -> str:
    L = ["% GENERATED by latex/scripts/sync_results.py -- do not edit.", "\\begin{table}[t]", "\\centering",
         "\\caption{Resolution trade-off on VNM (1M uniform and 1M near-boundary points, one thread). Memory is the index or cell table.}",
         "\\label{tab:resolution}", "\\footnotesize", "\\setlength{\\tabcolsep}{3pt}",
         "\\begin{tabular}{@{}lrrrrrr@{}}", "\\toprule",
         " & & & \\multicolumn{2}{c}{Uniform} & \\multicolumn{2}{c}{Near boundary} \\\\",
         "Method & res & MB & Mpts/s & err.\\% & Mpts/s & err.\\% \\\\", "\\midrule"]
    label = {"tristate": "Tri-State", "juhasz": "Juhász (paper)", "juhasz_tuned": "Juhász (tuned)", "geos": "GEOS"}
    for m in ["tristate", "juhasz", "juhasz_tuned", "geos"]:
        q = t2[t2.method == m]
        for _, r in q.iterrows():
            res = str(int(r.res)) if len(q) > 1 else "--"
            L.append(f"{label[m]} & {res} & {mb(r.ram_bytes)} & {r.uniform_mpts:.1f} & {100 * r.uniform_err:.3g} & "
                     f"{r.boundary_mpts:.1f} & {100 * r.boundary_err:.3g} \\\\")
        if m != "geos":
            L.append("\\addlinespace[2pt]")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    return "\n".join(L) + "\n"


def tab_onthefly(jz) -> str:
    L = ["% GENERATED by latex/scripts/sync_results.py -- do not edit.", "\\begin{table}[t]", "\\centering",
         "\\caption{On-the-fly latency (ms, one thread) in Juhász's scenarios: nothing is precomputed, so every method encodes or reads the "
         "points, builds its cover or index, and joins. Tri$_1$: Tri-State build + one batched call that also skips encoding for points "
         "resolved by the coarse raster.}",
         "\\label{tab:onthefly}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}",
         "\\begin{tabular}{@{}lrrrr@{}}", "\\toprule",
         "Scenario & Tri & Tri$_1$ & Juh.$^\\dagger$ & GEOS \\\\", "\\midrule"]
    j = jz[jz.threads == 1]
    for c in rj.configs(jz):
        sc, p, r, n = c
        q = j[(j.scenario == sc) & (j.polygon == p) & (j.res == r) & (j.n_points == n)].set_index("method")
        name = {"LON_URBAN": "London", "BRA": "Brazil", "ZAF": "S. Africa"}.get(p, p)
        ms = lambda v: f"{1e3 * v:.0f}" if v >= 0.0995 else f"{1e3 * v:.1f}"  # noqa: E731
        tri, jt, ge = q.loc["tristate"], q.loc["juhasz_tuned"], q.loc["geos"]
        L.append(f"{name} r{r}, {n / 1e6:g}M & {ms(tri.onfly)} & {ms(tri.onfly1)} & {ms(jt.onfly)} & {ms(ge.onfly)} \\\\")
    L += ["\\bottomrule", "\\end{tabular}",
          "\\\\[2pt]\\raggedright\\scriptsize $^\\dagger$Tuned table; its cover is libh3 \\texttt{polygonToCells}.",
          "\\end{table}"]
    return "\n".join(L) + "\n"


# ------------------------------------------------------------------------------------------------------------ figures
def paper_style() -> None:
    plt.rcParams.update({"font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"], "mathtext.fontset": "stix",
                         "font.size": 7.5, "axes.edgecolor": BASE, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "pdf.fonttype": 42})


def fig_throughput(t, path: Path) -> None:
    order = ["tristate", "tristate_flat", "juhasz_tuned", "juhasz", "s2_si1", "geos"]
    wls = [w for w in WL if w in set(t.workload)]
    fig, axes = plt.subplots(1, len(wls), figsize=(7.16, 1.9), sharey=True)
    for ax, w in zip(np.atleast_1d(axes), wls):
        q = t[t.workload == w]
        for i, m in enumerate(order):
            v = q[COL[m]].dropna().to_numpy()
            y = len(order) - 1 - i
            ax.scatter(v, np.full(len(v), y), s=14, color=COLOR[m], alpha=0.55, linewidths=0, zorder=3)
            med = float(np.median(v))
            ax.plot([med, med], [y - 0.32, y + 0.32], color=COLOR[m], lw=2.0, solid_capstyle="round", zorder=4)
            ax.text(v.max() * 1.22, y, f"{med:.1f}" if med >= 10 else f"{med:.2f}", ha="left", va="center", fontsize=6.3, color=INK)
        ax.set_xscale("log")
        ax.set_xlim(0.8, 330)
        ax.xaxis.grid(True, color=GRID, lw=0.6, zorder=0)
        ax.tick_params(length=0)
        ax.spines["left"].set_visible(False)
        ax.set_title(WL_NAME[w], fontsize=7.8, color=INK, pad=4)
        ax.set_xlabel("Mpts/s (log scale)")
        ax.set_ylim(-0.6, len(order) - 0.2)
    ax0 = np.atleast_1d(axes)[0]
    ax0.set_yticks(range(len(order)))
    ax0.set_yticklabels([NAME[m] for m in reversed(order)])
    fig.subplots_adjust(left=0.13, right=0.995, top=0.88, bottom=0.21, wspace=0.08)
    fig.savefig(path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


def fig_threads(df, path: Path) -> None:
    b = df[df.experiment == "bench_mt"].copy()
    b["threads"] = pd.to_numeric(b.threads).astype(int)
    order = ["tristate", "juhasz_tuned", "juhasz", "geos"]
    wls = [w for w in ("uniform", "boundary") if w in set(b.workload)]
    fig, axes = plt.subplots(1, len(wls), figsize=(3.5, 1.75), sharey=True)
    for ax, w in zip(np.atleast_1d(axes), wls):
        for m in order:
            s = b[(b.workload == w) & (b.method == m)].groupby("threads")[rb.T].median()
            ax.plot(s.index, s.values, color=COLOR[m], lw=1.6, marker="o", ms=3.2, mec="white", mew=0.6, label=NAME[m], zorder=3)
        ax.set_yscale("log")
        ax.set_xticks(sorted(b.threads.unique()))
        ax.yaxis.grid(True, color=GRID, lw=0.6, zorder=0)
        ax.tick_params(length=0)
        ax.set_title({"uniform": "Uniform in bounding box", "boundary": "Near boundary"}[w], fontsize=7.6, color=INK, pad=3)
        ax.set_xlabel("threads")
    np.atleast_1d(axes)[0].set_ylabel("Mpts/s (median of 7)")
    h, lab = np.atleast_1d(axes)[0].get_legend_handles_labels()
    fig.legend(h, lab, loc="upper center", ncol=3, fontsize=6.3, handlelength=1.6, columnspacing=1.0, bbox_to_anchor=(0.55, 1.01))
    fig.subplots_adjust(left=0.14, right=0.985, top=0.70, bottom=0.2, wspace=0.08)
    fig.savefig(path, metadata={"CreationDate": None, "ModDate": None})
    plt.close(fig)


# ------------------------------------------------------------------------------------------------------------ main
def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    df = rb.load(BENCH)
    t, t2, t3 = rb.table1(df), rb.table2(df), rb.table3(df)
    jz = rj.load(BENCH)
    nyc, nyc_meta = nyc_load()
    nest = nesting_load()
    texts = {"results.tex": render_macros(macros(df, t, t2, t3, jz) + adaptive_macros() + nyc_macros(nyc, nyc_meta) + nesting_macros(nest)),
             "tab_throughput.tex": tab_throughput(t, int(df.rounds.max())), "tab_resolution.tex": tab_resolution(t2), "tab_onthefly.tex": tab_onthefly(jz)}
    if len(nyc):
        texts["tab_nyc.tex"] = tab_nyc(nyc, nyc_meta)
    if len(nest):
        texts["tab_nesting.tex"] = tab_nesting(nest)
    paper_style()
    tmp = GEN / ".check" if a.check else GEN
    tmp.mkdir(parents=True, exist_ok=True)
    fig_throughput(t, tmp / "fig_throughput.pdf")
    fig_threads(df, tmp / "fig_threads.pdf")
    if a.check:
        stale = [n for n, s in texts.items() if not (GEN / n).exists() or (GEN / n).read_text(encoding="utf-8") != s]
        stale += [p.name for p in tmp.glob("*.pdf") if not (GEN / p.name).exists() or (GEN / p.name).read_bytes() != p.read_bytes()]
        for p in tmp.iterdir():
            p.unlink()
        tmp.rmdir()
        print("up to date" if not stale else f"STALE: {stale}")
        sys.exit(1 if stale else 0)
    for n, s in texts.items():
        (GEN / n).write_text(s, encoding="utf-8")
    print(f"wrote {len(texts)} tex files and 2 figures to {GEN.relative_to(LATEX)}")


if __name__ == "__main__":
    main()
