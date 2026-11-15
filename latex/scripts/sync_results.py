#!/usr/bin/env python3
"""Generate every measured number, table and plot of the paper from the canonical benchmark.

    python latex/scripts/sync_results.py            # reads pip_engine/docs/results/benchmark/
    python latex/scripts/sync_results.py --check    # exit 1 if latex/generated/ is stale w.r.t. the data

Outputs (latex/generated/, never edit by hand):
    results.tex          \\R{key} macros; the key list with descriptions is the comment column of that file
    tab_throughput.tex   single-thread throughput per country and workload
    tab_resolution.tex   resolution trade-off (VNM)
    tab_onthefly.tex     on-the-fly / pre-indexed latency (Juhász's metrics)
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
    "tri_div_slab": "Tri-State / x-slab SIMD",
    "tri_div_flat": "Tri-State / Tri-State without coarse raster",
    "flat_div_juh_t": "Tri-State without coarse raster / Juhasz tuned",
    "juh_t_div_juh": "Juhasz tuned / Juhasz as in the paper",
}
NAME = {"tristate": "Tri-State", "tristate_flat": "Tri-State (no coarse)", "juhasz": "Juhász (paper table)",
        "juhasz_tuned": "Juhász (tuned table)", "geos": "GEOS prepared", "slab": "x-slab SIMD"}
COL = {"tristate": "tri", "tristate_flat": "tri_flat", "juhasz": "juh", "juhasz_tuned": "juh_t", "geos": "geos", "slab": "slab"}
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
            ("slab_ram.min", mb(b.slab_ram.min()), "x-slab index MB, min"), ("slab_ram.max", mb(b.slab_ram.max()), "max"),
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
    ex = df[~df.method.str.startswith("juhasz")]
    distinct, evals = rb.point_counts(df)
    out += [("exact_errors", str(int((ex.fp + ex.fn).sum())), "misclassified points of all exact methods"),
            ("geos_mismatch", str(int(ex.vs_geos_mismatch.fillna(0).sum())), "points differing from GEOS, exact methods"),
            ("geos_rows", str(int(ex.vs_geos_mismatch.notna().sum())), "rows cross-checked against GEOS"),
            ("points_distinct_m", f"{distinct / 1e6:.0f}", "distinct points (millions)"),
            ("points_eval_m", f"{evals / 1e6:.0f}", "point evaluations (millions)"),
            ("countries", str(t.polygon.nunique()), "number of countries"),
            ("canary_ghz", f"{df.canary_ghz[df.threads == 1].median():.2f}", "estimated core clock, single-thread rows (GHz)"),
            ("canary_ghz_mt", f"{df.canary_ghz[df.threads > 1].median():.2f}", "estimated core clock, multi-thread rows (GHz)")]
    rep = rb.repeatability(df)
    if len(rep):
        out += [("rep.med", f2(rep.median()), f"same 1-thread config measured twice in one run: ratio, median of {len(rep)} pairs"),
                ("rep.min", f2(rep.min()), "min"), ("rep.max", f2(rep.max()), "max"), ("rep.pairs", str(len(rep)), "pairs")]
    if len(jz):
        key = ["scenario", "polygon", "res", "n_points", "threads"]
        g = jz.pivot_table(index=key, columns="method", values=["onfly", "onfly1", "join_s", "enc_rate"])
        for th, name in ((1, "1"), (int(jz.threads.max()), "mt")):
            s = g.xs(th, level="threads")
            out += [(f"otf.geos_wins_split.{name}", str(int((s[("onfly", "geos")] < s[("onfly", "tristate")]).sum())),
                     f"on-the-fly ({th} thr): configs where GEOS beats Tri-State, separate build"),
                    (f"otf.geos_wins_onecall.{name}", str(int((s[("onfly", "geos")] < s[("onfly1", "tristate")]).sum())),
                     f"on-the-fly ({th} thr): configs where GEOS beats Tri-State, one call"),
                    (f"otf.configs.{name}", str(len(s)), "on-the-fly configurations")]
        s1 = g.xs(1, level="threads")
        stats(out, "l2.juh_div_tri", s1[("join_s", "juhasz")] / s1[("join_s", "tristate")], "Level 2 join time Juhasz(paper)/Tri-State")
        stats(out, "l2.juh_t_div_tri", s1[("join_s", "juhasz_tuned")] / s1[("join_s", "tristate")], "Level 2 join time Juhasz tuned/Tri-State")
        stats(out, "enc.vec", s1[("enc_rate", "tristate")], "vectorised H3 encode rate (M/s)", lambda v: f"{v:.0f}")
        stats(out, "enc.libh3", s1[("enc_rate", "juhasz_h3")], "libh3 latLngToCell encode rate (M/s)", lambda v: f"{v:.1f}")
        stats(out, "enc.speedup", s1[("enc_rate", "tristate")] / s1[("enc_rate", "juhasz_h3")], "vectorised / libh3 encode rate",
              lambda v: f"{v:.0f}")
        lon = jz[(jz.scenario == "urban") & (jz.threads == 1) & (jz.method == "juhasz")].sort_values("res").iloc[0]
        out += [("london.res", str(int(lon.res)), "London urban: finest-coarse res used"),
                ("london.missed", f"{int(lon.missed):,}", "Juhasz missed points"), ("london.extra", f"{int(lon.extra):,}", "extra points"),
                ("london.true", f"{int(lon.vector_matched):,}", "true inside points")]
    return out


def render_macros(rows) -> str:
    env = (BENCH / "phase5_env.txt").read_text(encoding="utf-8").splitlines()
    L = ["% GENERATED by latex/scripts/sync_results.py -- do not edit.",
         f"% Source: pip_engine/docs/results/benchmark/ ({env[1].strip() if len(env) > 1 else ''})",
         "% Use \\R{key}. A missing key renders as a red ??key.", "\\makeatletter",
         "\\providecommand{\\R}[1]{\\ifcsname pipR@#1\\endcsname\\csname pipR@#1\\endcsname\\else\\textcolor{red}{\\textbf{??\\detokenize{#1}}}\\fi}"]
    L += [f"\\expandafter\\def\\csname pipR@{k}\\endcsname{{{v}}}% {d}" for k, v, d in rows]
    return "\n".join(L + ["\\makeatother"]) + "\n"


# ------------------------------------------------------------------------------------------------------------ tables
def tab_throughput(t) -> str:
    wls = [w for w in WL if w in set(t.workload)]
    L = ["% GENERATED by latex/scripts/sync_results.py -- do not edit.", "\\begin{table*}[t]", "\\centering",
         "\\caption{Single-thread throughput (Mpts/s) on the canonical benchmark. Tri-State and the other exact methods misclassify no point; "
         "\\emph{err.} is the share of points Juhász's cell join misclassifies (both of its hash tables return identical answers). "
         "\\emph{flat} is the same Tri-State index with the coarse raster disabled.}",
         "\\label{tab:throughput}", "\\footnotesize", "\\setlength{\\tabcolsep}{3.2pt}",
         "\\begin{tabular}{@{}l" + "|rrrrr" * len(wls) + "@{}}", "\\toprule",
         " & " + " & ".join(f"\\multicolumn{{5}}{{c{'|' if i < len(wls) - 1 else ''}}}{{{WL_NAME[w]}}}" for i, w in enumerate(wls)) + " \\\\",
         "Country (res, vertices) & " + " & ".join(["Tri & flat & Juh.$^\\dagger$ & GEOS & err.\\%"] * len(wls)) + " \\\\", "\\midrule"]

    def row(label, q):
        cells = []
        for w in wls:
            r = q[w]
            cells += [f"\\textbf{{{r.tri:.1f}}}", f"{r.tri_flat:.1f}", f"{r.juh_t:.1f}", f"{r.geos:.2f}", f"{100 * r.juh_err:.3g}"]
        return f"{label} & " + " & ".join(cells) + " \\\\"

    for code in [c for c in rb.COUNTRIES if c in set(t.polygon)]:
        q = {w: t[(t.polygon == code) & (t.workload == w)].iloc[0] for w in wls}
        r0 = q[wls[0]]
        L.append(row(f"{code} ({int(r0.res)}, {int(r0.n_vertices):,})", q))
    L.append("\\midrule")
    med = {w: t[t.workload == w][["tri", "tri_flat", "juh_t", "geos", "juh_err"]].median() for w in wls}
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
    label = {"tristate": "Tri-State", "juhasz": "Juhász (paper)", "juhasz_tuned": "Juhász (tuned)", "geos": "GEOS", "slab": "x-slab"}
    for m in ["tristate", "juhasz", "juhasz_tuned", "geos", "slab"]:
        q = t2[t2.method == m]
        for _, r in q.iterrows():
            res = str(int(r.res)) if len(q) > 1 else "--"
            L.append(f"{label[m]} & {res} & {mb(r.ram_bytes)} & {r.uniform_mpts:.1f} & {100 * r.uniform_err:.3g} & "
                     f"{r.boundary_mpts:.1f} & {100 * r.boundary_err:.3g} \\\\")
        if m != "slab":
            L.append("\\addlinespace[2pt]")
    L += ["\\bottomrule", "\\end{tabular}", "\\end{table}"]
    return "\n".join(L) + "\n"


def tab_onthefly(jz) -> str:
    L = ["% GENERATED by latex/scripts/sync_results.py -- do not edit.", "\\begin{table}[t]", "\\centering",
         "\\caption{End-to-end latency (ms, one thread) in Juhász's scenarios. \\emph{On-the-fly}: encode + cover/build + join, "
         "nothing precomputed (Tri-State also as one call). \\emph{L2}: points encoded and cover built beforehand; only the join is timed "
         "(GEOS geometry prepared).}",
         "\\label{tab:onthefly}", "\\footnotesize", "\\setlength{\\tabcolsep}{2.4pt}",
         "\\begin{tabular}{@{}lrrrrrrr@{}}", "\\toprule",
         " & \\multicolumn{4}{c}{On-the-fly} & \\multicolumn{3}{c}{L2 (join only)} \\\\ \\cmidrule(lr){2-5}\\cmidrule(l){6-8}",
         "Scenario & Tri & Tri$_1$ & Juh.$^\\dagger$ & GEOS & Tri & Juh.$^\\dagger$ & GEOS \\\\", "\\midrule"]
    j = jz[jz.threads == 1]
    for c in rj.configs(jz):
        sc, p, r, n = c
        q = j[(j.scenario == sc) & (j.polygon == p) & (j.res == r) & (j.n_points == n)].set_index("method")
        name = {"LON_URBAN": "London", "BRA": "Brazil", "ZAF": "S. Africa"}.get(p, p)
        ms = lambda v: f"{1e3 * v:.0f}" if v >= 0.0995 else f"{1e3 * v:.1f}"  # noqa: E731
        tri, jt, ge = q.loc["tristate"], q.loc["juhasz_tuned"], q.loc["geos"]
        L.append(f"{name} r{r}, {n / 1e6:g}M & {ms(tri.onfly)} & {ms(tri.onfly1)} & {ms(jt.onfly)} & {ms(ge.onfly)} & "
                 f"{ms(tri.join_s)} & {ms(jt.join_s)} & {ms(ge.join_s)} \\\\")
    L += ["\\bottomrule", "\\end{tabular}",
          "\\\\[2pt]\\raggedright\\scriptsize $^\\dagger$Tuned table; its cover is libh3 \\texttt{polygonToCells}. Tri$_1$: build + one batched call.",
          "\\end{table}"]
    return "\n".join(L) + "\n"


# ------------------------------------------------------------------------------------------------------------ figures
def paper_style() -> None:
    plt.rcParams.update({"font.family": "serif", "font.serif": ["STIXGeneral", "DejaVu Serif"], "mathtext.fontset": "stix",
                         "font.size": 7.5, "axes.edgecolor": BASE, "axes.labelcolor": INK2, "xtick.color": INK2, "ytick.color": INK2,
                         "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False, "pdf.fonttype": 42})


def fig_throughput(t, path: Path) -> None:
    order = ["tristate", "tristate_flat", "juhasz_tuned", "juhasz", "slab", "geos"]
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
    order = ["tristate", "juhasz_tuned", "juhasz", "slab", "geos"]
    wls = [w for w in ("uniform", "boundary") if w in set(b.workload)]
    fig, axes = plt.subplots(1, len(wls), figsize=(3.5, 1.75), sharey=True)
    for ax, w in zip(np.atleast_1d(axes), wls):
        for m in order:
            s = b[(b.workload == w) & (b.method == m)].groupby("threads")[rb.T].median()
            ax.plot(s.index, s.values, color=COLOR[m], lw=1.6, marker="o", ms=3.2, mec="white", mew=0.6, label=NAME[m], zorder=3)
        ax.set_yscale("log")
        ax.set_xticks([1, 2, 4, 6, 8, 12])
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
    texts = {"results.tex": render_macros(macros(df, t, t2, t3, jz)), "tab_throughput.tex": tab_throughput(t),
             "tab_resolution.tex": tab_resolution(t2), "tab_onthefly.tex": tab_onthefly(jz)}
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
