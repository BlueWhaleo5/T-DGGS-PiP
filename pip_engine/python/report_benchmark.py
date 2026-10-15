#!/usr/bin/env python3
"""Báo cáo của BENCHMARK CHUẨN (cố định): Tri-State so với Juhász, GEOS và slab — 2 bảng, 4 biểu đồ, một README.

    python python/report_benchmark.py --dir docs/results/benchmark

Đầu vào: <dir>/results.csv (`phase5_bench bench bench_res bench_mt`) và <dir>/phase5_env.txt. Đầu ra:
    <dir>/README.md                       báo cáo duy nhất: định nghĩa benchmark, Bảng 1–3, biểu đồ, giới hạn
    <dir>/figures/fig_b1_throughput        thông lượng theo quốc gia (điểm đều / điểm sát biên), 4 phương pháp
    <dir>/figures/fig_b2_speed_accuracy    tốc độ so với độ chính xác: 3 phương pháp exact (sai 0) và Juhász theo độ sai
    <dir>/figures/fig_b3_tradeoff_vnm      đánh đổi theo res (VNM): độ sai, bộ nhớ, thông lượng
    <dir>/figures/fig_b4_memory            bộ nhớ chỉ mục theo quốc gia (log)
    <dir>/figures/fig_b5_threads           đa luồng (§14): thông lượng theo số luồng, 4 phương pháp cùng sơ đồ chia khúc
    <dir>/figures/fig_b6…b8                thước đo của Juhász (§15, report_juhasz.py; cần <dir>/results_juhasz.csv): phân rã pha, bản đồ biên, toàn cầu
    (bảng số liệu của từng hình trong <dir>/figures/tables/)
Chạy toàn bộ (đo + báo cáo): scripts/run_benchmark.sh. Kiểu dáng dùng lại visualize_results.py (Pandas + Matplotlib).
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import visualize_results as vr  # noqa: E402
import visualize_rerun as vrr  # noqa: E402  (header2 / head_h / wrap / pct / mb)
import report_juhasz as rj  # noqa: E402  (Bảng 4, Hình 6–8: thước đo của Juhász, §15)

T = "throughput_mpts"
METHODS = ["tristate", "juhasz", "geos", "slab"]
EXACT = ["tristate", "geos", "slab"]
COUNTRIES = ["VNM", "NOR", "IDN", "CHL", "USA", "RUS", "CAN"]
WL = {"uniform": "điểm đều trong hộp bao", "boundary": "điểm sát biên (lệch 1e-3…1e-9°)"}
WL_SHORT = {"uniform": "điểm đều", "boundary": "sát biên"}
LABEL = {"tristate": "Tri-State (exact)", "juhasz": "Juhász (xấp xỉ: tâm ô H3 + hash-join)", "geos": "GEOS PreparedGeometry (exact)",
         "slab": "Slab theo x, SIMD (exact)"}
SHORT = {"tristate": "Tri-State", "juhasz": "Juhász", "geos": "GEOS", "slab": "Slab"}
HW = "một luồng"
EXACT_ERR = 0  # tổng điểm sai của Tri-State, GEOS, slab (đặt trong main từ dữ liệu; mong đợi 0)


class BStyle(vr.Style):
    def label(self, key: str) -> str:
        return LABEL[key]


# ------------------------------------------------------------------------------------------------------------ dữ liệu
def load(d: Path) -> pd.DataFrame:
    df = vr.load(d / "results.csv")
    for c in ("tp", "tn", "fp", "fn", "ram_bytes", "n_points", "res", "n_vertices", "vs_geos_mismatch"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    n = df.tp + df.tn + df.fp + df.fn
    df["err"] = (df.fp + df.fn) / n.where(n > 0)
    return df


def one(q: pd.DataFrame, method: str) -> pd.Series | None:
    s = q[q.method == method]
    return s.iloc[0] if len(s) else None


def table1(df: pd.DataFrame) -> pd.DataFrame:
    b = df[df.experiment == "bench"]
    rows = []
    for code in [c for c in COUNTRIES if c in set(b.polygon)]:
        for wl in ("uniform", "boundary"):
            q = b[(b.polygon == code) & (b.workload == wl)]
            tri, juh, geos, slab = (one(q, m) for m in METHODS)
            if tri is None or juh is None:
                continue
            nan = float("nan")
            rows.append(dict(polygon=code, n_vertices=int(tri.n_vertices), res=int(tri.res), workload=wl, n_points=int(tri.n_points),
                             tri=float(tri[T]), juh=float(juh[T]), geos=float(geos[T]) if geos is not None else nan,
                             slab=float(slab[T]) if slab is not None else nan, juh_err=float(juh.err), juh_fpr=float(juh.fpr),
                             juh_fnr=float(juh.fnr), tri_ram=float(tri.ram_bytes), juh_ram=float(juh.ram_bytes),
                             geos_ram=float(geos.ram_bytes) if geos is not None else nan, slab_ram=float(slab.ram_bytes) if slab is not None else nan,
                             canary_ghz=float(tri.canary_ghz), clock_note=str(tri.note) if tri.note == tri.note else ""))
    t = pd.DataFrame(rows)
    if len(t):
        t["tri_div_juh"], t["tri_div_geos"], t["tri_div_slab"] = t.tri / t.juh, t.tri / t.geos, t.tri / t.slab
    return t


def table2(df: pd.DataFrame) -> pd.DataFrame:
    r = df[df.experiment == "bench_res"]
    rows = []
    for m in METHODS:
        q = r[r.method == m]
        for res in sorted(q.res.unique()):
            qq = q[q.res == res]
            u, bd = one(qq[qq.workload == "uniform"], m), one(qq[qq.workload == "boundary"], m)
            if u is None or bd is None:
                continue
            rows.append(dict(method=m, res=int(res), ram_bytes=float(u.ram_bytes), uniform_mpts=float(u[T]), uniform_err=float(u.err),
                             boundary_mpts=float(bd[T]), boundary_err=float(bd.err)))
    return pd.DataFrame(rows)


def table3(df: pd.DataFrame) -> pd.DataFrame:
    """bench_mt (§14): một hàng / (phương pháp, khối lượng, số luồng) — trung vị trên các quốc gia của thông lượng, của ×1 luồng
    (thông lượng ÷ thông lượng một luồng của chính phương pháp đó) và của Tri-State ÷ phương pháp ở cùng số luồng."""
    if "threads" not in df or not (df.experiment == "bench_mt").any():
        return pd.DataFrame()
    b = df[df.experiment == "bench_mt"].copy()
    b["threads"] = pd.to_numeric(b.threads, errors="coerce").astype(int)
    base = b[b.threads == 1].set_index(["polygon", "workload", "method"])[T]
    tri = b[b.method == "tristate"].set_index(["polygon", "workload", "threads"])[T]
    b["speedup"] = [r[T] / base.get((r.polygon, r.workload, r.method), np.nan) for _, r in b.iterrows()]
    b["tri_div"] = [tri.get((r.polygon, r.workload, r.threads), np.nan) / r[T] for _, r in b.iterrows()]
    rows = []
    for (m, wl, th), q in b.groupby(["method", "workload", "threads"]):
        rows.append(dict(method=m, workload=wl, threads=int(th), mpts=q[T].median(), mpts_min=q[T].min(), mpts_max=q[T].max(),
                         speedup=q.speedup.median(), tri_div=q.tri_div.median(), tri_div_min=q.tri_div.min(), tri_div_max=q.tri_div.max(),
                         n=len(q), flagged=int((q.note.fillna("") != "").sum())))
    return pd.DataFrame(rows)


def repeatability(df: pd.DataFrame) -> pd.Series:
    """Cùng cấu hình một luồng đo hai lần trong cùng lượt: hàng 1 luồng của bench_mt ÷ hàng tương ứng của bench (Bảng 1)."""
    if "threads" not in df or not (df.experiment == "bench_mt").any():
        return pd.Series(dtype=float)
    key = ["polygon", "workload", "method"]
    b = df[df.experiment == "bench"].set_index(key)[T]
    m = df[(df.experiment == "bench_mt") & (pd.to_numeric(df.threads, errors="coerce") == 1)].set_index(key)[T]
    return (m / b).dropna()


def rng(s: pd.Series, fmt: str = ".2f", unit: str = "×") -> str:
    s = s.dropna()
    if s.empty:
        return "-"
    lo, hi = s.min(), s.max()
    return f"{unit}{lo:{fmt}}" if f"{lo:{fmt}}" == f"{hi:{fmt}}" else f"{unit}{lo:{fmt}}–{hi:{fmt}}"


# ------------------------------------------------------------------------------------------------------------ hình
def fig_b1(t: pd.DataFrame, st: BStyle, out: Path) -> None:
    wls = [w for w in ("uniform", "boundary") if w in set(t.workload)]
    order = [c for c in COUNTRIES if c in set(t.polygon)]
    fig_w = max(9.0, 1.75 * len(order) + 1.4)
    u, bd = t[t.workload == "uniform"], t[t.workload == "boundary"]
    lines = vrr.wrap([f"{HW}. Tri-State, GEOS, slab: {EXACT_ERR} điểm sai. Nhãn trên cột xanh = Tri-State (Mpts/s); dưới tên quốc gia = độ sai của Juhász.",
                      f"Tri-State ÷ GEOS {rng(t.tri_div_geos, '.1f')}, ÷ slab {rng(t.tri_div_slab)}; ÷ Juhász {rng(u.tri_div_juh)} (điểm đều), "
                      f"{rng(bd.tri_div_juh)} (sát biên, nơi Juhász sai {rng(bd.juh_err * 100, '.0f', '')}%)."], fig_w)
    hd = vrr.head_h(len(lines), len(METHODS), 4)
    fig_h = 3.35 * len(wls) + hd + vr.FOOT_IN + 0.25
    fig, axes = plt.subplots(len(wls), 1, figsize=(fig_w, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.065, right=0.99, top=1 - hd / fig_h, bottom=(vr.FOOT_IN + 0.25) / fig_h, hspace=0.62)
    ymax = float(t[["tri", "juh", "geos", "slab"]].max().max())
    for r, wl in enumerate(wls):
        q = t[t.workload == wl].set_index("polygon").reindex(order)
        ax = axes[r][0]
        ax.set_ylim(0, ymax * 1.16)
        vr.style_axes(ax, st, ylabel="Mpts/s (triệu điểm/giây)")
        fig.canvas.draw()
        series = {"tristate": list(q.tri), "juhasz": list(q.juh), "geos": list(q.geos), "slab": list(q.slab)}
        groups = [f"{c} · res {int(q.loc[c, 'res'])}\nJuhász sai {vrr.pct(q.loc[c, 'juh_err'])}%" for c in order]
        vr.grouped_bars(ax, st, groups, series, METHODS, label_keys={"tristate"})
        ax.tick_params(axis="x", labelsize=8.0)
        ax.set_title(f"{WL[wl]} · {int(q.n_points.max()) / 1e6:g}M điểm mỗi quốc gia", loc="left", fontsize=9.2, color=st.t["ink2"], pad=6)
    vrr.header2(fig, st, f"Thông lượng một luồng trên {len(order)} quốc gia: Tri-State so với Juhász, GEOS và slab", lines, 4, keys=METHODS)
    vr.save(fig, st, out, "fig_b1_throughput", t)


def fig_b2(t: pd.DataFrame, st: BStyle, out: Path) -> None:
    wls = [w for w in ("uniform", "boundary") if w in set(t.workload)]
    fig_w = 13.0
    lines = vrr.wrap([f"Mỗi điểm = một quốc gia. Trái: ba phương pháp exact (sai 0, gạch ngang = trung vị); phải: Juhász theo độ sai (log). {HW}."],
                     fig_w)
    handles = [Line2D([], [], lw=0, marker="s" if k == "juhasz" else "o", ms=6.5, mfc=st.color(k), mec=st.t["surface"], mew=1.0, label=LABEL[k])
               for k in METHODS]
    hd = vrr.head_h(len(lines), len(handles), 4)
    fig_h = 4.1 + hd + vr.FOOT_IN + 0.3
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(1, len(wls), left=0.065, right=0.99, top=1 - hd / fig_h, bottom=(vr.FOOT_IN + 0.3) / fig_h, wspace=0.16)
    ymax = float(t[["tri", "juh", "geos", "slab"]].max().max()) * 1.12
    rows_out = []
    rng_ = np.random.default_rng(7)
    for c, wl in enumerate(wls):
        q = t[t.workload == wl]
        sub = gs[0, c].subgridspec(1, 2, width_ratios=[1.15, 1.6], wspace=0.08)
        axl, axr = fig.add_subplot(sub[0, 0]), None
        axr = fig.add_subplot(sub[0, 1], sharey=axl)
        vr.style_axes(axl, st, ylabel="Mpts/s (triệu điểm/giây)" if c == 0 else None)
        for x, m in enumerate(EXACT):
            col = {"tristate": "tri", "geos": "geos", "slab": "slab"}[m]
            ys = q[col].to_numpy(dtype=float)
            xs = x + rng_.uniform(-0.16, 0.16, len(ys))
            axl.scatter(xs, ys, s=34, color=st.color(m), edgecolor=st.t["surface"], linewidth=0.9, zorder=3)
            med = float(np.nanmedian(ys))
            axl.plot([x - 0.3, x + 0.3], [med, med], color=st.color(m), lw=2.2, solid_capstyle="round", zorder=4)
            axl.annotate(vr.fmt_num(med), (x + 0.32, med), xytext=(2, 0), textcoords="offset points", va="center", fontsize=7.4, color=st.t["ink"])
            for p, yv in zip(q.polygon, ys):
                rows_out.append(dict(workload=wl, polygon=p, method=m, throughput_mpts=yv, error_rate=0.0))
        axl.set_xticks(range(len(EXACT)))
        axl.set_xticklabels([SHORT[m] for m in EXACT], fontsize=8.2, color=st.t["ink2"])
        axl.set_xlim(-0.55, len(EXACT) - 0.25)
        axl.set_ylim(0, ymax)
        axl.set_xlabel("exact (sai 0)", fontsize=8.0, color=st.t["ink2"])
        vr.style_axes(axr, st)
        axr.set_xscale("log")
        e = (q.juh_err * 100.0).clip(lower=1e-4)
        axr.scatter(e, q.juh, s=40, marker="s", color=st.color("juhasz"), edgecolor=st.t["surface"], linewidth=0.9, zorder=3)
        for i, (p, xv, yv) in enumerate(sorted(zip(q.polygon, e, q.juh), key=lambda z: z[2])):
            axr.annotate(p, (xv, yv), xytext=(-5 if i % 2 else 5, 0), textcoords="offset points", ha="right" if i % 2 else "left", va="center",
                         fontsize=7.2, color=st.t["ink2"])
            rows_out.append(dict(workload=wl, polygon=p, method="juhasz", throughput_mpts=yv, error_rate=xv / 100.0))
        lo, hi = float(e.min()) / 3.0, min(130.0, float(e.max()) * 3.0)
        axr.set_xlim(lo, hi)
        axr.xaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0) if math.log10(hi / lo) < 1.6 else (1.0,)))
        axr.xaxis.set_major_formatter(FuncFormatter(vrr.err_fmt))
        axr.xaxis.set_minor_locator(NullLocator())
        axr.tick_params(axis="x", labelsize=7.6, labelcolor=st.t["ink2"])
        axr.tick_params(labelleft=False)
        axr.set_xlabel("độ sai của Juhász (% điểm, log)", fontsize=8.0, color=st.t["ink2"])
        axl.set_title(f"{WL[wl]}", loc="left", fontsize=9.2, color=st.t["ink2"], pad=6)
    vrr.header2(fig, st, "Tốc độ và độ chính xác: phương pháp exact so với Juhász", lines, 4, handles=handles)
    vr.save(fig, st, out, "fig_b2_speed_accuracy", pd.DataFrame(rows_out))


def fig_b3(t2: pd.DataFrame, st: BStyle, out: Path) -> None:
    if t2.empty:
        return
    tri, juh = t2[t2.method == "tristate"].sort_values("res"), t2[t2.method == "juhasz"].sort_values("res")
    refs = {m: t2[t2.method == m] for m in ("geos", "slab")}
    fig_w = 12.6
    r0 = tri.iloc[0]
    j_u_ok = juh[juh.uniform_err <= 0.001]
    lines = vrr.wrap([
        f"VNM, 1M điểm mỗi khối lượng, {HW}. Juhász chỉ giảm độ sai bằng cách tăng res, nên bộ nhớ tăng ~×8 mỗi res và bảng băm vượt cache.",
        f"Tri-State đúng tuyệt đối ở mọi res: ngay res {int(r0.res)} chỉ cần {vrr.mb(r0.ram_bytes)} và đạt {r0.uniform_mpts:.1f} Mpts/s trên điểm đều"
        + (f"; Juhász cần res {int(j_u_ok.iloc[0].res)} ({vrr.mb(j_u_ok.iloc[0].ram_bytes)}, {j_u_ok.iloc[0].uniform_mpts:.1f} Mpts/s) để sai ≤ 0.1%."
           if len(j_u_ok) else ".")], fig_w)
    keys = ["tristate", "juhasz", "geos", "slab"]
    hd = vrr.head_h(len(lines), len(keys), 4)
    fig_h = 2 * 2.75 + hd + vr.FOOT_IN + 0.2
    fig, axes = plt.subplots(2, 2, figsize=(fig_w, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.075, right=0.86, top=1 - hd / fig_h, bottom=(vr.FOOT_IN + 0.2) / fig_h, wspace=0.42, hspace=0.55)
    ress = list(tri.res)

    def line(ax, xs, ys, key, dashed=False, label=None):
        ax.plot(xs, ys, color=st.color(key), lw=1.9, marker="s" if key == "juhasz" else "o", ms=5.8, mec=st.t["surface"], mew=1.2, zorder=3,
                linestyle=(0, (4, 2.5)) if dashed else "-")
        if label:
            ax.annotate(label, (xs[-1], ys[-1]), xytext=(7, 0), textcoords="offset points", va="center", fontsize=7.6, color=st.t["ink2"],
                        annotation_clip=False)

    def ref_lines(ax, vals: dict):
        """Mốc không phụ thuộc res (GEOS, slab): đường đứt; nhãn ở đầu trái (tránh nhãn cuối đường), mốc thấp nhất ghi dưới đường."""
        lowest = min(vals, key=vals.get) if vals else None
        for m, y in vals.items():
            ax.axhline(y, color=st.color(m), lw=1.1, ls=(0, (3, 2)), zorder=1)
            below = m == lowest and len(vals) > 1
            ax.annotate(SHORT[m], (ress[0], y), xytext=(2, -3 if below else 3), textcoords="offset points", va="top" if below else "bottom",
                        fontsize=7.4, color=st.t["ink2"])

    def finish(ax, title, ylabel, logy=False, fmt=None):
        vr.style_axes(ax, st, ylabel=ylabel)
        if logy:
            ax.set_yscale("log")
            ax.yaxis.set_minor_locator(NullLocator())
        if fmt:
            ax.yaxis.set_major_formatter(FuncFormatter(fmt))
        ax.set_xticks(ress)
        ax.set_xticklabels([f"res {x}" for x in ress], fontsize=8.0, color=st.t["ink2"])
        ax.set_title(title, loc="left", fontsize=9.0, color=st.t["ink2"], pad=6)

    ax = axes[0][0]  # độ sai
    line(ax, list(juh.res), list(juh.boundary_err * 100), "juhasz", dashed=True, label="Juhász · sát biên")
    line(ax, list(juh.res), list(juh.uniform_err * 100), "juhasz", label="Juhász · điểm đều")
    finish(ax, "Độ sai (% điểm, log)", "%", logy=True, fmt=lambda v, _p: f"{v:g}")
    ax.text(0.02, 0.04, "Tri-State, GEOS, slab: sai 0 ở mọi res", transform=ax.transAxes, fontsize=7.8, color=st.color("tristate"), va="bottom")
    ax = axes[0][1]  # bộ nhớ
    line(ax, ress, list(tri.ram_bytes), "tristate", label="Tri-State")
    line(ax, list(juh.res), list(juh.ram_bytes), "juhasz", label="Juhász")
    ref_lines(ax, {m: float(d.ram_bytes.iloc[0]) for m, d in refs.items() if len(d)})
    finish(ax, "Bộ nhớ chỉ mục (log)", None, logy=True, fmt=vrr.bytes_fmt)
    allm = t2.ram_bytes[t2.ram_bytes > 0]
    ax.set_ylim(float(allm.min()) / 2.5, float(allm.max()) * 2.5)
    ax.yaxis.set_major_locator(LogLocator(base=10))
    for c, wl in enumerate(("uniform", "boundary")):
        ax = axes[1][c]
        line(ax, ress, list(tri[f"{wl}_mpts"]), "tristate", label="Tri-State")
        line(ax, list(juh.res), list(juh[f"{wl}_mpts"]), "juhasz", label="Juhász")
        ref_lines(ax, {m: float(d[f"{wl}_mpts"].iloc[0]) for m, d in refs.items() if len(d)})
        finish(ax, f"Thông lượng · {WL_SHORT[wl]} (Mpts/s)", "Mpts/s" if c == 0 else None)
        ax.set_ylim(0, max(float(t2[f"{wl}_mpts"].max()) * 1.15, 1.0))
    vrr.header2(fig, st, "Đánh đổi theo độ phân giải H3 (Việt Nam): độ sai · bộ nhớ · tốc độ", lines, 4, keys=keys)
    vr.save(fig, st, out, "fig_b3_tradeoff_vnm", t2)


def fig_b4(t: pd.DataFrame, st: BStyle, out: Path) -> None:
    m = t[t.workload == "uniform"].set_index("polygon")
    order = [c for c in COUNTRIES if c in m.index]
    fig_w = 10.5
    lines = vrr.wrap([f"Byte của cấu trúc truy vấn sau khi dựng (GEOS: heap tăng thêm khi dựng hình học + prepare). Juhász tăng theo res và diện tích "
                      f"(tới {vrr.mb(m.juh_ram.max())}); Tri-State {vrr.mb(m.tri_ram.min())}–{vrr.mb(m.tri_ram.max())}; GEOS và slab chỉ lưu cạnh nên nhỏ nhất."],
                     fig_w)
    handles = [Line2D([], [], lw=0, marker="o", ms=7, mfc=st.color(k), mec=st.t["surface"], mew=1.0, label=LABEL[k]) for k in METHODS]
    hd = vrr.head_h(len(lines), len(handles), 2)
    fig_h = 0.42 * len(order) + 0.9 + hd + vr.FOOT_IN
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))
    fig.subplots_adjust(left=0.14, right=0.97, top=1 - hd / fig_h, bottom=(vr.FOOT_IN + 0.35) / fig_h)
    vr.style_axes(ax, st, grid=False)
    ax.xaxis.grid(True, color=st.t["grid"], linewidth=0.8, zorder=0)
    ax.set_xscale("log")
    rows_out = []
    for i, c in enumerate(order):
        y = len(order) - 1 - i
        vals = {k: float(m.loc[c, f"{'tri' if k == 'tristate' else ('juh' if k == 'juhasz' else k)}_ram"]) for k in METHODS}
        ax.plot([min(vals.values()), max(vals.values())], [y, y], color=st.t["grid"], lw=2.0, zorder=1, solid_capstyle="round")
        for k, v in vals.items():
            ax.scatter([v], [y], s=52, color=st.color(k), edgecolor=st.t["surface"], linewidth=1.0, zorder=3)
            rows_out.append(dict(polygon=c, res=int(m.loc[c, "res"]), method=k, ram_bytes=v))
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{c} · res {int(m.loc[c, 'res'])}" for c in reversed(order)], fontsize=8.4, color=st.t["ink2"])
    ax.xaxis.set_major_locator(LogLocator(base=10))
    ax.xaxis.set_major_formatter(FuncFormatter(vrr.bytes_fmt))
    ax.xaxis.set_minor_locator(NullLocator())
    ax.tick_params(axis="x", labelsize=8.0, labelcolor=st.t["ink2"])
    ax.set_ylim(-0.6, len(order) - 0.4)
    allv = [r["ram_bytes"] for r in rows_out if r["ram_bytes"] > 0]
    ax.set_xlim(min(allv) / 2.5, max(allv) * 2.5)
    vrr.header2(fig, st, "Bộ nhớ chỉ mục theo quốc gia (log)", lines, 2, handles=handles)
    vr.save(fig, st, out, "fig_b4_memory", pd.DataFrame(rows_out))


def fig_b5(t3: pd.DataFrame, st: BStyle, out: Path) -> None:
    wls = [w for w in ("uniform", "boundary") if w in set(t3.workload)]
    ts = sorted(t3.threads.unique())
    fig_w = 10.5
    top = t3[t3.threads == max(ts)]
    tri_u = top[(top.method == "tristate") & (top.workload == "uniform")]
    lines = vrr.wrap([f"Trung vị 7 quốc gia; mọi phương pháp qua CÙNG sơ đồ chia khúc động (16384 điểm/khúc), đo xoay vòng 5 lượt ở mỗi số luồng; "
                      f"GEOS mỗi luồng một bản riêng. Tri-State, GEOS, slab: {EXACT_ERR} điểm sai. CPU 6 lõi / 12 luồng; trục tung log."]
                     + ([f"{max(ts)} luồng: Tri-State {tri_u.mpts.iloc[0]:.0f} Mpts/s trên điểm đều (×{tri_u.speedup.iloc[0]:.1f} so với một luồng)."]
                        if len(tri_u) else []), fig_w)
    handles = [Line2D([], [], color=st.color(k), lw=2.2, marker="o", ms=6, mfc=st.color(k), mec=st.t["surface"], mew=1.0, label=LABEL[k])
               for k in METHODS]
    hd = vrr.head_h(len(lines), len(handles), 2)
    fig_h = 3.9 + hd + vr.FOOT_IN
    fig, axes = plt.subplots(1, len(wls), figsize=(fig_w, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.075, right=0.985, top=1 - hd / fig_h, bottom=(vr.FOOT_IN + 0.45) / fig_h, wspace=0.16)
    lo = max(0.5, float(t3.mpts.min()) / 1.6)
    hi = float(t3.mpts.max()) * 1.6
    for i, wl in enumerate(wls):
        ax = axes[0][i]
        vr.style_axes(ax, st, ylabel="Mpts/s (tổng, mọi luồng)" if i == 0 else None, grid=False)
        ax.yaxis.grid(True, color=st.t["grid"], linewidth=0.8, zorder=0)
        ax.set_yscale("log")
        ax.set_ylim(lo, hi)
        ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
        ax.yaxis.set_minor_locator(NullLocator())
        ax.axvline(6, color=st.t["base"], lw=0.8, ls=(0, (3, 3)), zorder=1)
        ax.text(6.15, lo * 1.12, "6 lõi vật lý", fontsize=7.6, color=st.t["muted"])
        for k in METHODS:
            q = t3[(t3.method == k) & (t3.workload == wl)].sort_values("threads")
            if not len(q):
                continue
            ax.plot(q.threads, q.mpts, color=st.color(k), lw=2.2, marker="o", ms=6, mfc=st.color(k), mec=st.t["surface"], mew=1.0, zorder=3)
            last = q.iloc[-1]
            ax.annotate(f"{last.mpts:.0f}" if last.mpts >= 10 else f"{last.mpts:.1f}", (last.threads, last.mpts), xytext=(5, 0),
                        textcoords="offset points", va="center", fontsize=7.8, color=st.t["ink2"])
        ax.set_xticks(ts)
        ax.set_xlim(min(ts) - 0.5, max(ts) + 1.6)
        ax.set_xlabel("số luồng", fontsize=8.8, color=st.t["ink2"])
        ax.tick_params(axis="both", labelsize=8.0, labelcolor=st.t["ink2"])
        ax.set_title(WL[wl], loc="left", fontsize=9.2, color=st.t["ink2"], pad=6)
    vrr.header2(fig, st, "Đa luồng: thông lượng theo số luồng, cả bốn phương pháp ở cùng số luồng", lines, 2, handles=handles)
    vr.save(fig, st, out, "fig_b5_threads", t3)


# ---------------------------------------------------------------------------------------------------------- README
def x(v: float, d: int = 2) -> str:
    return "-" if not (v == v) else f"×{v:.{d}f}"


def readme(df: pd.DataFrame, t: pd.DataFrame, t2: pd.DataFrame, t3: pd.DataFrame, d: Path, env: dict, jz: pd.DataFrame | None = None) -> None:
    jz = pd.DataFrame() if jz is None else jz
    exact = df[df.method != "juhasz"]
    n_err = int((exact.fp + exact.fn).sum())
    n_geos = int(exact.vs_geos_mismatch.fillna(0).clip(lower=0).sum())
    n_pts = int(df[df.method == "tristate"].n_points.sum())
    u, bd = t[t.workload == "uniform"], t[t.workload == "boundary"]
    faster_bd = [p for p, v in zip(bd.polygon, bd.tri_div_juh) if v >= 1.0]
    L = ["# Benchmark chuẩn: Tri-State so với Juhász, GEOS và slab", "",
         f"Một benchmark cố định (phiên bản 1) trên **{len(u)} quốc gia thật** (Natural Earth), chạy bằng một lệnh. Máy: {HW}. "
         f"Thời điểm: {env.get('when', '-')}. Sinh tự động bởi `python/report_benchmark.py` từ `results.csv` trong thư mục này.", "",
         "## Kết quả chính", "",
         f"1. **Độ chính xác.** Tri-State, GEOS và slab: **{n_err} điểm sai** trên toàn bộ {n_pts:,} điểm đo của Tri-State "
         f"(ground truth chính xác, predicate orient2d), và {n_geos} điểm khác GEOS. Juhász sai {rng(u.juh_err * 100, '.3f', '')}% trên điểm đều, "
         f"**{rng(bd.juh_err * 100, '.0f', '')}%** trên điểm sát biên.",
         f"2. **So với các phương pháp exact cùng loại:** Tri-State nhanh hơn GEOS **{rng(t.tri_div_geos, '.1f')}** và slab "
         f"**{rng(t.tri_div_slab)}** (trung vị ×{t.tri_div_geos.median():.1f} và ×{t.tri_div_slab.median():.2f}).",
         f"3. **So với Juhász:** trên điểm đều Tri-State {rng(u.tri_div_juh)} (trung vị ×{u.tri_div_juh.median():.2f})"
         + (", tức nhanh hơn hoặc ngang trong khi vẫn đúng tuyệt đối" if u.tri_div_juh.min() >= 0.97 else "") + f". Trên điểm sát biên {rng(bd.tri_div_juh)} (trung vị ×{bd.tri_div_juh.median():.2f}): "
         + (f"Tri-State nhanh hơn ở {', '.join(faster_bd)}; ở các quốc gia còn lại Juhász nhanh hơn" if faster_bd else "Juhász nhanh hơn")
         + f", nhưng đổi lại sai {rng(bd.juh_err * 100, '.0f', '')}% số điểm.", ]
    if len(t2):
        tri, juh = t2[t2.method == "tristate"].sort_values("res"), t2[t2.method == "juhasz"].sort_values("res")
        r0, j0, j1 = tri.iloc[0], juh.iloc[0], juh.iloc[-1]
        L.append(f"4. **Cân bằng thời gian · độ chính xác (VNM, Bảng 2):** Juhász giảm độ sai trên điểm đều từ {vrr.pct(j0.uniform_err)}% (res {int(j0.res)}) "
                 f"xuống {vrr.pct(j1.uniform_err)}% (res {int(j1.res)}) bằng cách tăng bộ nhớ {vrr.mb(j0.ram_bytes)} → {vrr.mb(j1.ram_bytes)} và tụt "
                 f"thông lượng {j0.uniform_mpts:.1f} → {j1.uniform_mpts:.1f} Mpts/s; trên điểm sát biên vẫn sai {rng(juh.boundary_err * 100, '.0f', '')}% "
                 f"ở mọi res. Tri-State ở res {int(r0.res)} đã đúng tuyệt đối với {vrr.mb(r0.ram_bytes)} và {r0.uniform_mpts:.1f} Mpts/s.")
    L.append(f"5. **Bộ nhớ:** Juhász {vrr.mb(u.juh_ram.min())}–{vrr.mb(u.juh_ram.max())}, Tri-State {vrr.mb(u.tri_ram.min())}–{vrr.mb(u.tri_ram.max())}; "
             f"GEOS {vrr.mb(u.geos_ram.min())}–{vrr.mb(u.geos_ram.max())} và slab {vrr.mb(u.slab_ram.min())}–{vrr.mb(u.slab_ram.max())} nhỏ nhất (chỉ lưu cạnh) "
             "nhưng chậm hơn nhiều (hình 4).")
    if len(t3):
        tm = int(t3.threads.max())
        def cell(m, wl, col):
            q = t3[(t3.method == m) & (t3.workload == wl) & (t3.threads == tm)]
            return float(q[col].iloc[0]) if len(q) else float("nan")
        L.append(f"6. **Đa luồng (Bảng 3, Hình 5):** với {tm} luồng, Tri-State đạt **{cell('tristate', 'uniform', 'mpts'):.0f} Mpts/s** trên điểm đều "
                 f"(×{cell('tristate', 'uniform', 'speedup'):.1f} so với một luồng) và {cell('tristate', 'boundary', 'mpts'):.0f} Mpts/s trên điểm sát biên "
                 f"(×{cell('tristate', 'boundary', 'speedup'):.1f}). Ở cùng số luồng, Tri-State ÷ Juhász / GEOS / slab = "
                 f"{x(cell('juhasz', 'uniform', 'tri_div'))} / {x(cell('geos', 'uniform', 'tri_div'), 1)} / {x(cell('slab', 'uniform', 'tri_div'))} "
                 f"trên điểm đều và {x(cell('juhasz', 'boundary', 'tri_div'))} / {x(cell('geos', 'boundary', 'tri_div'), 1)} / "
                 f"{x(cell('slab', 'boundary', 'tri_div'))} trên điểm sát biên (trung vị 7 nước).")
    h = rj.headline(jz)
    if h:
        L.append(f"{7 if len(t3) else 6}. {h}")
    L += ["", "## Định nghĩa benchmark (cố định — muốn đổi thì tạo phiên bản mới)", "",
          "| Thành phần | Giá trị |", "|---|---|",
          f"| Dữ liệu | {len(u)} quốc gia Natural Earth (đa giác + lỗ): " + ", ".join(f"{p} ({int(n):,} đỉnh, res {int(r)})" for p, n, r in
                                                                       zip(u.polygon, u.n_vertices, u.res)) + " |",
          f"| Khối lượng | **điểm đều** trong hộp bao ({int(u.n_points.max()) / 1e6:g}M điểm, seed 101) và **điểm sát biên** "
          f"({int(bd.n_points.max()) / 1e6:g}M điểm lệch 1e-3…1e-9° khỏi biên, gồm điểm trùng đỉnh và nằm trên cạnh; seed 102) |",
          "| Phương pháp | **Tri-State** (cấu hình mặc định hiện tại, exact; bố cục kho ô biên "
          + ", ".join(f"`{v}`" for v in sorted(df[df.method == "tristate"].layout.dropna().unique())) + ") · **Juhász** (polyfill H3 theo tâm ô + hash-join, xấp xỉ; dùng CÙNG encoder "
          "H3 vector với Tri-State, nên chỉ khác ở cấu trúc dữ liệu) · **GEOS 3.13 PreparedGeometry** (thư viện exact chuẩn mà PostGIS / Shapely "
          f"dùng) · **Slab theo x** ({env.get('simd', 'SIMD')}; cài đặt của dự án theo hướng phân dải, đối thủ exact mạnh nhất trong các lần đo — không phải "
          "Simba) |",
          "| Độ đúng | so với ground truth chính xác (x-bucket + orient2d) trên **mọi** điểm; GEOS làm oracle độc lập thứ hai |",
          "| Đo | Bảng 1–2 một luồng; làm nóng rồi **5 lượt xoay vòng** (mỗi lượt chạy cả 4 phương pháp, thứ tự xoay), lấy lượt nhanh nhất; xung nhịp lõi "
          "ghi ở mỗi hàng (`canary_ghz`) |",
          f"| Bảng 2 | VNM, res {', '.join(str(int(r)) for r in sorted(t2.res.unique()) if r > 0) if len(t2) else '-'}; 1M điểm đều (seed 103) + 1M "
          "điểm sát biên (seed 104) |",
          "| Bảng 3 (đa luồng, §14) | cùng dữ liệu và khối lượng như Bảng 1; "
          + (", ".join(str(int(v)) for v in sorted(t3.threads.unique())) if len(t3) else "-")
          + " luồng; MỌI phương pháp qua cùng sơ đồ chia khúc động (16384 điểm/khúc, bộ đếm nguyên tử); GEOS mỗi luồng một bản hình học riêng "
          "(context GEOS không dùng chung giữa các luồng được) |",
          *rj.definition_rows(jz),
          "| Tái lập | `bash scripts/run_benchmark.sh` (WSL; ~21 phút ở ~4 GHz, máy cắm sạc và mở nắp) — đo và sinh lại toàn bộ thư mục này |", "",
          "## Bảng 1 — Tốc độ (Mpts/s, một luồng) và độ chính xác", "",
          f"Tri-State, GEOS, slab: tổng {n_err} điểm sai trên mọi dòng. «÷» = thông lượng Tri-State ÷ phương pháp đó (> 1 là Tri-State nhanh hơn).", "",
          "| Quốc gia | res | Khối lượng | **Tri-State** | Juhász | Juhász sai | GEOS | Slab | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ slab |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for _, r in t.iterrows():
        L.append(f"| {r.polygon} ({int(r.n_vertices):,} đỉnh) | {int(r.res)} | {WL_SHORT[r.workload]} | **{r.tri:.1f}** | {r.juh:.1f} | {vrr.pct(r.juh_err)}% | "
                 f"{r.geos:.2f} | {r.slab:.1f} | {x(r.tri_div_juh)} | {x(r.tri_div_geos, 1)} | {x(r.tri_div_slab)} |")
    for wl, s in (("uniform", u), ("boundary", bd)):
        L.append(f"| **trung vị** | | {WL_SHORT[wl]} | **{s.tri.median():.1f}** | {s.juh.median():.1f} | {vrr.pct(s.juh_err.median())}% | {s.geos.median():.2f} | "
                 f"{s.slab.median():.1f} | {x(s.tri_div_juh.median())} | {x(s.tri_div_geos.median(), 1)} | {x(s.tri_div_slab.median())} |")
    L.append("")
    worst = t.loc[t.tri_div_slab.idxmax()]
    if worst.tri_div_slab > 6:
        L += [f"Slab chậm bất thường ở {worst.polygon} {WL_SHORT[worst.workload]} ({worst.slab:.1f} Mpts/s, Tri ÷ slab {x(worst.tri_div_slab)}). "
              "Phân dải theo x kém khi đa giác hẹp theo kinh độ nhưng dài theo vĩ độ"
              + (" (Chile dài khoảng 38° vĩ độ)" if worst.polygon == "CHL" else "")
              + ": mỗi dải chứa rất nhiều cạnh. Con số này lặp lại ở các phiên đo trước (E7 của Pha 5 và §12.5).", ""]
    if len(t2):
        L += ["## Bảng 2 — Đánh đổi thời gian · độ chính xác · bộ nhớ theo res (VNM)", "",
              "GEOS và slab không phụ thuộc res (một dòng mỗi phương pháp). Sai = % điểm phân loại sai so với ground truth.", "",
              "| Phương pháp | res | Bộ nhớ chỉ mục | Điểm đều: Mpts/s | Điểm đều: sai | Sát biên: Mpts/s | Sát biên: sai |", "|---|---|---|---|---|---|---|"]
        for m in METHODS:
            for _, r in t2[t2.method == m].sort_values("res").iterrows():
                name = f"**{SHORT[m]}**" if m == "tristate" else SHORT[m]
                L.append(f"| {name} | {int(r.res) if r.res > 0 else '—'} | {vrr.mb(r.ram_bytes)} | {r.uniform_mpts:.1f} | {vrr.pct(r.uniform_err)}% | "
                         f"{r.boundary_mpts:.1f} | {vrr.pct(r.boundary_err)}% |")
        L.append("")
    if len(t3):
        tm = int(t3.threads.max())
        L += ["## Bảng 3 — Đa luồng: thông lượng theo số luồng (Mpts/s, trung vị 7 nước)", "",
              "Mỗi ô: thông lượng tổng (×so với một luồng của chính phương pháp đó). «Tri ÷» = Tri-State ÷ phương pháp đó ở CÙNG số luồng. "
              f"Laptop hạ xung nhịp khi chạy toàn lõi; {int(t3.flagged.sum())} phép đo nhiều luồng có xung nhịp đổi > 15% trong lúc đo (vẫn giữ: "
              "chúng phản ánh máy khi chạy hết lõi; các phương pháp chạy xen kẽ trong cùng phép đo nên tỉ số vẫn công bằng)."]
        rep = repeatability(df)
        if len(rep):
            L[-1] += (f" Độ lặp lại trong lượt: cùng cấu hình một luồng đo hai lần (Bảng 1 và hàng 1 luồng ở đây, cách nhau vài phút) cho tỉ số "
                      f"trung vị ×{rep.median():.2f}, khoảng ×{rep.min():.2f}–{rep.max():.2f} trên {len(rep)} cặp. Vì vậy hệ số «×» của từng nước "
                      "có thể lệch cỡ đó (kể cả vượt số luồng khi phép đo một luồng gặp nhiễu); bảng chỉ dùng trung vị 7 nước.")
        L.append("")
        for wl in ("uniform", "boundary"):
            q = t3[t3.workload == wl]
            if not len(q):
                continue
            L += [f"**{WL[wl]}**", "", "| Luồng | **Tri-State** | Juhász | GEOS | Slab | Tri ÷ Juhász | Tri ÷ GEOS | Tri ÷ slab |",
                  "|---|---|---|---|---|---|---|---|"]
            for th in sorted(q.threads.unique()):
                r = {m: q[(q.method == m) & (q.threads == th)] for m in METHODS}
                def c(m, bold=False):
                    if not len(r[m]):
                        return "-"
                    v = f"{r[m].mpts.iloc[0]:.1f} (×{r[m].speedup.iloc[0]:.1f})"
                    return f"**{v}**" if bold else v
                def dv(m, d=2):
                    return x(r[m].tri_div.iloc[0], d) if len(r[m]) else "-"
                L.append(f"| {int(th)} | {c('tristate', True)} | {c('juhasz')} | {c('geos')} | {c('slab')} | {dv('juhasz')} | {dv('geos', 1)} | "
                         f"{dv('slab')} |")
            L.append("")
    L += rj.readme_section(jz)
    L += ["## Biểu đồ", "",
          "**Hình 1 — Thông lượng theo quốc gia.** Dưới tên mỗi quốc gia là độ sai của Juhász.", "", "![Hình 1](figures/fig_b1_throughput.png)", "",
          "**Hình 2 — Tốc độ và độ chính xác.** Trái: ba phương pháp exact (sai 0); phải: Juhász theo độ sai.", "",
          "![Hình 2](figures/fig_b2_speed_accuracy.png)", "",
          "**Hình 3 — Đánh đổi theo res (VNM).** Độ sai, bộ nhớ và thông lượng; GEOS và slab là mốc nằm ngang.", "",
          "![Hình 3](figures/fig_b3_tradeoff_vnm.png)", "",
          "**Hình 4 — Bộ nhớ chỉ mục.**", "", "![Hình 4](figures/fig_b4_memory.png)", "",
          *(["**Hình 5 — Đa luồng.** Thông lượng theo số luồng, bốn phương pháp ở cùng số luồng (trục log).", "",
             "![Hình 5](figures/fig_b5_threads.png)", ""] if len(t3) else []),
          *rj.figures_md(jz),
          "Bảng số liệu của từng hình nằm trong `figures/tables/`.", "",
          "## Giới hạn", "",
          "- Một máy; Bảng 1–2 một luồng, Bảng 3 tới 12 luồng; số tuyệt đối đổi theo máy. Thứ hạng giữa các phương pháp đã được kiểm lại trên Intel Xeon 8375C (AVX-512, AWS) ở "
          "`docs/spec.md` §10 và §12.5.",
          "- Slab là cài đặt của dự án, không phải Simba. Juhász được cài theo mô tả của bài báo và dùng encoder vector nhanh của dự án; bản dùng "
          "libh3 gốc chỉ đạt 1.05–1.57 Mpts/s, chậm hơn 8–16 lần (E7 trong `rerun_opt/` của `docs/results/history.zip`).",
          "- Điểm sát biên là kịch bản xấu nhất cho cách xấp xỉ theo ô; tỉ lệ điểm như vậy trong dữ liệu thực tế phụ thuộc ứng dụng.",
          "- res của mỗi quốc gia cố định như thí nghiệm E7 (để bảng băm của Juhász vừa bộ nhớ); ảnh hưởng của res thể hiện ở Bảng 2."]
    if len(t3):
        tm = int(t3.threads.max())
        nb = int(bd.n_points.max())
        chunks = -(-nb // 16384)
        fast = t3[(t3.workload == "boundary") & (t3.threads == tm) & t3.method.isin(["tristate", "juhasz"])]
        ms = sorted(nb / (v * 1e6) * 1e3 for v in fast.mpts)
        L.append(f"- Bảng 3, điểm sát biên: {nb / 1e6:g}M điểm chỉ là {chunks} khúc, nên ở {tm} luồng mỗi luồng nhận ~{chunks / tm:.1f} khúc (trần hiệu suất "
                 f"chia việc ~{chunks / tm / -(-chunks // tm) * 100:.0f}%) và mỗi lượt đo của Tri-State / Juhász chỉ "
                 + (f"~{ms[0]:.0f}–{ms[-1]:.0f} ms" if ms else "vài chục ms") + "; số đo ở đây nhiễu hơn điểm đều (10M điểm), đọc xu hướng hơn là từng bậc.")
    L += rj.limitation_rows(jz)
    L += [f"- Điều kiện đo: {vr.CLOCK_NOTE}.", ""]
    (d / "README.md").write_text("\n".join(L), encoding="utf-8", newline="\n")
    print("  ✓ README.md")


# --------------------------------------------------------------------------------------------------------- main
def env_info(d: Path) -> dict:
    info = {}
    env = d / "phase5_env.txt"
    if env.exists():
        for line in env.read_text(encoding="utf-8").splitlines():
            if line.startswith("model name"):
                info["model"] = line.split(":", 1)[1].strip()
            elif line.startswith("machine (DMI)"):
                info["dmi"] = line.split(":", 1)[1].strip()
            elif line.startswith("avx2_supported"):
                info["simd"] = "AVX-512" if "avx512_supported=1" in line else ("AVX2" if "avx2_supported=1" in line else "vô hướng")
    log = d / "bench_log.txt"
    if log.exists():
        first = log.read_text(encoding="utf-8").splitlines()[:1]
        if first and first[0].startswith("bench start"):
            info["when"] = first[0].replace("bench start ", "")
    return info


def main() -> None:
    global HW
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", type=Path, required=True)
    ap.add_argument("--theme", choices=["light", "dark", "both"], default="light")
    ap.add_argument("--dpi", type=int, default=150)
    a = ap.parse_args()
    df = load(a.dir)
    info = env_info(a.dir)
    model = info.get("model", "CPU không rõ").replace("(R)", "").replace("(TM)", "").replace(" CPU", "").replace(" with Radeon Graphics", "")
    dmi = info.get("dmi", "")
    where = f" (AWS {dmi.split()[-1]})" if ("Amazon" in dmi or "EC2" in dmi) else (", WSL2" if "Ryzen" in model else "")
    HW = f"{model}{where}, {info.get('simd', 'SIMD')}"
    LABEL["slab"] = f"Slab theo x, {info.get('simd', 'SIMD')} (exact)"
    th = pd.to_numeric(df.threads, errors="coerce").fillna(1) if "threads" in df else pd.Series(1, index=df.index)
    parts = [f"{name} {g.median():.2f} GHz ({g.min():.2f}–{g.max():.2f})" for name, g in
             (("hàng một luồng", df.canary_ghz[th == 1].dropna()), ("hàng nhiều luồng", df.canary_ghz[th > 1].dropna())) if len(g)]
    vr.CLOCK_NOTE = f"Xung nhịp lõi ước lượng (canary): {', '.join(parts)}; {HW}" if parts else HW
    global EXACT_ERR
    ex = df[df.method != "juhasz"]
    EXACT_ERR = int((ex.fp + ex.fn).sum())
    t, t2, t3 = table1(df), table2(df), table3(df)
    jz = rj.load(a.dir)
    out = a.dir / "figures"
    for th in (["light", "dark"] if a.theme == "both" else [a.theme]):
        st = BStyle(th, False, a.dpi, ["png"])
        fig_b1(t, st, out)
        fig_b2(t, st, out)
        fig_b3(t2, st, out)
        fig_b4(t, st, out)
        if len(t3):
            fig_b5(t3, st, out)
        if len(jz):
            rj.fig_b6(jz, st, out)
            rj.fig_b7(a.dir, jz, st, out)
            rj.fig_b8(jz, st, out)
    readme(df, t, t2, t3, a.dir, info, jz)


if __name__ == "__main__":
    main()
