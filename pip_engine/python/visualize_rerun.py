#!/usr/bin/env python3
"""Biểu đồ và bảng cho lần đo lại sau các tối ưu §12 (spec §12.5) — dùng lại kiểu dáng của visualize_results.py (Pandas + Matplotlib).

    python python/visualize_rerun.py --csv docs/results/rerun_opt/results.csv --out docs/results/rerun_opt/figures
    python python/visualize_rerun.py --csv docs/results/rerun_opt_c6i/results.csv --out docs/results/rerun_opt_c6i/figures

Đầu vào là results.csv của `phase5_bench e1 e3 e4 e7`: ở mỗi cấu hình có «tristate» (engine hiện tại, mọi tối ưu §12 bật) và
«tristate_phase5» (engine như lúc đo Pha 4–6, đo trên CÙNG chỉ mục, cùng phiên). Phần cứng và xung nhịp đọc từ phase5_env.txt cạnh CSV.

    fig10_pareto_<khối lượng>  Pareto ba mục tiêu theo res (E4): thông lượng ↑, độ sai ↓, bộ nhớ ↓. Mỗi đa giác một cột; hàng trên là
                               thông lượng, hàng dưới là bộ nhớ. Trục trái của mỗi ô: Tri-State theo res (độ sai luôn 0); trục phải:
                               Juhász theo độ sai (log). Ô vuông rỗng = cấu hình Juhász bị một cấu hình Tri-State «trội» (nhanh hơn
                               hoặc bằng, nhỏ hơn hoặc bằng, và đúng); ô vuông đặc = không bị trội (Juhász đổi độ sai lấy tốc độ/bộ nhớ).
    fig11_before_after         Tri-State engine Pha 4–6 → engine hiện tại, cạnh Juhász (E1/E3/E7, cùng phiên); nhãn = × sau ÷ trước
    summary_rerun.md           bảng trước/sau, Tri ÷ Juh, Pareto theo đa giác × khối lượng, kiểm chứng (0 điểm sai)
Mỗi hình có bảng CSV đi kèm trong <out>/tables/.
"""
from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import visualize_results as vr  # noqa: E402

T = "throughput_mpts"
NEW, OLD, JUH = "tristate", "tristate_phase5", "juhasz"
TOL = 0.05  # «trội trong sai số đo»: Tri-State chậm hơn Juhász không quá 5% (nhiễu lặp lại của một phép đo đơn lẻ)
OLD_COLOR = {"light": "#86b0e6", "dark": "#35618f"}  # cùng sắc Tri-State, nhạt hơn = phiên bản cũ (kèm marker rỗng + nét đứt)
LABEL = {NEW: "Tri-State hiện tại (mọi tối ưu §12)", OLD: "Tri-State engine Pha 4–6 (trước §12)",
         JUH: "Juhász (tâm ô + hash-join, encoder vector)"}
WL = {"uniform": "điểm đều", "cluster": "cụm Gaussian", "boundary": "điểm bám biên"}
HW = "một luồng"  # đặt lại trong main() từ phase5_env.txt


class RerunStyle(vr.Style):
    def color(self, key: str) -> str:
        return OLD_COLOR[self.name] if key == OLD else super().color(key)

    def label(self, key: str) -> str:
        return LABEL.get(key) or super().label(key)


# ------------------------------------------------------------------------------------------------------------ dữ liệu
def load(csv: Path) -> pd.DataFrame:
    df = vr.load(csv)
    for c in ("tp", "tn", "fp", "fn", "ram_bytes", "n_points", "res", "n_vertices", "vs_geos_mismatch"):
        df[c] = pd.to_numeric(df[c], errors="coerce")
    n = df.tp + df.tn + df.fp + df.fn
    df["err"] = (df.fp + df.fn) / n.where(n > 0)
    return df


def sel(df: pd.DataFrame, method: str, **kw) -> pd.DataFrame:
    d = df[df.method == method]
    if method in (NEW, JUH):
        d = d[d.encoder == "vec"]  # bỏ bản encoder libh3 (E1/E7)
    for k, v in kw.items():
        d = d[d[k] == v]
    return d


def val(df: pd.DataFrame, method: str, col: str = T, **kw) -> float:
    d = sel(df, method, **kw)
    return float(d[col].iloc[0]) if len(d) else float("nan")


def mb(b: float) -> str:
    """Kích thước có đơn vị (KB dưới 1 MB) để chỉ mục vài KB của Juhász không hiện thành «0.00»."""
    if not (b == b):
        return "-"
    if b < 1e6:
        return f"{b / 1e3:.1f} KB" if b < 1e5 else f"{b / 1e3:.0f} KB"
    return f"{b / 1e6:.2f} MB" if b < 1e8 else f"{b / 1e6:.0f} MB"


def wrap(lines: list[str], fig_w: float) -> list[str]:
    import textwrap
    width = max(60, int(fig_w * 14.5))  # ~14.5 ký tự/inch ở cỡ chữ 8.6
    return [w for s in lines for w in textwrap.wrap(s, width)]


def pct(e: float) -> str:
    if not (e == e):
        return "-"
    v = 100.0 * e
    return "0" if v == 0 else (f"{v:.3f}" if v < 0.1 else (f"{v:.2f}" if v < 10 else f"{v:.1f}"))


def bytes_fmt(v: float, _pos=None) -> str:
    if v >= 1e9:
        return f"{v / 1e9:g} GB"
    if v >= 1e6:
        return f"{v / 1e6:g} MB"
    if v >= 1e3:
        return f"{v / 1e3:g} KB"
    return f"{v:g} B"


def err_fmt(v: float, _pos=None) -> str:
    return f"{v:g}%"


# Dải đầu theo inch: tiêu đề, n dòng phụ đề, chú giải (ncol mục/hàng), rồi tiêu đề ô (như vr.head_in nhưng phụ đề nhiều dòng).
def head_h(n_lines: int, n_keys: int, ncol: int) -> float:
    rows = 0 if n_keys < 2 else math.ceil(n_keys / ncol)
    return 0.80 + 0.19 * (n_lines - 1) + 0.27 * rows + 0.34


def header2(fig, st: RerunStyle, title: str, lines: list[str], ncol: int, handles=None, keys: list[str] | None = None) -> None:
    h = fig.get_figheight()
    fig.text(0.015, 1 - 0.10 / h, title, ha="left", va="top", fontsize=12.5, fontweight="bold", color=st.t["ink"])
    for i, s in enumerate(lines):
        fig.text(0.015, 1 - (0.43 + 0.19 * i) / h, s, ha="left", va="top", fontsize=8.6, color=st.t["ink2"])
    y = 1 - (0.76 + 0.19 * (len(lines) - 1)) / h
    if handles is None and keys:
        from matplotlib.patches import Patch
        handles = [Patch(facecolor=st.color(k), edgecolor="none", label=st.label(k)) for k in keys]
    if handles:
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.015, y), ncol=ncol, fontsize=8.4, labelcolor=st.t["ink2"],
                   handlelength=2.4 if handles and isinstance(handles[0], Line2D) else 1.1, handleheight=1.1, columnspacing=1.8, borderaxespad=0)


# ------------------------------------------------------------------------------------------------- Pareto (E4)
def pareto_points(df: pd.DataFrame) -> pd.DataFrame:
    d = df[df.experiment == "e4"]
    rows = []
    for poly in vr.poly_order(d.polygon):
        for wl in [w for w in ("uniform", "cluster", "boundary") if w in set(d.workload)]:
            q = d[(d.polygon == poly) & (d.workload == wl)]
            for m in (NEW, OLD, JUH):
                for _, r in sel(q, m).sort_values("res").iterrows():
                    rows.append(dict(polygon=poly, n_vertices=int(r.n_vertices), workload=wl, method=m, res=int(r.res), throughput_mpts=float(r[T]),
                                     ram_bytes=int(r.ram_bytes), err=float(r.err), fp=int(r.fp), fn=int(r.fn), n_points=int(r.n_points),
                                     canary_ghz=float(r.canary_ghz) if "canary_ghz" in r else float("nan"),
                                     note=str(r.note) if "note" in r and r.note == r.note else ""))
    p = pd.DataFrame(rows)
    if p.empty:
        return p
    status, by = [], []
    for _, r in p.iterrows():
        if r.method != JUH:
            status.append("")
            by.append("")
            continue
        t = p[(p.polygon == r.polygon) & (p.workload == r.workload) & (p.method == NEW)]
        better_err = r.err > 0  # Tri-State luôn sai 0 (kiểm ở bảng kiểm chứng)
        strict = t[(t[T] >= r[T]) & (t.ram_bytes <= r.ram_bytes) & (better_err | (t[T] > r[T]) | (t.ram_bytes < r.ram_bytes))]
        loose = t[(t[T] >= (1 - TOL) * r[T]) & (t.ram_bytes <= r.ram_bytes)]
        if len(strict):
            status.append("bi_troi")
            by.append(",".join(str(int(x)) for x in strict.res))
        elif len(loose):
            status.append("troi_trong_sai_so")
            by.append(",".join(str(int(x)) for x in loose.res))
        else:
            status.append("khong_bi_troi")
            by.append("")
    p["juhasz_status"] = status
    p["dominated_by_tristate_res"] = by
    return p


def fig_pareto(p: pd.DataFrame, st: RerunStyle, out: Path, wl: str) -> None:
    q = p[p.workload == wl]
    if q.empty:
        return
    polys = vr.poly_order(q.polygon)
    nc = len(polys)
    handles = [
        Line2D([], [], color=st.color(NEW), lw=1.9, marker="o", ms=5.6, mfc=st.color(NEW), mec=st.t["surface"], mew=1.0, label=LABEL[NEW]),
        Line2D([], [], color=st.color(OLD), lw=1.3, ls=(0, (3, 2)), marker="o", ms=5.0, mfc=st.t["surface"], mec=st.color(OLD), mew=1.4,
               label=LABEL[OLD]),
        Line2D([], [], color=st.color(NEW), lw=1.0, ls=(0, (4, 3)), label="mốc: Tri-State hiện tại nhanh nhất (trên) / nhỏ nhất (dưới)"),
        Line2D([], [], color=st.color(JUH), lw=1.1, marker="s", ms=5.2, mfc=st.color(JUH), mec=st.color(JUH), label="Juhász không bị Tri-State trội"),
        Line2D([], [], color=st.color(JUH), lw=0, marker="s", ms=5.2, mfc=st.t["surface"], mec=st.color(JUH), mew=1.4,
               label="Juhász bị Tri-State trội (nhanh hơn, nhỏ hơn và đúng)"),
    ]
    n_pts = int(q.n_points.max())
    jj = q[q.method == JUH]
    nd = int((jj.juhasz_status == "khong_bi_troi").sum())
    tol = int((jj.juhasz_status == "troi_trong_sai_so").sum())
    lines = [f"E4, {n_pts / 1e6:g}M điểm mỗi cấu hình, {HW}. Tri-State sai 0 ở mọi res (trục trái mỗi ô); Juhász theo độ sai (trục phải, log).",
             f"Juhász: {len(jj) - nd - tol}/{len(jj)} cấu hình bị một cấu hình Tri-State trội, {tol} trội trong sai số đo ({TOL:.0%}), "
             f"{nd} không bị trội (đổi độ sai lấy tốc độ hoặc bộ nhớ)."]
    cell_h, foot = 2.7, vr.FOOT_IN + 0.32
    fig_w = 3.3 * nc + 1.0
    ncol = 3 if fig_w >= 13 else 2
    lines = wrap(lines, fig_w)
    hd = head_h(len(lines), len(handles), ncol)
    fig_h = 2 * cell_h + hd + foot + 0.25
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(2, nc, left=0.95 / fig_w, right=0.992, top=1 - hd / fig_h, bottom=foot / fig_h, wspace=0.30, hspace=0.36)
    metrics = [(T, "Mpts/s (triệu điểm/giây)", False), ("ram_bytes", "bộ nhớ chỉ mục (log)", True)]
    for r, (col, ylab, logy) in enumerate(metrics):
        vals = q[col].astype(float)
        lo, hi = (vals[vals > 0].min() / 2.2, vals.max() * 2.2) if logy else (0.0, vals.max() * 1.16)
        for c, poly in enumerate(polys):
            qq = q[q.polygon == poly]
            sub = gs[r, c].subgridspec(1, 2, width_ratios=[1.0, 1.5], wspace=0.2)  # đủ rộng để nhãn res cuối không dính nhãn % đầu
            axl = fig.add_subplot(sub[0, 0])
            axr = fig.add_subplot(sub[0, 1], sharey=axl)
            # --- trái: Tri-State theo res (độ sai 0)
            tn, to = qq[qq.method == NEW].sort_values("res"), qq[qq.method == OLD].sort_values("res")
            ress = sorted(set(tn.res) | set(to.res))
            xi = {x: i for i, x in enumerate(ress)}
            vr.style_axes(axl, st, ylabel=ylab if c == 0 else None)
            if logy:
                axl.set_yscale("log")
            axl.plot([xi[x] for x in to.res], to[col], color=st.color(OLD), lw=1.3, ls=(0, (3, 2)), marker="o", ms=5.0, mfc=st.t["surface"],
                     mec=st.color(OLD), mew=1.4, zorder=3)
            axl.plot([xi[x] for x in tn.res], tn[col], color=st.color(NEW), lw=1.9, marker="o", ms=5.6, mfc=st.color(NEW), mec=st.t["surface"],
                     mew=1.0, zorder=4)
            axl.set_xticks(range(len(ress)))
            axl.set_xticklabels([str(x) for x in ress], fontsize=7.4, color=st.t["ink2"])
            axl.set_xlim(-0.6, len(ress) - 0.4)
            axl.set_ylim(lo, hi)
            # --- phải: Juhász theo độ sai (log)
            j = qq[qq.method == JUH].sort_values("res")
            vr.style_axes(axr, st)
            axr.set_xscale("log")
            pos = j.err[j.err > 0] * 100.0
            xlo = (pos.min() / 2.5) if len(pos) else 1e-3
            xhi = min(130.0, (pos.max() * 2.5) if len(pos) else 100.0)
            ex = (j.err * 100.0).clip(lower=xlo * 1.05)  # độ sai 0 (hiếm) vẽ ở mép trái và ghi rõ trong nhãn
            axr.plot(ex, j[col], color=st.color(JUH), lw=1.1, zorder=2)
            for (_, row), x in zip(j.iterrows(), ex):
                filled = row.juhasz_status == "khong_bi_troi"
                axr.plot([x], [row[col]], marker="s", ms=5.2, mfc=st.color(JUH) if filled else st.t["surface"], mec=st.color(JUH),
                         mew=1.4, lw=0, zorder=3)
                odd = int(row.res) % 2 == 1  # res lẻ ghi bên trái, chẵn bên phải: các điểm xếp dọc (điểm bám biên) không chồng nhãn
                axr.annotate(f"r{int(row.res)}" + (" (0%)" if row.err == 0 else ""), (x, row[col]), xytext=(-5 if odd else 5, 1.5),
                             textcoords="offset points", ha="right" if odd else "left", va="center", fontsize=6.6, color=st.t["ink2"], zorder=5)
            if len(tn):
                ref = float(tn[col].max()) if col == T else float(tn[col].min())
                axr.axhline(ref, color=st.color(NEW), lw=1.0, ls=(0, (4, 3)), zorder=1)
                axl.axhline(ref, color=st.color(NEW), lw=1.0, ls=(0, (4, 3)), zorder=1)
            axr.set_xlim(xlo, xhi)
            # dải hẹp (< ~1.5 thập phân, vd. điểm bám biên 15–100%): thêm vạch 2× và 5× để trục vẫn đọc được
            axr.xaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 2.0, 5.0) if math.log10(xhi / xlo) < 1.6 else (1.0,)))
            axr.xaxis.set_major_formatter(FuncFormatter(err_fmt))
            axr.xaxis.set_minor_locator(NullLocator())
            axr.tick_params(axis="x", labelsize=7.2, labelcolor=st.t["ink2"])
            axr.tick_params(labelleft=False)
            if logy:
                axl.yaxis.set_major_locator(LogLocator(base=10))
                axl.yaxis.set_major_formatter(FuncFormatter(bytes_fmt))
                axl.yaxis.set_minor_locator(NullLocator())
            axl.tick_params(axis="y", labelsize=7.4)
            if r == 0:
                nv = int(qq.n_vertices.max())
                axl.set_title(f"{poly} ({nv:,} đỉnh)", loc="left", fontsize=9, color=st.t["ink"], pad=6)
            if r == len(metrics) - 1:
                axl.set_xlabel("res · Tri-State (sai 0)", fontsize=7.6, color=st.t["ink2"])
                axr.set_xlabel("độ sai Juhász (% điểm, log)", fontsize=7.6, color=st.t["ink2"])
    header2(fig, st, f"Pareto thông lượng · độ sai · bộ nhớ theo res — {WL[wl]}", lines, ncol, handles=handles)
    vr.save(fig, st, out, f"fig10_pareto_{wl}", q.drop(columns=["canary_ghz"]))


# ---------------------------------------------------------------------------------------------- trước / sau
CLOCK_NOTE_FLAG = "xung_nhip_doi_trong_phep_do"  # ghi bởi phase5_bench khi canary trước/sau một phép đo lệch > 15%


def clock_flag(q: pd.DataFrame, res: int) -> bool:
    """Cặp trước/sau (tristate, tristate_phase5) đáng ngờ về xung nhịp: một trong hai phép đo bị đánh dấu đổi xung nhịp giữa chừng,
    hoặc canary của hai phép đo lệch nhau > 5%. Trên laptop xung nhịp trôi được (§12.2), nên × của các cặp này không tin cậy."""
    a, b = sel(q, NEW, res=res), sel(q, OLD, res=res)
    if a.empty or b.empty:
        return False
    notes = {str(x) for x in list(a.note) + list(b.note)}
    ca, cb = float(a.canary_ghz.iloc[0]), float(b.canary_ghz.iloc[0])
    return CLOCK_NOTE_FLAG in notes or (ca == ca and cb == cb and abs(ca / cb - 1.0) > 0.05)


def before_after_rows(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for exp in ("e1", "e3", "e7"):
        d = df[df.experiment == exp]
        for poly in vr.poly_order(d.polygon):
            for wl in [w for w in ("uniform", "cluster", "boundary") if w in set(d.workload)]:
                q = d[(d.polygon == poly) & (d.workload == wl)]
                for res in sorted(x for x in q.res.unique() if x > 0):
                    new, old, juh = (val(q, m, res=res) for m in (NEW, OLD, JUH))
                    if math.isnan(new) or math.isnan(old):
                        continue
                    avx2 = val(q, "tristate_avx2", res=res)
                    rows.append(dict(experiment=exp, polygon=poly, n_vertices=int(q.n_vertices.max()), workload=wl, res=int(res),
                                     clock_flag=clock_flag(q, res),
                                     n_points=int(sel(q, NEW, res=res).n_points.iloc[0]), phase5_mpts=old, now_mpts=new, speedup=new / old,
                                     juhasz_mpts=juh, tri_div_juh_before=old / juh if juh == juh else float("nan"),
                                     tri_div_juh_after=new / juh if juh == juh else float("nan"),
                                     juhasz_err=val(q, JUH, "err", res=res), juhasz_fpr=val(q, JUH, "fpr", res=res), juhasz_fnr=val(q, JUH, "fnr", res=res),
                                     tri_ram=val(q, NEW, "ram_bytes", res=res), tri_phase5_ram=val(q, OLD, "ram_bytes", res=res),
                                     juh_ram=val(q, JUH, "ram_bytes", res=res), now_avx2_mpts=avx2,
                                     canary_ghz=val(q, NEW, "canary_ghz", res=res)))
    return pd.DataFrame(rows)


def bars(ax, st: RerunStyle, groups: list[str], series: dict[str, list[float]], keys: list[str], top_labels: dict[str, list[str]]) -> None:
    """Như vr.grouped_bars nhưng nhãn trên cột là chuỗi tùy ý (ở đây: × sau ÷ trước)."""
    ng, ns = len(groups), len(keys)
    ax.set_xlim(-0.5, ng - 0.5)
    slot_px = vr.px(ax, "x") / ng
    gap_px = 2.0
    bar_px = min(0.22 * ax.figure.dpi, (0.8 * slot_px - gap_px * (ns - 1)) / ns)
    dxp = 1.0 / slot_px
    total_px = ns * bar_px + (ns - 1) * gap_px
    for gi in range(ng):
        start = gi - total_px * dxp / 2.0
        for si, k in enumerate(keys):
            v = series[k][gi]
            if v is None or (isinstance(v, float) and math.isnan(v)):
                continue
            x0 = start + si * (bar_px + gap_px) * dxp
            vr.rbar(ax, st, x0, bar_px * dxp, v, st.color(k))
            if k in top_labels and top_labels[k][gi]:
                ax.text(x0 + bar_px * dxp / 2.0, v, top_labels[k][gi], ha="center", va="bottom", fontsize=7.0, color=st.t["ink"], zorder=5)
    ax.set_xticks(range(ng))
    ax.set_xticklabels(groups, fontsize=8.0, color=st.t["ink2"])


def fig_before_after(ba: pd.DataFrame, st: RerunStyle, out: Path) -> None:
    if ba.empty:
        return
    keys = [OLD, NEW, JUH]
    wls = [w for w in ("uniform", "boundary") if w in set(ba.workload)]
    synth = ba[ba.polygon.str.match(r"^F\d")]
    real = ba[ba.experiment == "e7"]
    cols = [("synth", r) for r in sorted(synth.res.unique())] + ([("real", None)] if len(real) else [])
    widths = [3 if kind == "synth" else max(3, real.polygon.nunique()) for kind, _ in cols]
    ok = ba[~ba.clock_flag]  # dải và trung vị chỉ tính các cặp đo cùng xung nhịp
    b = ok[ok.workload == "boundary"].speedup
    u = ok[ok.workload == "uniform"].speedup
    n_flag = int(ba[ba.workload.isin(wls)].clock_flag.sum())
    lines = [f"Cùng phiên, cùng chỉ mục, {HW}. Nhãn trên cột = thông lượng hiện tại ÷ engine Pha 4–6; cả hai engine 0 điểm sai.",
             f"Bám biên ×{b.min():.2f}–{b.max():.2f} (trung vị ×{b.median():.2f}); điểm đều ×{u.min():.2f}–{u.max():.2f} (trung vị ×{u.median():.2f})"
             + (f"; * = xung nhịp đổi trong phép đo hoặc lệch > 5% giữa hai bên ({n_flag} cặp, không tính vào dải)." if n_flag else ".")]
    fig_w = 1.15 * sum(widths) + 1.2
    lines = wrap(lines, fig_w)
    hd = head_h(len(lines), len(keys), 3)
    fig_h = 2.9 * len(wls) + hd + vr.FOOT_IN
    fig, axes = plt.subplots(len(wls), len(cols), figsize=(fig_w, fig_h), squeeze=False, gridspec_kw=dict(width_ratios=widths))
    fig.subplots_adjust(left=0.06, right=0.99, top=1 - hd / fig_h, bottom=vr.FOOT_IN / fig_h, wspace=0.14, hspace=0.45)
    for r, wl in enumerate(wls):
        sub_r = ba[ba.workload == wl]
        row_max = float(sub_r[["phase5_mpts", "now_mpts", "juhasz_mpts"]].max().max())
        for c, (kind, res) in enumerate(cols):
            ax = axes[r][c]
            if kind == "synth":
                q = sub_r[sub_r.polygon.str.match(r"^F\d") & (sub_r.res == res)]
                q = q.set_index("polygon").reindex(vr.poly_order(q.polygon)).reset_index()
                groups = [vr.poly_label(p) for p in q.polygon]
                title = f"tổng hợp, res {res} · {WL[wl]} ({'E1' if wl == 'uniform' else 'E3'})"
            else:
                q = sub_r[sub_r.experiment == "e7"]
                order = [p for p in ("VNM", "NOR", "IDN", "CHL", "USA", "RUS", "CAN") if p in set(q.polygon)]
                q = q.set_index("polygon").reindex(order).reset_index()
                groups = [f"{p}\nres {int(x)}" for p, x in zip(q.polygon, q.res)]
                title = f"Natural Earth · {WL[wl]} (E7)"
            if q.empty:
                ax.axis("off")
                continue
            ax.set_ylim(0, row_max * 1.16)
            vr.style_axes(ax, st, ylabel="Mpts/s (triệu điểm/giây)" if c == 0 else None)
            fig.canvas.draw()
            series = {OLD: list(q.phase5_mpts), NEW: list(q.now_mpts), JUH: list(q.juhasz_mpts)}
            bars(ax, st, groups, series, keys, {NEW: [f"×{x:.2f}" + ("*" if f else "") for x, f in zip(q.speedup, q.clock_flag)]})
            ax.set_title(title, loc="left", fontsize=8.8, color=st.t["ink2"], pad=6)
    header2(fig, st, "Tri-State trước và sau các tối ưu §12, cạnh Juhász", lines, 3, keys=keys)
    vr.save(fig, st, out, "fig11_before_after", ba.drop(columns=["canary_ghz"]))


# ------------------------------------------------------------------------------------------------------- tóm tắt
def md_table(head: list[str], rows: list[list]) -> list[str]:
    return vr.md_table(head, rows)


def x2(v: float) -> str:
    return "-" if not (v == v) else f"×{v:.2f}"


def summary(df: pd.DataFrame, ba: pd.DataFrame, p: pd.DataFrame, out: Path) -> None:
    L = [f"# Đo lại sau các tối ưu §12 — {HW}", "",
         "Sinh tự động bởi `python/visualize_rerun.py`. «Tri-State hiện tại» = cấu hình mặc định (lưới con G=4/E=64, tầng C gọn, kernel quét "
         "lai, fallback thích nghi); «engine Pha 4–6» = `tristate_phase5` (tắt cả bốn), đo trên cùng chỉ mục trong cùng phiên.", ""]
    if vr.CLOCK_NOTE:
        L += [f"Điều kiện đo: {vr.CLOCK_NOTE}.", ""]
    # kiểm chứng
    ex = df[~df.method.str.startswith("juhasz")]
    tri = df[df.method.str.startswith("tristate")]
    L += ["## Kiểm chứng", ""]
    L += md_table(["nhóm", "số hàng", "điểm sai so với ground truth", "điểm khác GEOS"],
                  [["mọi phương pháp exact (Tri-State, GEOS, R-tree, slab, ground truth)", len(ex), int((ex.fp + ex.fn).sum()),
                    int(ex.vs_geos_mismatch.fillna(0).clip(lower=0).sum())],
                   ["  trong đó Tri-State (mọi biến thể)", len(tri), int((tri.fp + tri.fn).sum()), int(tri.vs_geos_mismatch.fillna(0).clip(lower=0).sum())]])
    L.append("")
    # trước / sau
    if len(ba):
        L += ["## Trước / sau (E1, E3, E7)", "", "× = Tri-State hiện tại ÷ engine Pha 4–6 (thông lượng, cùng phiên). Tri ÷ Juh dùng Juhász encoder vector "
              "cùng res. `*` = cặp có xung nhịp đổi trong phép đo hoặc canary hai bên lệch > 5%: × không tin cậy, không tính vào dải dưới đây.", ""]
        for wl in ("uniform", "cluster", "boundary"):
            s = ba[(ba.workload == wl) & ~ba.clock_flag]
            nf = int(((ba.workload == wl) & ba.clock_flag).sum())
            if len(s):
                L.append(f"- **{WL[wl]}**: × {s.speedup.min():.2f}–{s.speedup.max():.2f} (trung vị ×{s.speedup.median():.3f}); Tri ÷ Juh trung vị "
                         f"{s.tri_div_juh_before.median():.2f} → {s.tri_div_juh_after.median():.2f}" + (f" ({nf} cặp `*` không tính)." if nf else "."))
        L.append("")
        has_avx2 = ba.now_avx2_mpts.notna().any()
        head = ["thí nghiệm", "đa giác", "res", "khối lượng", "Pha 4–6 (Mpts/s)", "hiện tại", "×", "Juhász", "Tri ÷ Juh trước → sau", "Juhász sai %",
                "bộ nhớ Tri / Pha 4–6 / Juh"] + (["hiện tại ép AVX2"] if has_avx2 else [])
        rows = []
        for _, r in ba.iterrows():
            rows.append([r.experiment, r.polygon, r.res, WL[r.workload], f"{r.phase5_mpts:.2f}", f"{r.now_mpts:.2f}",
                         x2(r.speedup) + ("`*`" if r.clock_flag else ""),
                         f"{r.juhasz_mpts:.2f}", f"{r.tri_div_juh_before:.2f} → {r.tri_div_juh_after:.2f}", pct(r.juhasz_err),
                         f"{mb(r.tri_ram)} / {mb(r.tri_phase5_ram)} / {mb(r.juh_ram)}"] + ([f"{r.now_avx2_mpts:.2f}"] if has_avx2 else []))
        L += md_table(head, rows)
        L.append("")
    # Pareto
    if len(p):
        L += ["## Pareto theo res (E4)", "",
              "Một cấu hình Juhász (res r) **bị trội** nếu có một res của Tri-State hiện tại vừa nhanh hơn hoặc bằng, vừa tốn bộ nhớ ít hơn hoặc bằng "
              "(và Tri-State luôn sai 0). **Trội trong sai số đo**: như trên nhưng Tri-State chậm hơn không quá "
              f"{TOL:.0%}. **Không bị trội**: Juhász ở res đó nhanh hơn hoặc nhỏ hơn mọi cấu hình Tri-State, đổi lại bằng độ sai ghi ở cột «sai».", ""]
        head = ["đa giác", "khối lượng", "Tri-State nhanh nhất: res · Mpts/s · bộ nhớ", "Tri-State nhỏ nhất: res · bộ nhớ · Mpts/s",
                "Juhász theo res: sai % · Mpts/s · bộ nhớ · trạng thái"]
        rows = []
        for poly in vr.poly_order(p.polygon):
            for wl in ("uniform", "cluster", "boundary"):
                q = p[(p.polygon == poly) & (p.workload == wl)]
                if q.empty:
                    continue
                tn = q[q.method == NEW]
                f = tn.loc[tn[T].idxmax()]
                s = tn.loc[tn.ram_bytes.idxmin()]
                js = []
                for _, j in q[q.method == JUH].sort_values("res").iterrows():
                    tag = {"bi_troi": f"trội bởi r{j.dominated_by_tristate_res}", "troi_trong_sai_so": f"trội ±{TOL:.0%} bởi r{j.dominated_by_tristate_res}",
                           "khong_bi_troi": "**không bị trội**"}[j.juhasz_status]
                    js.append(f"r{j.res}: {pct(j.err)} · {j[T]:.1f} · {mb(j.ram_bytes)} · {tag}")
                rows.append([poly, WL[wl], f"r{f.res} · {f[T]:.1f} · {mb(f.ram_bytes)}", f"r{s.res} · {mb(s.ram_bytes)} · {s[T]:.1f}", "<br>".join(js)])
        L += md_table(head, rows)
        L.append("")
        jj = p[p.method == JUH]
        L.append(f"Tổng: {int((jj.juhasz_status == 'bi_troi').sum())} cấu hình Juhász bị trội, {int((jj.juhasz_status == 'troi_trong_sai_so').sum())} "
                 f"trội trong sai số đo, {int((jj.juhasz_status == 'khong_bi_troi').sum())} không bị trội (trên {len(jj)}).")
        nd = jj[jj.juhasz_status == "khong_bi_troi"]
        if len(nd):
            L.append(f"Độ sai của các cấu hình Juhász không bị trội: {pct(nd.err.min())}–{pct(nd.err.max())}% điểm.")
        L.append("")
        # mục tiêu độ sai: res thô nhất (bộ nhớ nhỏ nhất) mà Juhász đạt được, so với Tri-State hiện tại nhanh nhất / nhỏ nhất
        targets = [0.01, 0.001]
        L += ["### Juhász cần res nào để đạt một mức độ sai", "",
              "Mỗi ô: res thô nhất mà Juhász đạt độ sai ≤ mục tiêu · thông lượng · bộ nhớ; «không đạt» = không res nào trong dải đo đạt "
              "(kèm độ sai nhỏ nhất đo được). Tri-State: sai 0 ở mọi res.", ""]
        head = ["đa giác", "khối lượng", "Tri-State nhanh nhất (sai 0)", "Tri-State nhỏ nhất (sai 0)"] + [f"Juhász sai ≤ {t:.1%}" for t in targets]
        rows = []
        for poly in vr.poly_order(p.polygon):
            for wl in ("uniform", "cluster", "boundary"):
                q = p[(p.polygon == poly) & (p.workload == wl)]
                if q.empty:
                    continue
                tn = q[q.method == NEW]
                f = tn.loc[tn[T].idxmax()]
                s = tn.loc[tn.ram_bytes.idxmin()]
                j = q[q.method == JUH].sort_values("res")
                cells = []
                for t in targets:
                    ok = j[j.err <= t]
                    if len(ok):
                        g = ok.iloc[0]
                        cells.append(f"r{g.res} · {g[T]:.1f} Mpts/s · {mb(g.ram_bytes)}")
                    else:
                        g = j.loc[j.err.idxmin()]
                        cells.append(f"không đạt (nhỏ nhất {pct(g.err)}% ở r{g.res})")
                rows.append([poly, WL[wl], f"r{f.res} · {f[T]:.1f} Mpts/s · {mb(f.ram_bytes)}", f"r{s.res} · {s[T]:.1f} Mpts/s · {mb(s.ram_bytes)}"]
                            + cells)
        L += md_table(head, rows)
        L.append("")
        # Tri-State trước/sau trên E4
        o = p[p.method == OLD].set_index(["polygon", "workload", "res"])
        n = p[p.method == NEW].set_index(["polygon", "workload", "res"])
        cols = [T, "ram_bytes", "canary_ghz", "note"]
        jn = n[cols].join(o[cols], rsuffix="_old", how="inner")
        if len(jn):
            jn["x"] = jn[T] / jn[T + "_old"]
            jn["mem"] = jn.ram_bytes / jn.ram_bytes_old
            jn["flag"] = (jn.note == CLOCK_NOTE_FLAG) | (jn.note_old == CLOCK_NOTE_FLAG) | ((jn.canary_ghz / jn.canary_ghz_old - 1).abs() > 0.05)
            ok = jn[~jn.flag]
            L.append("Trên E4, Tri-State hiện tại ÷ engine Pha 4–6: " + "; ".join(
                f"{WL[w]} ×{g.x.min():.2f}–{g.x.max():.2f} (trung vị ×{g.x.median():.2f})" for w, g in ok.groupby(level="workload")) +
                     (f" ({int(jn.flag.sum())} cặp `*` không tính: " + ", ".join(f"{a} {WL[b]} r{c} ×{v:.2f}" for (a, b, c), v in jn[jn.flag].x.items()) + ")"
                      if jn.flag.any() else "") + f"; bộ nhớ ×{jn.mem.min():.3f}–{jn.mem.max():.3f}.")
            L.append("")
    L += ["## Hình", "", "- `fig10_pareto_<khối lượng>.png`: Pareto theo res (E4).", "- `fig11_before_after.png`: trước/sau (E1/E3/E7).",
          "- `tables/*.csv`: số liệu của từng hình.", ""]
    out.mkdir(parents=True, exist_ok=True)
    (out / "summary_rerun.md").write_text("\n".join(L), encoding="utf-8", newline="\n")
    print("  ✓ summary_rerun.md")


# --------------------------------------------------------------------------------------------------------- main
def env_info(csv: Path) -> dict:
    info = {}
    env = csv.parent / "phase5_env.txt"
    if not env.exists():
        return info
    for line in env.read_text(encoding="utf-8").splitlines():
        if line.startswith("model name"):
            info["model"] = line.split(":", 1)[1].strip()
        elif line.startswith("machine (DMI)"):
            info["dmi"] = line.split(":", 1)[1].strip()
        elif line.startswith("TSC (đo)"):
            info["tsc"] = line.split(":", 1)[1].strip()
        elif line.startswith("avx2_supported"):
            info["avx512"] = "avx512_supported=1" in line
    return info


def main() -> None:
    global HW
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--theme", choices=["light", "dark", "both"], default="both")
    ap.add_argument("--dpi", type=int, default=150)
    ap.add_argument("--formats", default="png")
    a = ap.parse_args()
    df = load(a.csv)
    info = env_info(a.csv)
    model = info.get("model", "CPU không rõ").replace("(R)", "").replace("(TM)", "").replace(" CPU", "").replace(" with Radeon Graphics", "")
    isa = "AVX-512" if info.get("avx512") else "AVX2"
    dmi = info.get("dmi", "")
    if "Amazon" in dmi or "EC2" in dmi:
        where = f" (AWS {dmi.split()[-1]})"  # DMI trên EC2: «Amazon EC2 c6i.xlarge»
    else:
        where = ", WSL2" if "Ryzen" in model else ""
    HW = f"{model}{where}, {isa}, một luồng"
    g = df.canary_ghz.dropna()
    tsc = f"TSC {info['tsc']}; " if info.get("tsc") else ""
    vr.CLOCK_NOTE = (f"Xung nhịp lõi ước lượng (canary) {g.median():.2f} GHz, khoảng {g.min():.2f}–{g.max():.2f}; {tsc}{HW}" if len(g) else HW)
    p = pareto_points(df)
    ba = before_after_rows(df)
    themes = ["light", "dark"] if a.theme == "both" else [a.theme]
    for th in themes:
        st = RerunStyle(th, False, a.dpi, a.formats.split(","))
        for wl in ("uniform", "cluster", "boundary"):
            if len(p):
                fig_pareto(p, st, a.out, wl)
        fig_before_after(ba, st, a.out)
    summary(df, ba, p, a.out)


if __name__ == "__main__":
    main()
