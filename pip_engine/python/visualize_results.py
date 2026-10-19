#!/usr/bin/env python3
"""Biểu đồ cho kết quả benchmark Pha 5 (results.csv) — Pandas + Matplotlib, không phụ thuộc công cụ BI nào.

    python python/visualize_results.py --csv docs/results/results.csv --out docs/results/figures
    python python/visualize_results.py --csv ... --out ... --theme both --texture     # thêm bản nền tối / bản có họa tiết (in đen trắng)
    python python/visualize_results.py --csv ... --check                              # chỉ kiểm tra schema và in tóm tắt

Hai biểu đồ BẮT BUỘC của kế hoạch (mục 5):
    fig1_throughput_vs_vertices   thông lượng (Mpts/s) Juhász vs Tri-State theo số đỉnh 1K/10K/100K
    fig2_accuracy_<đa giác>       FPR và FNR (nhóm cột) Juhász vs Tri-State (= 0) theo độ phân giải H3 7…12
Biểu đồ phụ: fig1b (thêm baseline), fig3 (theo res), fig4 (theo số điểm), fig5 (bộ nhớ, RQ3), fig6 (ablation, RQ4), fig7 (dữ liệu thật).
Mỗi hình có một bảng CSV đi kèm trong <out>/tables/ (tooltip/nhãn không bao giờ là cách duy nhất để đọc một giá trị).

Quy tắc trình bày (skill dataviz): màu gắn với THỰC THỂ (Tri-State luôn xanh dương, Juhász luôn cam, ... ở mọi hình), cột bắt đầu từ 0,
đầu cột bo 4px / chân vuông, khe 2px giữa các cột, lưới mảnh liền, chú giải luôn có khi >= 2 chuỗi, nhãn giá trị chọn lọc, chữ không mang
màu dữ liệu. Bảng màu: 8 màu danh định cố định thứ tự đã qua scripts/validate_palette.js (6 slot đầu: cả hai nền đều PASS).
"""
from __future__ import annotations

import argparse
import math
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import FancyBboxPatch, Patch  # noqa: E402

REQUIRED_COLUMNS = [
    "method", "encoder", "simd", "res", "n_vertices", "n_points", "throughput_mpts", "cycles_per_point", "fpr", "fnr",
    "ram_bytes", "stage1_resolved_ratio", "fallback_ratio", "ground_truth_mode",
]

# ---- giao diện (palette.md): slot danh định cố định thứ tự; nền sáng/tối chọn từng bước riêng, không lật tự động ----
THEMES = {
    "light": dict(surface="#fcfcfb", ink="#0b0b0b", ink2="#52514e", muted="#898781", grid="#e1e0d9", base="#c3c2b7",
                  series=["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#4a3aa7", "#e34948"]),
    "dark": dict(surface="#1a1a19", ink="#ffffff", ink2="#c3c2b7", muted="#898781", grid="#2c2c2a", base="#383835",
                 series=["#3987e5", "#d95926", "#199e70", "#c98500", "#d55181", "#008300", "#9085e9", "#e66767"]),
}

# thực thể -> (nhãn, slot). Màu đi theo thực thể, không theo thứ hạng: lọc bớt chuỗi không đổi màu của chuỗi còn lại.
ENTITIES = {
    "tristate": ("Tri-State (exact)", 0),
    "juhasz": ("Juhász (tâm ô + hash-join)", 1),
    "geos": ("GEOS (prepared)", 2),
    "rtree": ("R-tree cạnh + ray casting", 3),
    "slab": ("Slab theo x (≈ Simba, AVX2)", 4),
    "tristate_compact_succinct": ("Tri-State Compact (Rank/Select)", 5),
    "exact_scalar": ("Ground truth (x-bucket + orient2d)", 6),
    # §22 (benchmark chuẩn phiên bản 2): hai phép kiểm công bằng; không xuất hiện cùng hình với rtree / exact_scalar
    "juhasz_tuned": ("Juhász, bảng băm tối ưu (chỉ khóa + prefetch)", 3),
    "tristate_flat": ("Tri-State phẳng (tắt lưới thô)", 6),
}
WORKLOAD_LABEL = {"uniform": "điểm đều trong hộp bao", "cluster": "cụm Gaussian (vắt ngang biên)", "boundary": "điểm bám biên (1e-3…1e-9°)"}
ABLATION_LABEL = {
    "tristate": "Đầy đủ (bố cục mặc định, Stage 1 tự động, AVX2, encoder vector)",
    "tristate_s1_on": "Stage 1 luôn bật",
    "tristate_s1_off": "Tắt Stage 1",
    "tristate_simd_scalar": "Stage 2 vô hướng (không SIMD)",
    "tristate_scalar": "Toàn bộ vô hướng (encoder + Stage 2)",
    "tristate_enc_scalarfma": "Encoder vô hướng + FMA",
    "tristate_enc_libh3": "Encoder libh3 (không vector hóa)",
    "tristate_simple_batch": "Không pipeline nhiều tầng",
    "tristate_compact_succinct": "Kho Compact + Rank/Select",
    "tristate_compact_csr": "Kho Compact + CSR",
    "tristate_phase3_like": "Cấu hình Pha 3 (Compact, vô hướng, lô đơn giản)",
    "tristate_all_off": "Tắt hết (Pha 3 + encoder libh3)",
}


class Style:
    def __init__(self, theme: str, texture: bool, dpi: int, formats: list[str]):
        self.name, self.t, self.texture, self.dpi, self.formats = theme, THEMES[theme], texture, dpi, formats
        plt.rcParams.update({
            "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": self.t["base"], "axes.labelcolor": self.t["ink2"],
            "xtick.color": self.t["muted"], "ytick.color": self.t["muted"], "text.color": self.t["ink"],
            "figure.facecolor": self.t["surface"], "axes.facecolor": self.t["surface"], "savefig.facecolor": self.t["surface"],
            "axes.grid": False, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
            "axes.spines.left": False, "axes.spines.bottom": True, "hatch.linewidth": 0.8,
        })

    def color(self, key: str) -> str:
        return self.t["series"][ENTITIES[key][1]]

    def label(self, key: str) -> str:
        return ENTITIES[key][0]


# ---------------------------------------------------------------------------------------------------- tiện ích
def load(csv: Path) -> pd.DataFrame:
    df = pd.read_csv(csv)
    if list(df.columns[: len(REQUIRED_COLUMNS)]) != REQUIRED_COLUMNS:
        raise SystemExit(f"schema sai: {list(df.columns[:len(REQUIRED_COLUMNS)])} != {REQUIRED_COLUMNS}")
    for c in ("throughput_mpts", "cycles_per_point", "fpr", "fnr", "stage1_resolved_ratio", "fallback_ratio", "canary_ghz"):
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def clock_note(df: pd.DataFrame) -> str:
    """Một dòng mô tả xung nhịp lõi ước lượng (canary) cho chân mỗi hình: để mọi con số tuyệt đối đều đi kèm điều kiện đo."""
    if "canary_ghz" not in df or not df.canary_ghz.notna().any():
        return ""
    g = df.canary_ghz.dropna()
    return f"Xung nhịp lõi ước lượng (canary) {g.median():.1f} GHz, khoảng {g.min():.1f}–{g.max():.1f}; TSC 2.0 GHz; AMD Ryzen 5 PRO 7530U, WSL2, AVX2, một luồng"


CLOCK_NOTE = ""


def pick(df: pd.DataFrame, method: str, **kw) -> pd.DataFrame:
    d = df[df.method == method]
    for k, v in kw.items():
        d = d[d[k] == v]
    return d


def tri(df: pd.DataFrame, **kw) -> pd.DataFrame:
    return pick(df, "tristate", encoder="vec", **kw)


def jh(df: pd.DataFrame, **kw) -> pd.DataFrame:
    return pick(df, "juhasz", encoder="vec", **kw)


def slab(df: pd.DataFrame, **kw) -> pd.DataFrame:
    d = pick(df, "slab", simd="avx2", **kw)
    return d if len(d) else pick(df, "slab", **kw)


def poly_label(name: str) -> str:
    return name[1:] if name.startswith("F") and name[1:2].isdigit() else name


def poly_order(names) -> list[str]:
    def key(n):
        if n.startswith("F") and n[1:-1].isdigit():
            return (0, int(n[1:-1]))
        return (1, n)
    return sorted(set(names), key=key)


def save(fig, style: Style, out: Path, name: str, table: pd.DataFrame | None) -> None:
    out.mkdir(parents=True, exist_ok=True)
    suffix = "" if style.name == "light" else "_dark"
    if style.texture:
        suffix += "_texture"
    if CLOCK_NOTE:
        fig.text(0.985, 0.006, CLOCK_NOTE, ha="right", va="bottom", fontsize=6.8, color=style.t["muted"])
    for fmt in style.formats:
        fig.savefig(out / f"{name}{suffix}.{fmt}", dpi=style.dpi)
    if table is not None and style.name == "light" and not style.texture:
        (out / "tables").mkdir(exist_ok=True)
        table.to_csv(out / "tables" / f"{name}.csv", index=False)
    plt.close(fig)
    print(f"  ✓ {name}{suffix}")


# Bố cục theo INCH tuyệt đối (không theo tỉ lệ khung hình): tiêu đề, phụ đề, chú giải (3 mục/hàng) rồi mới tới tiêu đề ô. Hàm trả về chiều cao
# dải đầu để mỗi hình tự tính fig_h và subplots_adjust(top=...) — tránh lỗi chú giải đè phụ đề / tiêu đề ô ở hình cao hoặc nhiều mục.
def legend_nrows(n_keys: int) -> int:
    return 0 if n_keys < 2 else math.ceil(n_keys / 3)


def head_in(n_keys: int) -> float:
    return 0.80 + 0.27 * legend_nrows(n_keys) + 0.34


FOOT_IN = 0.62  # dải đáy: nhãn trục x + dòng chú thích xung nhịp


def header(fig, style: Style, title: str, subtitle: str, keys: list[str] | None = None, labels: dict[str, str] | None = None, left: float = 0.015) -> None:
    h = fig.get_figheight()
    fig.text(left, 1 - 0.10 / h, title, ha="left", va="top", fontsize=12.5, fontweight="bold", color=style.t["ink"])
    fig.text(left, 1 - 0.43 / h, subtitle, ha="left", va="top", fontsize=8.8, color=style.t["ink2"])
    if keys:
        legend_row(fig, style, keys, left, 1 - 0.76 / h, labels)


def legend_row(fig, style: Style, keys: list[str], left: float, y: float, labels: dict[str, str] | None = None) -> None:
    if len(keys) < 2:
        return  # một chuỗi: tiêu đề đã nói rõ
    handles = [Patch(facecolor=style.color(k), edgecolor="none", label=(labels or {}).get(k, style.label(k))) for k in keys]
    fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(left, y), ncol=min(len(keys), 3), fontsize=8.6, labelcolor=style.t["ink2"],
               handlelength=1.1, handleheight=1.1, columnspacing=1.6, borderaxespad=0)


def px(ax, axis: str) -> float:
    bb = ax.get_window_extent()
    return bb.width if axis == "x" else bb.height


def rbar(ax, style: Style, x0: float, w: float, h: float, color: str, hatch: str | None = None, radius_px: float = 4.0) -> None:
    """Cột đứng từ y=0 đến h: đầu bo 4px, chân vuông (phần bo dưới bị cắt ở y=0 bởi biên trục)."""
    if not (h > 0):
        return
    xl, yl = ax.get_xlim(), ax.get_ylim()
    dx, dy = (xl[1] - xl[0]) / px(ax, "x"), (yl[1] - yl[0]) / px(ax, "y")
    r = max(0.5, min(radius_px, w / dx / 2.0, h / dy))
    rx, ry = r * dx, r * dy
    p = FancyBboxPatch((x0, -2 * ry), w, h + 2 * ry, boxstyle=f"round,pad=0,rounding_size={rx}", mutation_aspect=ry / rx,
                       facecolor=color, edgecolor=_tone(color) if hatch else "none", linewidth=0, hatch=hatch, zorder=3)
    ax.add_patch(p)


def rbar_h(ax, style: Style, y0: float, hgt: float, w: float, color: str, radius_px: float = 4.0) -> None:
    """Cột ngang từ x=0 đến w: đầu phải bo 4px."""
    if not (w > 0):
        return
    xl, yl = ax.get_xlim(), ax.get_ylim()
    dx, dy = (xl[1] - xl[0]) / px(ax, "x"), (yl[1] - yl[0]) / px(ax, "y")
    r = max(0.5, min(radius_px, hgt / dy / 2.0, w / dx))
    rx, ry = r * dx, r * dy
    p = FancyBboxPatch((-2 * rx, y0), w + 2 * rx, hgt, boxstyle=f"round,pad=0,rounding_size={ry}", mutation_aspect=rx / ry,
                       facecolor=color, edgecolor="none", linewidth=0, zorder=3)
    ax.add_patch(p)


def _tone(hex_color: str, k: float = 0.55) -> str:
    c = np.array([int(hex_color[i:i + 2], 16) for i in (1, 3, 5)], dtype=float) * k
    return "#%02x%02x%02x" % tuple(int(v) for v in c)


def style_axes(ax, style: Style, ylabel: str | None = None, grid: bool = True) -> None:
    ax.tick_params(length=0)
    for s in ("left", "top", "right"):
        ax.spines[s].set_visible(False)
    ax.spines["bottom"].set_color(style.t["base"])
    ax.spines["bottom"].set_linewidth(1.0)
    if grid:
        ax.yaxis.grid(True, color=style.t["grid"], linewidth=0.8, linestyle="-", zorder=0)
    ax.set_axisbelow(True)
    if ylabel:
        ax.set_ylabel(ylabel, fontsize=8.8, color=style.t["ink2"])


def fmt_num(v: float) -> str:
    if v >= 100:
        return f"{v:,.0f}"
    if v >= 10:
        return f"{v:.1f}"
    if v >= 1:
        return f"{v:.2f}"
    return f"{v:.3g}"


def grouped_bars(ax, style: Style, groups: list[str], series: dict[str, list[float]], keys: list[str], label_keys: set[str],
                 fmt=fmt_num, zero_marker_keys: set[str] | None = None, bar_in_max: float = 0.24) -> None:
    """Nhóm cột đứng. series[key] = giá trị theo từng nhóm (NaN = thiếu). Cột <= ~24px, khe 2px, đầu bo 4px."""
    ng, ns = len(groups), len(keys)
    ax.set_xlim(-0.5, ng - 0.5)
    fig_w = px(ax, "x")
    dpi = ax.figure.dpi
    slot_px = fig_w / ng
    gap_px = 2.0
    bar_px = min(bar_in_max * dpi, (0.78 * slot_px - gap_px * (ns - 1)) / ns)
    dxp = 1.0 / slot_px  # đơn vị dữ liệu trên mỗi pixel
    total_px = ns * bar_px + (ns - 1) * gap_px
    for gi in range(ng):
        start = gi - total_px * dxp / 2.0
        for si, k in enumerate(keys):
            v = series[k][gi]
            x0 = start + si * (bar_px + gap_px) * dxp
            hatch = None
            if style.texture:
                hatch = "////" if si % 2 == 0 else "\\\\\\\\"
            if v is None or (isinstance(v, float) and math.isnan(v)):
                continue
            rbar(ax, style, x0, bar_px * dxp, v, style.color(k), hatch)
            cx = x0 + bar_px * dxp / 2.0
            if zero_marker_keys and k in zero_marker_keys and v == 0:
                ax.plot([x0, x0 + bar_px * dxp], [0, 0], color=style.color(k), lw=2.4, solid_capstyle="butt", zorder=4, clip_on=False)
            if k in label_keys:
                ax.text(cx, v, fmt(v), ha="center", va="bottom", fontsize=7.6, color=style.t["ink"], zorder=5,
                        bbox=dict(boxstyle="square,pad=0.1", fc=style.t["surface"], ec="none", alpha=0.0))
    ax.set_xticks(range(ng))
    ax.set_xticklabels(groups, fontsize=8.6, color=style.t["ink2"])


# ====================================================================================================== hình 1
def fig1(df: pd.DataFrame, st: Style, out: Path, with_baselines: bool = False) -> None:
    d1, d3 = df[df.experiment == "e1"], df[df.experiment == "e3"]
    d = pd.concat([d1, d3])
    if d.empty:
        print("  (bỏ qua fig1: chưa có E1/E3)")
        return
    ress = sorted(r for r in tri(d).res.unique() if r > 0)
    wls = [w for w in ("uniform", "cluster", "boundary") if w in set(d.workload)]
    if not with_baselines:
        wls = [w for w in wls if w in ("uniform", "boundary")]
    keys = ["tristate", "juhasz"] + (["geos", "rtree", "slab"] if with_baselines else [])
    polys = poly_order(d[d.polygon.str.startswith("F")].polygon)
    nr, nc = len(wls), len(ress)
    hd = head_in(len(keys))
    fig_h = 3.0 * nr + hd + FOOT_IN
    fig_w = 4.6 * nc + 1.0
    fig, axes = plt.subplots(nr, nc, figsize=(fig_w, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.075, right=0.985, top=1 - hd / fig_h, bottom=FOOT_IN / fig_h, wspace=0.12, hspace=0.42)
    rows_out, panels = [], {}
    for r, wl in enumerate(wls):  # lượt 1: gom số liệu của mọi ô để dùng chung trục y theo hàng (res 10 và res 12 so sánh được bằng mắt)
        for c, res in enumerate(ress):
            series = {k: [] for k in keys}
            for p in polys:
                for k in keys:
                    if k == "tristate":
                        s = tri(d, polygon=p, workload=wl, res=res)
                    elif k == "juhasz":
                        s = jh(d, polygon=p, workload=wl, res=res)
                    elif k == "slab":
                        s = slab(d, polygon=p, workload=wl)
                    else:
                        s = pick(d, k, polygon=p, workload=wl)
                    v = float(s.throughput_mpts.iloc[0]) if len(s) else float("nan")
                    series[k].append(v)
                    if len(s):
                        rows_out.append(dict(workload=wl, res=res, polygon=p, method=k, n_vertices=int(s.n_vertices.iloc[0]),
                                             n_points=int(s.n_points.iloc[0]), throughput_mpts=v, fpr=float(s.fpr.iloc[0]), fnr=float(s.fnr.iloc[0]),
                                             canary_ghz=float(s.canary_ghz.iloc[0]) if "canary_ghz" in s else float("nan")))
            panels[(r, c)] = series
    for r, wl in enumerate(wls):
        row_max = max([v for c in range(nc) for k in keys for v in panels[(r, c)][k] if not math.isnan(v)] + [0.0])
        for c, res in enumerate(ress):
            ax, series = axes[r][c], panels[(r, c)]
            if row_max <= 0:
                ax.axis("off")
                continue
            ax.set_ylim(0, row_max * 1.14)
            style_axes(ax, st, ylabel="Mpts/s (triệu điểm/giây)" if c == 0 else None)
            fig.canvas.draw()
            grouped_bars(ax, st, [poly_label(p) for p in polys], series, keys, label_keys=set(keys) if not with_baselines else {"tristate"})
            ax.set_title(f"res {res} · {WORKLOAD_LABEL[wl]}", loc="left", fontsize=9, color=st.t["ink2"], pad=6)
            if r == nr - 1:
                ax.set_xlabel("Số đỉnh vòng ngoài (đa giác fractal có 2 lỗ)", fontsize=8.6, color=st.t["ink2"])
    n_pts = int(d1.n_points.max()) if len(d1) else 0
    jb = jh(d, workload="boundary") if "boundary" in wls else d.iloc[0:0]
    jerr = f"; Juhász KHÔNG exact: sai tới {100 * max(float(jb.fpr.max()), float(jb.fnr.max())):.0f}% điểm bám biên (hình 2)" if len(jb) else "; Juhász không exact (hình 2)"
    title = ("Thông lượng theo số đỉnh: Tri-State vs Juhász" if not with_baselines else
             "Thông lượng theo số đỉnh: Tri-State vs Juhász, GEOS, R-tree, slab")
    sub = (f"Một luồng, AVX2, {n_pts/1e6:.0f}M điểm; Tri-State cho 0 điểm sai so với ground truth chính xác{jerr}"
           if not with_baselines else
           f"Một luồng, AVX2, {n_pts/1e6:.0f}M điểm; mọi phương pháp trừ Juhász đều exact (0 điểm sai){jerr}")
    header(fig, st, title, sub, keys)
    name = "fig1_throughput_vs_vertices" if not with_baselines else "fig1b_throughput_baselines"
    save(fig, st, out, name, pd.DataFrame(rows_out))


# ====================================================================================================== hình 2
def fig2(df: pd.DataFrame, st: Style, out: Path) -> None:
    d = df[df.experiment == "e4"]
    if d.empty:
        print("  (bỏ qua fig2: chưa có E4)")
        return
    for poly in poly_order(d.polygon):
        dp = d[d.polygon == poly]
        wls = [w for w in ("uniform", "cluster", "boundary") if w in set(dp.workload)]
        ress = sorted(r for r in dp.res.unique() if r > 0)
        if not wls or not ress:
            continue
        nr, nc = len(wls), 2
        hd = head_in(2)
        fig_w, fig_h = 9.4, 2.55 * nr + hd + FOOT_IN - 0.15
        fig, axes = plt.subplots(nr, nc, figsize=(fig_w, fig_h), squeeze=False)
        fig.subplots_adjust(left=0.085, right=0.985, top=1 - hd / fig_h, bottom=(FOOT_IN - 0.15) / fig_h, wspace=0.16, hspace=0.5)
        rows_out = []
        for r, wl in enumerate(wls):
            for c, (metric, mlabel) in enumerate((("fpr", "FPR (ngoài → báo trong)"), ("fnr", "FNR (trong → báo ngoài)"))):
                ax = axes[r][c]
                series = {"juhasz": [], "tristate": []}
                for res in ress:
                    for k, fn in (("juhasz", jh), ("tristate", tri)):
                        s = fn(dp, workload=wl, res=res)
                        v = float(s[metric].iloc[0]) * 100.0 if len(s) else float("nan")
                        series[k].append(v)
                        if len(s):
                            rows_out.append(dict(polygon=poly, workload=wl, res=res, method=k, metric=metric, percent=v,
                                                 fp=int(s.fp.iloc[0]) if "fp" in s else None, fn=int(s.fn.iloc[0]) if "fn" in s else None,
                                                 n_points=int(s.n_points.iloc[0])))
                top_v = max([v for v in series["juhasz"] if not math.isnan(v)] + [1e-9])
                ax.set_ylim(0, top_v * 1.18 if top_v > 1e-6 else 1.0)
                style_axes(ax, st, ylabel="%" if c == 0 else None)
                fig.canvas.draw()
                grouped_bars(ax, st, [f"res {x}" for x in ress], series, ["juhasz", "tristate"], label_keys={"juhasz"},
                             fmt=lambda v: f"{v:.2f}" if v < 10 else f"{v:.1f}", zero_marker_keys={"tristate"})
                # nhãn "0" cho Tri-State: chữ ở trên đường nền, không cần cột
                for gi in range(len(ress)):
                    if series["tristate"][gi] == 0:
                        ax.text(gi + 0.055, ax.get_ylim()[1] * 0.012, "0", ha="left", va="bottom", fontsize=7.4, color=st.t["ink2"], zorder=5)
                ax.set_title(f"{mlabel} · {WORKLOAD_LABEL[wl]}", loc="left", fontsize=8.8, color=st.t["ink2"], pad=6)
        n_pts = int(dp.n_points.max())
        tr = tri(dp)
        tri_err = int((tr.fp + tr.fn).sum()) if len(tr) else -1
        tri_geos = int(tr.vs_geos_mismatch.fillna(0).sum()) if len(tr) else 0
        claim = ("Tri-State = 0 điểm sai ở mọi res và trùng GEOS từng điểm" if tri_err == 0 and tri_geos == 0
                 else f"Tri-State: {tri_err} điểm sai, {tri_geos} điểm khác GEOS")
        header(fig, st, f"Độ chính xác theo độ phân giải H3 — đa giác {poly} ({int(dp.n_vertices.max()):,} đỉnh)",
               f"So với ground truth chính xác trên {n_pts:,} điểm mỗi khối lượng; {claim}", ["juhasz", "tristate"])
        save(fig, st, out, f"fig2_accuracy_{poly}", pd.DataFrame(rows_out))


# ====================================================================================================== đường
def line_panel(ax, st: Style, xs, series: dict[str, list[float]], keys: list[str], logx=False, logy=False, xticklabels=None,
               end_labels=True, ylabel=None) -> None:
    style_axes(ax, st, ylabel=ylabel)
    if logy:
        ax.set_yscale("log")
    if logx:
        ax.set_xscale("log")
    ends = []
    for k in keys:
        ys = np.array(series[k], dtype=float)
        ok = ~np.isnan(ys)
        if not ok.any():
            continue
        ax.plot(np.array(xs)[ok], ys[ok], color=st.color(k), lw=1.9, solid_capstyle="round", solid_joinstyle="round", marker="o", ms=6.2,
                mec=st.t["surface"], mew=1.6, zorder=3, linestyle="-" if not st.texture or keys.index(k) % 2 == 0 else (0, (4, 2)))
        ends.append((np.array(xs)[ok][-1], ys[ok][-1], k))
    if xticklabels is not None:
        ax.set_xticks(xs)
        ax.set_xticklabels(xticklabels, fontsize=8.6, color=st.t["ink2"])
        ax.minorticks_off()
    if end_labels and ends:  # chỉ gắn nhãn cuối đường khi các đầu mút cách nhau đủ xa (nếu không để chú giải gánh)
        key = (lambda t: math.log10(max(t[1], 1e-12))) if logy else (lambda t: t[1])
        vals = sorted(ends, key=key)
        span = (key(vals[-1]) - key(vals[0])) or 1.0
        ok = all((key(vals[i + 1]) - key(vals[i])) / span > 0.07 for i in range(len(vals) - 1))
        if ok:
            for x, y, k in ends:
                ax.annotate(st.label(k).split(" (")[0], (x, y), xytext=(7, 0), textcoords="offset points", va="center", fontsize=7.8, color=st.t["ink2"])


def fig3(df: pd.DataFrame, st: Style, out: Path) -> None:
    d = df[df.experiment == "e4"]
    if d.empty:
        return
    polys = [p for p in poly_order(d.polygon) if p in ("F10K", "VNM")] or poly_order(d.polygon)[:2]
    wls = [w for w in ("uniform", "boundary") if w in set(d.workload)]
    hd = head_in(2)
    fig_w, fig_h = 4.5 * len(polys) + 1.2, 2.9 * len(wls) + hd + FOOT_IN
    fig, axes = plt.subplots(len(wls), len(polys), figsize=(fig_w, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.085, right=0.93, top=1 - hd / fig_h, bottom=FOOT_IN / fig_h, wspace=0.28, hspace=0.45)
    rows_out = []
    for r, wl in enumerate(wls):
        for c, poly in enumerate(polys):
            ax = axes[r][c]
            dp = d[(d.polygon == poly) & (d.workload == wl)]
            ress = sorted(x for x in dp.res.unique() if x > 0)
            series = {"tristate": [], "juhasz": []}
            for res in ress:
                for k, fn in (("tristate", tri), ("juhasz", jh)):
                    s = fn(dp, res=res)
                    v = float(s.throughput_mpts.iloc[0]) if len(s) else float("nan")
                    series[k].append(v)
                    rows_out.append(dict(polygon=poly, workload=wl, res=res, method=k, throughput_mpts=v))
            line_panel(ax, st, ress, series, ["tristate", "juhasz"], xticklabels=[f"res {x}" for x in ress], end_labels=False,
                       ylabel="Mpts/s" if c == 0 else None)
            ax.set_ylim(0, ax.get_ylim()[1] * 1.05)  # KHÔNG gọi set_ylim trước khi vẽ: nó tắt tự co giãn nên đường nằm ngoài khung (lỗi hình trống)
            ax.set_title(f"{poly} · {WORKLOAD_LABEL[wl]}", loc="left", fontsize=8.8, color=st.t["ink2"], pad=6)
    n_pts = int(d.n_points.max()) if len(d) else 0
    header(fig, st, "Thông lượng theo độ phân giải H3", f"{n_pts/1e6:.0f}M điểm mỗi khối lượng; một luồng, AVX2; Tri-State exact, Juhász không exact", ["tristate", "juhasz"])
    save(fig, st, out, "fig3_throughput_vs_res", pd.DataFrame(rows_out))


def fig4(df: pd.DataFrame, st: Style, out: Path) -> None:
    d = df[df.experiment == "e2"]
    if d.empty:
        return
    keys = [k for k in ("tristate", "juhasz", "geos", "rtree", "slab") if len(d[d.method == k])]
    ns = sorted(d.n_points.unique())
    hd = head_in(len(keys))
    fig_h = 3.3 + hd + FOOT_IN
    fig, ax = plt.subplots(figsize=(7.0, fig_h))
    fig.subplots_adjust(left=0.10, right=0.97, top=1 - hd / fig_h, bottom=FOOT_IN / fig_h)
    series, rows_out = {k: [] for k in keys}, []
    for n in ns:
        for k in keys:
            s = slab(d, n_points=n) if k == "slab" else (tri(d, n_points=n) if k == "tristate" else (jh(d, n_points=n) if k == "juhasz" else pick(d, k, n_points=n)))
            v = float(s.throughput_mpts.iloc[0]) if len(s) else float("nan")
            series[k].append(v)
            rows_out.append(dict(method=k, n_points=int(n), throughput_mpts=v, ground_truth_mode=s.ground_truth_mode.iloc[0] if len(s) else ""))
    line_panel(ax, st, list(ns), series, keys, logx=True, xticklabels=[f"{int(n/1e6)}M" if n >= 1e6 else f"{int(n/1e3)}K" for n in ns], ylabel="Mpts/s")
    ax.set_ylim(0, None)
    spread = max([max(v) / min(v) - 1.0 for v in series.values() if v and all(not math.isnan(x) and x > 0 for x in v)] + [0.0])
    flat = (f"Thông lượng gần như phẳng khi số điểm tăng {ns[0]/1e6:.0f}M → {ns[-1]/1e6:.0f}M (chênh tối đa {100 * spread:.0f}% giữa các mức)"
            if spread < 0.15 else f"Thông lượng đổi theo số điểm (chênh tới {100 * spread:.0f}%)")
    ax.set_xlabel("Số điểm (ground truth: mọi điểm khi ≤ 10M; mẫu 1M điểm đầu ở 100M)", fontsize=8.6, color=st.t["ink2"])
    header(fig, st, "Thông lượng theo số điểm (đa giác 10K đỉnh, res 10)", flat, keys)
    save(fig, st, out, "fig4_throughput_vs_points", pd.DataFrame(rows_out))


# ====================================================================================================== RQ3
def fig5(df: pd.DataFrame, st: Style, out: Path) -> None:
    d = df[df.experiment == "e5"]
    if d.empty:
        return
    ress = sorted(r for r in tri(d).res.unique() if r > 0)
    keys = ["tristate", "tristate_compact_succinct", "juhasz", "geos", "rtree", "slab"]
    hd = head_in(len(keys))
    fig_h = 3.5 + hd + FOOT_IN
    fig, axes = plt.subplots(1, len(ress), figsize=(5.0 * len(ress) + 0.8, fig_h), squeeze=False, sharey=True)  # chung trục y: so res 10 với res 12 trực tiếp
    fig.subplots_adjust(left=0.085, right=0.965, top=1 - hd / fig_h, bottom=FOOT_IN / fig_h, wspace=0.08)
    rows_out = []
    for c, res in enumerate(ress):
        ax = axes[0][c]
        polys = poly_order(d[d.polygon.str.startswith("F")].polygon)
        xs, series = [], {k: [] for k in keys}
        for p in polys:
            dp = d[d.polygon == p]
            nv = int(dp.n_vertices.iloc[0])
            xs.append(nv)
            for k in keys:
                if k == "tristate":
                    s = tri(dp, res=res)
                elif k == "juhasz":
                    s = jh(dp, res=res)
                elif k == "slab":
                    s = slab(dp)
                elif k == "tristate_compact_succinct":
                    s = pick(dp, k, res=res)
                else:
                    s = pick(dp, k)
                v = float(s.ram_bytes.iloc[0]) / 1e6 if len(s) else float("nan")
                series[k].append(v)
                rows_out.append(dict(res=res, polygon=p, n_vertices=nv, method=k, ram_mb=v))
        line_panel(ax, st, xs, series, keys, logx=True, logy=True, end_labels=False, ylabel="Bộ nhớ chỉ mục (MB, thang log)" if c == 0 else None)
        ax.set_xticks(xs)
        ax.set_xticklabels([f"{x/1000:.0f}K" if x >= 1000 else str(x) for x in xs], fontsize=8.4, color=st.t["ink2"])
        ax.minorticks_off()
        ax.set_title(f"res {res}", loc="left", fontsize=9, color=st.t["ink2"], pad=6)
        ax.set_xlabel("Tổng số đỉnh (vòng ngoài + 2 lỗ)", fontsize=8.6, color=st.t["ink2"])
    header(fig, st, "Bộ nhớ theo số đỉnh (RQ3)", "Cấu trúc truy vấn của Tri-State vs R-tree, slab, GEOS (heap tăng thêm) và bảng băm ô DGGS của Juhász; đa giác fractal; thang log hai trục", keys)
    save(fig, st, out, "fig5_memory_vs_vertices", pd.DataFrame(rows_out))


# ====================================================================================================== RQ4
def fig6(df: pd.DataFrame, st: Style, out: Path) -> None:
    d = df[df.experiment == "e6"]
    if d.empty:
        return
    order = ["tristate_s1_on", "tristate_s1_off", "tristate_simd_scalar", "tristate_enc_scalarfma", "tristate_scalar", "tristate_enc_libh3",
             "tristate_simple_batch", "tristate_compact_succinct", "tristate_compact_csr", "tristate_phase3_like", "tristate_all_off"]
    for poly in poly_order(d.polygon):
        dp = d[d.polygon == poly]
        wls = [w for w in ("uniform", "boundary", "cluster") if w in set(dp.workload)]
        if not wls or not len(dp[dp.method == "tristate"]):
            continue
        res = int(dp.res.iloc[0])
        hd = head_in(0)
        fig_w, fig_h = 4.3 * len(wls) + 3.1, 0.34 * (len(order) + 1) + hd + FOOT_IN
        fig, axes = plt.subplots(1, len(wls), figsize=(fig_w, fig_h), squeeze=False)
        fig.subplots_adjust(left=0.30 if len(wls) > 1 else 0.36, right=0.985, top=1 - hd / fig_h, bottom=FOOT_IN / fig_h, wspace=0.07)
        rows_out = []
        for c, wl in enumerate(wls):
            ax = axes[0][c]
            full = dp[(dp.method == "tristate") & (dp.workload == wl)]
            base = float(full.throughput_mpts.iloc[0])
            vals = []
            for m in order:
                s = dp[(dp.method == m) & (dp.workload == wl)]
                v = float(s.throughput_mpts.iloc[0]) / base * 100.0 if len(s) else float("nan")
                vals.append(v)
                rows_out.append(dict(polygon=poly, res=res, workload=wl, variant=m, throughput_mpts=float(s.throughput_mpts.iloc[0]) if len(s) else None, percent_of_full=v, full_mpts=base))
            hi = max([v for v in vals if not math.isnan(v)] + [100.0])
            ax.set_xlim(0, max(112.0, hi * 1.16))
            ax.set_ylim(len(order) - 0.4, -0.6)
            style_axes(ax, st, grid=False)
            ax.xaxis.grid(True, color=st.t["grid"], linewidth=0.8, zorder=0)
            ax.spines["bottom"].set_visible(True)
            fig.canvas.draw()
            for i, v in enumerate(vals):
                if math.isnan(v):
                    continue
                rbar_h(ax, st, i - 0.30, 0.60, v, st.color("tristate"))
                ax.text(v + (ax.get_xlim()[1] * 0.012), i, f"{v:.0f}%" if v >= 10 else f"{v:.1f}%", va="center", ha="left", fontsize=7.8, color=st.t["ink"])
            ax.axvline(100, color=st.t["ink2"], lw=1.1, zorder=4)
            ax.set_yticks(range(len(order)))
            ax.set_yticklabels([ABLATION_LABEL[m] for m in order] if c == 0 else [], fontsize=8.3, color=st.t["ink2"])
            ax.set_title(f"{WORKLOAD_LABEL[wl]} · đầy đủ = {base:.2f} Mpts/s", loc="left", fontsize=8.6, color=st.t["ink2"], pad=6)
            ax.set_xlabel("% thông lượng so với hệ thống đầy đủ", fontsize=8.4, color=st.t["ink2"])
        bad = int(((dp.fp > 0) | (dp.fn > 0)).sum())
        verdict = "mọi biến thể cho kết quả giống hệt (0 điểm sai)" if bad == 0 else f"{bad} hàng có điểm sai (xem bảng)"
        header(fig, st, f"Ablation (RQ4) — {poly}, res {res}",
               f"Mỗi dòng tắt/đổi đúng MỘT thành phần của hệ thống đầy đủ (đường dọc = 100%); {verdict}")
        save(fig, st, out, f"fig6_ablation_{poly}", pd.DataFrame(rows_out))


# ====================================================================================================== dữ liệu thật
def fig7(df: pd.DataFrame, st: Style, out: Path) -> None:
    d = df[df.experiment == "e7"]
    if d.empty:
        return
    keys = ["tristate", "juhasz", "geos", "rtree", "slab"]
    polys = sorted(set(d.polygon), key=lambda p: int(d[d.polygon == p].n_vertices.iloc[0]))
    wls = [w for w in ("uniform", "boundary") if w in set(d.workload)]
    hd = head_in(len(keys))
    fig_h = 3.0 * len(wls) + hd + FOOT_IN + 0.3
    fig, axes = plt.subplots(len(wls), 1, figsize=(9.6, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.075, right=0.985, top=1 - hd / fig_h, bottom=(FOOT_IN + 0.3) / fig_h, hspace=0.5)
    rows_out = []
    for r, wl in enumerate(wls):
        ax = axes[r][0]
        series = {k: [] for k in keys}
        for p in polys:
            dp = d[(d.polygon == p) & (d.workload == wl)]
            for k in keys:
                s = tri(dp) if k == "tristate" else (jh(dp) if k == "juhasz" else (slab(dp) if k == "slab" else pick(dp, k)))
                v = float(s.throughput_mpts.iloc[0]) if len(s) else float("nan")
                series[k].append(v)
                rows_out.append(dict(polygon=p, workload=wl, method=k, throughput_mpts=v, res=int(s.res.iloc[0]) if len(s) else None))
        finite = [v for k in keys for v in series[k] if not math.isnan(v)]
        ax.set_ylim(0, max(finite) * 1.14)
        style_axes(ax, st, ylabel="Mpts/s")
        fig.canvas.draw()
        labels = [f"{p}\n{int(d[d.polygon == p].n_vertices.iloc[0]/1000)}K đỉnh" for p in polys]
        grouped_bars(ax, st, labels, series, keys, label_keys={"tristate"})
        ax.set_title(WORKLOAD_LABEL[wl], loc="left", fontsize=9, color=st.t["ink2"], pad=6)
    res_list = "/".join(str(int(tri(d[d.polygon == p]).res.iloc[0])) for p in polys if len(tri(d[d.polygon == p])))
    jb = jh(d, workload="boundary")
    jerr = (f"; Juhász sai {100 * min(float(jb.fpr.min()), float(jb.fnr.min())):.0f}–{100 * max(float(jb.fpr.max()), float(jb.fnr.max())):.0f}% điểm bám biên"
            if len(jb) else "")
    header(fig, st, f"Dữ liệu thật (Natural Earth, {len(polys)} quốc gia)",
           f"Tri-State ở res {res_list} (theo thứ tự trục x); một luồng, AVX2; các phương pháp khác Juhász đều exact{jerr}", keys)
    save(fig, st, out, "fig7_real_data", pd.DataFrame(rows_out))


# ====================================================================================================== tóm tắt
def md_table(head: list[str], rows: list[list]) -> list[str]:
    out = ["| " + " | ".join(head) + " |", "|" + "|".join("---" for _ in head) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return out + [""]


def thr(s: pd.DataFrame) -> float:
    return float(s.throughput_mpts.iloc[0]) if len(s) else float("nan")


def num(v: float, spec: str = ".2f", dash: str = "-") -> str:
    return dash if v is None or (isinstance(v, float) and math.isnan(v)) else format(v, spec)


def ratio(a: float, b: float) -> str:
    return "-" if math.isnan(a) or math.isnan(b) or b == 0 else f"{a / b:.1f}×"


def gt_mode(s: pd.DataFrame) -> str:
    return str(s.ground_truth_mode.iloc[0]) if len(s) else "-"


def rq1_tables(df: pd.DataFrame) -> list[str]:
    """RQ1: thông lượng Tri-State và hệ số tăng tốc so với từng baseline (E1 điểm đều, E3 cụm/bám biên)."""
    lines: list[str] = []
    for exp, title in (("e1", "E1 — điểm đều trong hộp bao"), ("e3", "E3 — cụm Gaussian và điểm bám biên")):
        d = df[df.experiment == exp]
        if d.empty:
            continue
        rows, rows_sc = [], []
        for wl in [w for w in ("uniform", "cluster", "boundary") if w in set(d.workload)]:
            for p in poly_order(d[d.polygon.str.startswith("F")].polygon):
                for res in sorted(r for r in tri(d).res.unique() if r > 0):
                    t = tri(d, polygon=p, workload=wl, res=res)
                    if not len(t):
                        continue
                    tv = thr(t)
                    jv, gv, rv = thr(jh(d, polygon=p, workload=wl, res=res)), thr(pick(d, "geos", polygon=p, workload=wl)), thr(pick(d, "rtree", polygon=p, workload=wl))
                    sv = thr(slab(d, polygon=p, workload=wl))
                    best = max([v for v in (gv, rv, sv) if not math.isnan(v)], default=float("nan"))
                    rows.append([wl, p, f"{int(t.n_vertices.iloc[0]):,}", res, f"{int(t.n_points.iloc[0]):,}", gt_mode(t), num(tv), num(jv), num(gv), num(rv), num(sv),
                                 ratio(tv, jv), ratio(tv, gv), ratio(tv, rv), ratio(tv, sv), ratio(tv, best)])
                    tsv, ssv = thr(pick(d, "tristate_scalar", polygon=p, workload=wl, res=res)), thr(pick(d, "slab", simd="scalar", polygon=p, workload=wl))
                    rows_sc.append([wl, p, res, num(tv), num(tsv), ratio(tv, tsv), num(sv), num(ssv), ratio(sv, ssv), ratio(tsv, ssv)])
        lines += [f"## RQ1 — {title}", "",
                  "Thông lượng một luồng (Mpts/s) và hệ số Tri-State / baseline. «best exact» = baseline exact nhanh nhất trong GEOS, R-tree, slab AVX2.", ""]
        lines += md_table(["khối lượng", "đa giác", "đỉnh", "res", "điểm", "ground truth", "Tri-State", "Juhász", "GEOS", "R-tree", "slab AVX2",
                           "÷ Juhász", "÷ GEOS", "÷ R-tree", "÷ slab", "÷ best exact"], rows)
        if any(r[4] != "-" for r in rows_sc):
            lines += [f"Vô hướng so với vô hướng ({title.split(' — ')[0]}): «Tri-State scalar» = encoder scalar+FMA và Stage 2 vô hướng, cùng bố cục / pipeline.", ""]
            lines += md_table(["khối lượng", "đa giác", "res", "Tri-State AVX2", "Tri-State scalar", "SIMD ×", "slab AVX2", "slab scalar", "SIMD ×",
                               "Tri-State scalar ÷ slab scalar"], rows_sc)
    d2 = df[df.experiment == "e2"]
    if len(d2):
        rows = []
        for n in sorted(d2.n_points.unique()):
            t = tri(d2, n_points=n)
            rows.append([f"{int(n):,}", gt_mode(t), num(thr(t)), num(thr(jh(d2, n_points=n))), num(thr(pick(d2, "geos", n_points=n))),
                         num(thr(pick(d2, "rtree", n_points=n))), num(thr(slab(d2, n_points=n)))])
        lines += ["## RQ1 — E2: thông lượng theo số điểm (đa giác 10K đỉnh, res 10)", ""]
        lines += md_table(["điểm", "ground truth", "Tri-State", "Juhász", "GEOS", "R-tree", "slab AVX2"], rows)
    return lines


def rq2_tables(df: pd.DataFrame) -> list[str]:
    """RQ2: FPR/FNR của Juhász và số điểm sai của Tri-State theo res (GEOS làm oracle độc lập)."""
    d = df[df.experiment == "e4"]
    if d.empty:
        return []
    rows = []
    for p in poly_order(d.polygon):
        for wl in [w for w in ("uniform", "cluster", "boundary") if w in set(d.workload)]:
            for res in sorted(r for r in d[d.polygon == p].res.unique() if r > 0):
                t, j = tri(d, polygon=p, workload=wl, res=res), jh(d, polygon=p, workload=wl, res=res)
                if not len(t) or not len(j):
                    continue
                g = pick(d, "geos", polygon=p, workload=wl)
                rows.append([p, wl, res, f"{int(t.n_points.iloc[0]):,}", gt_mode(t), f"{100 * float(j.fpr.iloc[0]):.3f}%", f"{100 * float(j.fnr.iloc[0]):.3f}%",
                             int(t.fp.iloc[0]) + int(t.fn.iloc[0]), "-" if math.isnan(float(t.vs_geos_mismatch.iloc[0])) else int(t.vs_geos_mismatch.iloc[0]),
                             int(g.fp.iloc[0]) + int(g.fn.iloc[0]) if len(g) else "-"])
    return ["## RQ2 — E4: độ chính xác theo độ phân giải H3", "",
            "FPR = FP/(TN+FP), FNR = FN/(TP+FN) so với ground truth chính xác (`orient2d`). «Tri-State sai» = FP+FN; «≠ GEOS» = số điểm Tri-State khác GEOS.", ""] + \
        md_table(["đa giác", "khối lượng", "res", "điểm", "ground truth", "Juhász FPR", "Juhász FNR", "Tri-State sai", "Tri-State ≠ GEOS", "GEOS sai"], rows)


def rq3_tables(df: pd.DataFrame) -> list[str]:
    """RQ3: bộ nhớ cấu trúc chỉ mục (MB) theo số đỉnh."""
    d = df[df.experiment == "e5"]
    if d.empty:
        return []
    rows = []
    for res in sorted(r for r in tri(d).res.unique() if r > 0):
        for p in poly_order(d[d.polygon.str.startswith("F")].polygon):
            dp = d[d.polygon == p]
            mb = lambda s: float(s.ram_bytes.iloc[0]) / 1e6 if len(s) else float("nan")
            t, c, cs = mb(tri(dp, res=res)), mb(pick(dp, "tristate_compact_succinct", res=res)), mb(pick(dp, "tristate_compact_csr", res=res))
            j, rt, sl, ge = mb(jh(dp, res=res)), mb(pick(dp, "rtree")), mb(slab(dp)), mb(pick(dp, "geos"))
            rows.append([res, p, f"{int(dp.n_vertices.iloc[0]):,}", num(t, ".3f"), num(c, ".3f"), num(cs, ".3f"), num(j, ".3f"), num(rt, ".3f"), num(sl, ".3f"), num(ge, ".3f"),
                         ratio(j, t), ratio(rt, t)])
    return ["## RQ3 — E5: bộ nhớ chỉ mục (MB)", "",
            "Fast = bố cục tốc độ; Compact = bố cục tinh gọn (Rank/Select hoặc CSR). GEOS = heap tăng thêm (mallinfo2). «÷» = bộ nhớ baseline / bộ nhớ Tri-State Fast.", ""] + \
        md_table(["res", "đa giác", "đỉnh", "Tri-State Fast", "Compact Rank/Select", "Compact CSR", "Juhász (hash)", "R-tree", "slab", "GEOS", "Juhász ÷ Fast", "R-tree ÷ Fast"], rows)


def rq4_tables(df: pd.DataFrame) -> list[str]:
    """RQ4: ablation — mỗi biến thể tắt/đổi đúng một thành phần."""
    d = df[df.experiment == "e6"]
    if d.empty:
        return []
    order = ["tristate"] + [m for m in ABLATION_LABEL if m != "tristate"]
    lines = ["## RQ4 — E6: ablation", "", "Thông lượng (Mpts/s) và % so với hệ thống đầy đủ ở cùng khối lượng. Mọi biến thể cho 0 điểm sai.", ""]
    for p in poly_order(d.polygon):
        dp = d[d.polygon == p]
        wls = [w for w in ("uniform", "boundary", "cluster") if w in set(dp.workload)]
        rows = []
        for m in order:
            row = [ABLATION_LABEL[m]]
            for wl in wls:
                s = dp[(dp.method == m) & (dp.workload == wl)]
                full = thr(dp[(dp.method == "tristate") & (dp.workload == wl)])
                row.append(f"{num(thr(s))} ({num(100 * thr(s) / full, '.0f')}%)" if len(s) else "-")
            rows.append(row)
        bad = int(((dp.fp > 0) | (dp.fn > 0)).sum())
        gt = ", ".join(sorted(set(dp.ground_truth_mode)))
        lines += [f"**{p}** ({int(dp.n_vertices.iloc[0]):,} đỉnh, res {int(dp.res.iloc[0])}; ground truth: {gt}; biến thể có FP/FN: {bad})", ""]
        lines += md_table(["biến thể"] + [WORKLOAD_LABEL[w] for w in wls], rows)
    return lines


def real_tables(df: pd.DataFrame) -> list[str]:
    d = df[df.experiment == "e7"]
    if d.empty:
        return []
    rows = []
    for p in sorted(set(d.polygon), key=lambda q: int(d[d.polygon == q].n_vertices.iloc[0])):
        for wl in [w for w in ("uniform", "boundary") if w in set(d[d.polygon == p].workload)]:
            dp = d[(d.polygon == p) & (d.workload == wl)]
            t = tri(dp)
            if not len(t):
                continue
            tv = thr(t)
            gv, rv, sv, jv = thr(pick(dp, "geos")), thr(pick(dp, "rtree")), thr(slab(dp)), thr(jh(dp))
            best = max([v for v in (gv, rv, sv) if not math.isnan(v)], default=float("nan"))
            rows.append([p, f"{int(t.n_vertices.iloc[0]):,}", int(t.res.iloc[0]), wl, f"{int(t.n_points.iloc[0]):,}", gt_mode(t), num(tv), num(jv), num(gv), num(rv), num(sv),
                         ratio(tv, best), f"{100 * float(jh(dp).fpr.iloc[0]):.2f}%" if len(jh(dp)) else "-", f"{100 * float(jh(dp).fnr.iloc[0]):.2f}%" if len(jh(dp)) else "-"])
    return ["## E7 — dữ liệu thật (Natural Earth)", ""] + md_table(
        ["quốc gia", "đỉnh", "res", "khối lượng", "điểm", "ground truth", "Tri-State", "Juhász", "GEOS", "R-tree", "slab", "÷ best exact", "Juhász FPR", "Juhász FNR"], rows)


def build_tables(build_csv: Path | None) -> list[str]:
    if build_csv is None or not build_csv.exists():
        return []
    b = pd.read_csv(build_csv)
    rows = [[r.polygon, f"{int(r.n_vertices):,}", int(r.res), f"{r.build_seconds:.2f}", f"{int(r.n_interior_cells):,}", f"{int(r.n_boundary_cells):,}",
             f"{r.mean_edges_per_boundary_cell:.1f}", f"{r.index_bytes / 1e6:.2f}"] for r in b.itertuples()]
    return ["## E8 — hiệu năng bộ dựng chỉ mục (một luồng)", ""] + md_table(
        ["đa giác", "đỉnh", "res", "thời gian dựng (s)", "ô Cin", "ô biên", "cạnh/ô biên", "chỉ mục (MB)"], rows)


def summary(df: pd.DataFrame, out: Path, build_csv: Path | None = None) -> None:
    lines = ["# Tóm tắt số liệu Pha 5 (sinh tự động từ results.csv)", ""]
    exps = ", ".join(sorted(set(df.experiment.dropna())))
    lines.append(f"- {len(df)} dòng; thí nghiệm: {exps}")
    lines.append(f"- chế độ ground truth: {', '.join(sorted(set(df.ground_truth_mode.dropna())))}")
    if "canary_ghz" in df and df.canary_ghz.notna().any():
        g = df.canary_ghz.dropna()
        off = int((abs(g - g.median()) > 0.10 * g.median()).sum())
        lines.append(f"- xung nhịp lõi ước lượng (canary): trung vị {g.median():.2f} GHz, khoảng {g.min():.2f}–{g.max():.2f}; "
                     f"{off}/{len(g)} hàng lệch > 10% so với trung vị (mong đợi ≈ 0; nếu nhiều, so sánh tuyệt đối giữa các thí nghiệm không còn đáng tin)")
    exact_methods = ["tristate", "tristate_compact_succinct", "tristate_compact_csr", "rtree", "slab", "geos", "exact_scalar"]
    bad = df[df.method.isin(exact_methods) & ((df.fp > 0) | (df.fn > 0))] if "fp" in df else df.iloc[0:0]
    lines.append(f"- dòng của phương pháp exact có FP/FN > 0: {len(bad)}  (mong đợi 0)")
    if "vs_geos_mismatch" in df:
        ex = df[df.method.isin(exact_methods) & (df.vs_geos_mismatch > 0)]
        lines.append(f"- dòng của phương pháp exact khác GEOS ở ít nhất một điểm: {len(ex)}  (mong đợi 0)")
    lines.append("")
    for part in (rq1_tables, rq2_tables, rq3_tables, rq4_tables, real_tables):
        lines += part(df)
    lines += build_tables(build_csv)
    (out).mkdir(parents=True, exist_ok=True)
    (out / "summary.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("  ✓ summary.md")


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--theme", choices=["light", "dark", "both"], default="light")
    ap.add_argument("--texture", action="store_true", help="thêm bản có họa tiết 45°/135° (in đen trắng, người mù màu)")
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--formats", default="png", help="vd: png,svg")
    ap.add_argument("--check", action="store_true", help="chỉ kiểm tra schema và in tóm tắt")
    args = ap.parse_args()

    df = load(args.csv)
    global CLOCK_NOTE
    CLOCK_NOTE = clock_note(df)
    build_csv = args.csv.with_name(args.csv.stem + "_build.csv")  # E8 ghi cạnh results.csv
    print(f"{args.csv}: {len(df)} dòng, thí nghiệm = {sorted(set(df.experiment.dropna()))}, cột bắt buộc: OK")
    if args.check:
        summary(df, args.out, build_csv)
        return
    variants = []
    for th in (["light", "dark"] if args.theme == "both" else [args.theme]):
        variants.append((th, False))
    if args.texture:
        variants.append(("light", True))
    for th, tex in variants:
        print(f"[{th}{', họa tiết' if tex else ''}]")
        st = Style(th, tex, args.dpi, args.formats.split(","))
        fig1(df, st, args.out)
        fig1(df, st, args.out, with_baselines=True)
        fig2(df, st, args.out)
        fig3(df, st, args.out)
        fig4(df, st, args.out)
        fig5(df, st, args.out)
        fig6(df, st, args.out)
        fig7(df, st, args.out)
    summary(df, args.out, build_csv)


if __name__ == "__main__":
    main()
