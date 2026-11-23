"""Kiểu dáng và tiện ích chung cho report_benchmark.py và report_juhasz.py (Pandas + Matplotlib, không phụ thuộc công cụ BI nào).

Quy tắc trình bày (skill dataviz): màu gắn với THỰC THỂ (Tri-State luôn xanh dương, Juhász luôn cam, ... ở mọi hình), cột bắt đầu từ 0,
đầu cột bo 4px / chân vuông, khe 2px giữa các cột, lưới mảnh liền, chú giải luôn có khi >= 2 chuỗi, nhãn giá trị chọn lọc, chữ không mang
màu dữ liệu. Bảng màu: 8 màu danh định cố định thứ tự đã qua validate_palette.js (6 slot đầu: cả hai nền đều PASS).
"""
from __future__ import annotations

import math
import textwrap
from pathlib import Path

import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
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

# thực thể -> slot màu. Màu đi theo thực thể, không theo thứ hạng: lọc bớt chuỗi không đổi màu của chuỗi còn lại.
SLOT = {"tristate": 0, "juhasz": 1, "geos": 2, "juhasz_tuned": 3, "slab": 4, "s2_si1": 5, "tristate_flat": 6}

FOOT_IN = 0.62  # dải đáy (inch): nhãn trục x + dòng chú thích xung nhịp
CLOCK_NOTE = ""  # chú thích điều kiện đo ở chân mỗi hình; report_benchmark.main() đặt từ dữ liệu


class Style:
    def __init__(self, theme: str, dpi: int, formats: list[str]):
        self.name, self.t, self.dpi, self.formats = theme, THEMES[theme], dpi, formats
        plt.rcParams.update({
            "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": self.t["base"], "axes.labelcolor": self.t["ink2"],
            "xtick.color": self.t["muted"], "ytick.color": self.t["muted"], "text.color": self.t["ink"],
            "figure.facecolor": self.t["surface"], "axes.facecolor": self.t["surface"], "savefig.facecolor": self.t["surface"],
            "axes.grid": False, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
            "axes.spines.left": False, "axes.spines.bottom": True, "hatch.linewidth": 0.8,
        })

    def color(self, key: str) -> str:
        return self.t["series"][SLOT[key]]

    def label(self, key: str) -> str:
        return key


# ---------------------------------------------------------------------------------------------------- dữ liệu
def load(csv: Path) -> pd.DataFrame:
    df = pd.read_csv(csv)
    if list(df.columns[: len(REQUIRED_COLUMNS)]) != REQUIRED_COLUMNS:
        raise SystemExit(f"schema sai: {list(df.columns[:len(REQUIRED_COLUMNS)])} != {REQUIRED_COLUMNS}")
    for c in ("throughput_mpts", "cycles_per_point", "fpr", "fnr", "stage1_resolved_ratio", "fallback_ratio", "canary_ghz"):
        if c in df:
            df[c] = pd.to_numeric(df[c], errors="coerce")
    return df


def save(fig, style: Style, out: Path, name: str, table: pd.DataFrame | None) -> None:
    out.mkdir(parents=True, exist_ok=True)
    suffix = "" if style.name == "light" else "_dark"
    if CLOCK_NOTE:
        fig.text(0.985, 0.006, CLOCK_NOTE, ha="right", va="bottom", fontsize=6.8, color=style.t["muted"])
    for fmt in style.formats:
        fig.savefig(out / f"{name}{suffix}.{fmt}", dpi=style.dpi)
    if table is not None and style.name == "light":
        (out / "tables").mkdir(exist_ok=True)
        table.to_csv(out / "tables" / f"{name}.csv", index=False)
    plt.close(fig)
    print(f"  ✓ {name}{suffix}")


# ---------------------------------------------------------------------------------------------------- định dạng số
def fmt_num(v: float) -> str:
    if v >= 100:
        return f"{v:,.0f}"
    if v >= 10:
        return f"{v:.1f}"
    if v >= 1:
        return f"{v:.2f}"
    return f"{v:.3g}"


def mb(b: float) -> str:
    """Kích thước có đơn vị (KB dưới 1 MB) để chỉ mục vài KB của Juhász không hiện thành «0.00»."""
    if not (b == b):
        return "-"
    if b < 1e6:
        return f"{b / 1e3:.1f} KB" if b < 1e5 else f"{b / 1e3:.0f} KB"
    return f"{b / 1e6:.2f} MB" if b < 1e8 else f"{b / 1e6:.0f} MB"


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


# ---------------------------------------------------------------------------------------------------- bố cục
def wrap(lines: list[str], fig_w: float) -> list[str]:
    width = max(60, int(fig_w * 14.5))  # ~14.5 ký tự/inch ở cỡ chữ 8.6
    return [w for s in lines for w in textwrap.wrap(s, width)]


# Bố cục theo INCH tuyệt đối (không theo tỉ lệ khung hình): tiêu đề, n dòng phụ đề, chú giải (ncol mục/hàng) rồi mới tới tiêu đề ô. Hàm trả
# về chiều cao dải đầu để mỗi hình tự tính fig_h và subplots_adjust(top=...) — tránh chú giải đè phụ đề / tiêu đề ô ở hình cao hoặc nhiều mục.
def head_h(n_lines: int, n_keys: int, ncol: int) -> float:
    rows = 0 if n_keys < 2 else math.ceil(n_keys / ncol)
    return 0.80 + 0.19 * (n_lines - 1) + 0.27 * rows + 0.34


def header2(fig, st: Style, title: str, lines: list[str], ncol: int, handles=None, keys: list[str] | None = None) -> None:
    h = fig.get_figheight()
    fig.text(0.015, 1 - 0.10 / h, title, ha="left", va="top", fontsize=12.5, fontweight="bold", color=st.t["ink"])
    for i, s in enumerate(lines):
        fig.text(0.015, 1 - (0.43 + 0.19 * i) / h, s, ha="left", va="top", fontsize=8.6, color=st.t["ink2"])
    y = 1 - (0.76 + 0.19 * (len(lines) - 1)) / h
    if handles is None and keys:
        handles = [Patch(facecolor=st.color(k), edgecolor="none", label=st.label(k)) for k in keys]
    if handles:
        fig.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.015, y), ncol=ncol, fontsize=8.4, labelcolor=st.t["ink2"],
                   handlelength=2.4 if handles and isinstance(handles[0], Line2D) else 1.1, handleheight=1.1, columnspacing=1.8, borderaxespad=0)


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


# ---------------------------------------------------------------------------------------------------- cột
def _px(ax, axis: str) -> float:
    bb = ax.get_window_extent()
    return bb.width if axis == "x" else bb.height


def rbar(ax, x0: float, w: float, h: float, color: str, radius_px: float = 4.0) -> None:
    """Cột đứng từ y=0 đến h: đầu bo 4px, chân vuông (phần bo dưới bị cắt ở y=0 bởi biên trục)."""
    if not (h > 0):
        return
    xl, yl = ax.get_xlim(), ax.get_ylim()
    dx, dy = (xl[1] - xl[0]) / _px(ax, "x"), (yl[1] - yl[0]) / _px(ax, "y")
    r = max(0.5, min(radius_px, w / dx / 2.0, h / dy))
    rx, ry = r * dx, r * dy
    ax.add_patch(FancyBboxPatch((x0, -2 * ry), w, h + 2 * ry, boxstyle=f"round,pad=0,rounding_size={rx}", mutation_aspect=ry / rx,
                                facecolor=color, edgecolor="none", linewidth=0, zorder=3))


def grouped_bars(ax, style: Style, groups: list[str], series: dict[str, list[float]], keys: list[str], label_keys: set[str],
                 fmt=fmt_num, bar_in_max: float = 0.24) -> None:
    """Nhóm cột đứng. series[key] = giá trị theo từng nhóm (NaN = thiếu). Cột <= ~24px, khe 2px, đầu bo 4px."""
    ng, ns = len(groups), len(keys)
    ax.set_xlim(-0.5, ng - 0.5)
    slot_px = _px(ax, "x") / ng
    gap_px = 2.0
    bar_px = min(bar_in_max * ax.figure.dpi, (0.78 * slot_px - gap_px * (ns - 1)) / ns)
    dxp = 1.0 / slot_px  # đơn vị dữ liệu trên mỗi pixel
    total_px = ns * bar_px + (ns - 1) * gap_px
    for gi in range(ng):
        start = gi - total_px * dxp / 2.0
        for si, k in enumerate(keys):
            v = series[k][gi]
            if v is None or (isinstance(v, float) and math.isnan(v)):
                continue
            x0 = start + si * (bar_px + gap_px) * dxp
            rbar(ax, x0, bar_px * dxp, v, style.color(k))
            if k in label_keys:
                ax.text(x0 + bar_px * dxp / 2.0, v, fmt(v), ha="center", va="bottom", fontsize=7.6, color=style.t["ink"], zorder=5,
                        bbox=dict(boxstyle="square,pad=0.1", fc=style.t["surface"], ec="none", alpha=0.0))
    ax.set_xticks(range(ng))
    ax.set_xticklabels(groups, fontsize=8.6, color=style.t["ink2"])
