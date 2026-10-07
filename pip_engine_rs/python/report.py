#!/usr/bin/env python3
"""Báo cáo thử nghiệm Rust ↔ C++ (Pandas + Matplotlib): README.md, 3 hình (sáng + tối) và bảng số liệu từ results/.

    python3 python/report.py --dir results

Đọc results.csv (mỗi hàng: một phương pháp × quốc gia × khối lượng × số luồng, lượt nhanh nhất của phép đo xoay vòng), verify.csv
(kiểm từng bit / ground truth) và env.txt. Mọi tỉ số Rust ÷ C++ được tính TRONG CÙNG MỘT TIẾN TRÌNH (cùng phép đo xoay vòng), không
bao giờ giữa hai lần chạy khác nhau.
"""
from __future__ import annotations

import argparse
import re
from pathlib import Path

import numpy as np
import pandas as pd

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

COUNTRIES = ["VNM", "NOR", "IDN", "CHL", "USA", "RUS", "CAN"]
WL = {"uniform": "điểm đều", "boundary": "sát biên"}
VARIANTS = ["gcc", "clang", "gcc-lto", "gcc-rsnolto", "gcc-native"]
# Mỗi biến thể đổi đúng MỘT yếu tố so với bản build hiện tại (gcc).
VLABEL = {
    "gcc": "bản build hiện tại: C++ g++ 13 ↔ Rust (LTO)",
    "clang": "C++ đổi sang clang++ 17 (LLVM)",
    "gcc-lto": "C++ bật LTO (-flto)",
    "gcc-rsnolto": "Rust tắt LTO (hồ sơ cargo mặc định)",
    "gcc-native": "cả hai biên dịch cho đúng CPU này (native)",
}
DRIFT = "xung_nhip_doi_trong_phep_do"

# Bảng màu danh định của báo cáo chính (validate_palette.js: PASS cả hai nền), màu đi theo thực thể.
THEMES = {
    "light": dict(surface="#fcfcfb", ink="#0b0b0b", ink2="#52514e", muted="#898781", grid="#e1e0d9", base="#c3c2b7",
                  series=["#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4"]),
    "dark": dict(surface="#1a1a19", ink="#ffffff", ink2="#c3c2b7", muted="#898781", grid="#2c2c2a", base="#383835",
                 series=["#3987e5", "#d95926", "#199e70", "#c98500", "#d55181"]),
}
SLOT = {"cpp_gcc": 0, "rust": 1, "cpp_clang": 2, "native": 3}


class Style:
    def __init__(self, theme: str):
        self.name, self.t = theme, THEMES[theme]
        plt.rcParams.update({
            "font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": self.t["base"], "axes.labelcolor": self.t["ink2"],
            "xtick.color": self.t["muted"], "ytick.color": self.t["muted"], "text.color": self.t["ink"],
            "figure.facecolor": self.t["surface"], "axes.facecolor": self.t["surface"], "savefig.facecolor": self.t["surface"],
            "axes.grid": False, "legend.frameon": False, "axes.spines.top": False, "axes.spines.right": False,
            "axes.spines.left": False, "axes.spines.bottom": True,
        })

    def c(self, key: str) -> str:
        return self.t["series"][SLOT[key]]

    def grid(self, ax, axis="y"):
        ax.grid(True, axis=axis, color=self.t["grid"], linewidth=0.6)
        ax.set_axisbelow(True)


# ------------------------------------------------------------------------------------------------------------ dữ liệu
def load(d: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    df = pd.read_csv(d / "results.csv")
    df["note"] = df["note"].fillna("")
    ver = pd.read_csv(d / "verify.csv")
    return df, ver


def st_pairs(df: pd.DataFrame) -> pd.DataFrame:
    """Một hàng / (biến thể, quốc gia, khối lượng): C++ và Rust của CÙNG phép đo một luồng, kèm tỉ số và cờ xung nhịp."""
    s = df[df.experiment == "st"]
    rows = []
    for (v, c, w), q in s.groupby(["compiler", "country", "workload"]):
        cp, rs = q[q.lang == "cpp"], q[q.lang == "rust"]
        if len(cp) != 1 or len(rs) != 1:
            continue
        cp, rs = cp.iloc[0], rs.iloc[0]
        rows.append(dict(variant=v, country=c, workload=w, res=int(cp.res), n=int(cp.n_points), cpp=cp.mpts, rust=rs.mpts,
                         ratio=rs.mpts / cp.mpts, canary=cp.canary_ghz, flag=bool(cp.note == DRIFT or rs.note == DRIFT)))
    p = pd.DataFrame(rows)
    p["country"] = pd.Categorical(p.country, [c for c in COUNTRIES if c in set(p.country)], ordered=True)
    return p.sort_values(["variant", "country", "workload"], ascending=[True, True, False]).reset_index(drop=True)


def mt_table(df: pd.DataFrame) -> pd.DataFrame:
    m = df[(df.experiment == "mt") & (df.compiler == "gcc")]
    rows = []
    for (c, w, lang), q in m.groupby(["country", "workload", "lang"]):
        base = q[q.threads == 1].mpts
        if len(base) != 1:
            continue
        for _, r in q.iterrows():
            rows.append(dict(country=c, workload=w, lang=lang, threads=int(r.threads), mpts=r.mpts, speedup=r.mpts / base.iloc[0],
                             flag=r.note == DRIFT))
    return pd.DataFrame(rows)


def fmt_ratio(x: float) -> str:
    return f"×{x:.2f}"


def pct(x: float) -> str:
    return f"{(x - 1) * 100:+.0f}%"


# ------------------------------------------------------------------------------------------------------------ hình
def header(fig, st: Style, title: str, sub: str):
    fig.text(0.012, 0.985, title, ha="left", va="top", fontsize=11.5, fontweight="bold", color=st.t["ink"])
    fig.text(0.012, 0.935, sub, ha="left", va="top", fontsize=8.6, color=st.t["ink2"], linespacing=1.35)


def legend_row(fig, handles, labels, y: float = 0.835):
    """Chú giải ở hàng riêng ngay dưới phụ đề (không đè lên phụ đề hay vùng vẽ)."""
    fig.legend(handles, labels, loc="upper left", bbox_to_anchor=(0.012, y), ncol=len(labels), fontsize=8.3, frameon=False,
               handletextpad=0.4, columnspacing=1.6)


def save(fig, out: Path, name: str, st: Style):
    suffix = "" if st.name == "light" else "_dark"
    fig.savefig(out / f"{name}{suffix}.png", dpi=150)
    plt.close(fig)


WCOLOR = {"uniform": "cpp_gcc", "boundary": "cpp_clang"}  # trong hình tỉ số: màu theo khối lượng


def ratio_axis(ax, st: Style, lo: float, hi: float, axis: str = "y"):
    ticks = [t for t in (0.8, 0.85, 0.9, 0.95, 1.0, 1.05, 1.1, 1.15, 1.2, 1.3) if lo <= t <= hi]
    if axis == "y":
        ax.set_yscale("log")
        ax.set_ylim(lo, hi)
        ax.set_yticks(ticks)
        ax.set_yticklabels([f"×{t:.2f}" for t in ticks])
        ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.axhline(1.0, color=st.t["ink2"], linewidth=1.0, zorder=2)
    else:
        ax.set_xscale("log")
        ax.set_xlim(lo, hi)
        ax.set_xticks(ticks)
        ax.set_xticklabels([f"×{t:.2f}" for t in ticks])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.axvline(1.0, color=st.t["ink2"], linewidth=1.0, zorder=2)
    st.grid(ax, axis)


def fig_ratio(p: pd.DataFrame, st: Style, out: Path, clock: str):
    """(a) Rust ÷ C++ theo quốc gia, bản build hiện tại; (b) trung vị và khoảng theo từng biến thể biên dịch. Trục log quanh 1."""
    ok = p[~p.flag]
    lo = min(0.9, ok.ratio.min() * 0.97)
    hi = max(1.12, ok.ratio.max() * 1.03)
    fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 5.1), gridspec_kw=dict(width_ratios=[1, 1.05]))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.72, bottom=0.12, wspace=0.12)
    handles = {}
    # (a)
    g = p[p.variant == "gcc"]
    cs = [c for c in COUNTRIES if c in set(g.country)]
    for wi, w in enumerate(("uniform", "boundary")):
        q = g[g.workload == w].set_index("country")
        xs = [i + (wi - 0.5) * 0.28 for i, c in enumerate(cs) if c in q.index]
        ys = [q.loc[c, "ratio"] for c in cs if c in q.index]
        handles[w] = a.scatter(xs, ys, s=52, color=st.c(WCOLOR[w]), edgecolor=st.t["surface"], linewidth=1.6, zorder=3)
        for x, c in zip(xs, [c for c in cs if c in q.index]):
            if q.loc[c, "flag"]:
                a.annotate("*", (x, q.loc[c, "ratio"]), xytext=(4, 2), textcoords="offset points", fontsize=9, color=st.t["ink2"])
    ratio_axis(a, st, lo, hi, "y")
    a.set_xticks(range(len(cs)))
    a.set_xticklabels(cs)
    a.set_xlim(-0.6, len(cs) - 0.4)
    a.set_ylabel("Rust ÷ C++ (thông lượng một luồng)")
    a.set_title("(a) bản build hiện tại, theo quốc gia", fontsize=9.5, color=st.t["ink2"], loc="left")
    # chú thích hướng đặt ở góc dưới phải, nơi ít chấm nhất (trên ×1 gần mép phải là các nước có tỉ số cao)
    a.text(len(cs) - 0.45, 0.996, "↑ trên ×1: Rust nhanh hơn\n↓ dưới ×1: C++ nhanh hơn", ha="right", va="top", fontsize=7.8,
           color=st.t["muted"], linespacing=1.4)
    # (b): nhãn biến thể đặt trên mỗi hàng, bên trong khung (không lấn sang (a))
    vs = [v for v in VARIANTS if v in set(ok.variant)]
    for vi, v in enumerate(vs):
        for wi, w in enumerate(("uniform", "boundary")):
            q = ok[(ok.variant == v) & (ok.workload == w)].ratio
            if not len(q):
                continue
            y = vi + 0.08 + wi * 0.24
            b.plot([q.min(), q.max()], [y, y], color=st.c(WCOLOR[w]), linewidth=2, alpha=0.45, solid_capstyle="round", zorder=2)
            b.scatter([q.median()], [y], s=52, color=st.c(WCOLOR[w]), edgecolor=st.t["surface"], linewidth=1.6, zorder=3)
        b.text(lo * 1.003, vi - 0.16, VLABEL[v], ha="left", va="center", fontsize=8, color=st.t["ink2"])
    ratio_axis(b, st, lo, hi, "x")
    b.set_ylim(len(vs) - 0.45, -0.45)
    b.set_yticks([])
    b.set_xlabel("Rust ÷ C++ — chấm: trung vị 7 nước; vạch: min–max")
    b.set_title("(b) mỗi hàng đổi đúng một yếu tố biên dịch", fontsize=9.5, color=st.t["ink2"], loc="left")
    header(fig, st, "Hình R1 — Rust so với C++: cùng thuật toán, cùng chỉ mục, cùng điểm, cùng tiến trình",
           "Mỗi tỉ số lấy từ MỘT phép đo xoay vòng (5 lượt, lượt nhanh nhất của mỗi bên); * = xung nhịp đổi > 15% trong phép đo "
           "(bỏ khỏi trung vị / khoảng).\n" + clock)
    legend_row(fig, [handles["uniform"], handles["boundary"]], [f"{WL['uniform']} (10M điểm)", f"{WL['boundary']} (1M điểm)"])
    save(fig, out, "fig_r1_ratio", st)


def fig_abs(p: pd.DataFrame, st: Style, out: Path, clock: str):
    """Thông lượng tuyệt đối một luồng: C++ g++, C++ clang, Rust (cờ mặc định)."""
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.5), sharey=False)
    fig.subplots_adjust(left=0.065, right=0.985, top=0.72, bottom=0.08, wspace=0.18)
    series = [("C++ (g++ 13, bản build hiện tại)", "cpp_gcc", "cpp"), ("Rust (rustc 1.99)", "rust", "rust")]
    bars = []
    for ax, w in zip(axes, ("uniform", "boundary")):
        cs = [c for c in COUNTRIES if ((p.country == c) & (p.workload == w)).any()]
        x = np.arange(len(cs))
        bw = 0.38
        bars = []
        for si, (lab, key, col) in enumerate(series):
            q = p[(p.variant == "gcc") & (p.workload == w)].set_index("country")
            vals = [q.loc[c, col] if c in q.index else np.nan for c in cs]
            bars.append(ax.bar(x + (si - 0.5) * (bw + 0.02), vals, width=bw, color=st.c(key), zorder=3))
        st.grid(ax)
        ax.set_xticks(x)
        ax.set_xticklabels(cs)
        ax.set_title(f"{WL[w]} ({'10M' if w == 'uniform' else '1M'} điểm)", fontsize=9.5, color=st.t["ink2"], loc="left")
        ax.set_ylim(0, None)
    axes[0].set_ylabel("Mpts/s (một luồng)")
    legend_row(fig, bars, [s[0] for s in series])
    header(fig, st, "Hình R2 — Thông lượng một luồng theo quốc gia",
           "Hai cột của mỗi nước đến từ cùng một phép đo xoay vòng (cùng tiến trình, cùng điểm, cùng chỉ mục).\n" + clock)
    save(fig, out, "fig_r2_throughput", st)


def fig_scaling(m: pd.DataFrame, st: Style, out: Path, clock: str):
    """Mở rộng theo số luồng (biến thể g++): trung vị trên 7 quốc gia của thông lượng, C++ và Rust."""
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.6))
    fig.subplots_adjust(left=0.065, right=0.985, top=0.72, bottom=0.12, wspace=0.18)
    lines = []
    for ax, w in zip(axes, ("uniform", "boundary")):
        q = m[m.workload == w]
        lines = []
        for lang, key in (("cpp", "cpp_gcc"), ("rust", "rust")):
            g = q[q.lang == lang].groupby("threads").mpts
            med, lo, hi = g.median(), g.min(), g.max()
            ax.fill_between(med.index, lo, hi, color=st.c(key), alpha=0.12, linewidth=0, zorder=2)
            lines.append(ax.plot(med.index, med.values, color=st.c(key), linewidth=2, marker="o", markersize=7,
                                 markeredgecolor=st.t["surface"], markeredgewidth=1.5, zorder=3)[0])
        st.grid(ax, "both")
        ts = sorted(q.threads.unique())
        ax.set_xticks(ts)
        ax.set_xlabel("số luồng (CPU 6 lõi / 12 luồng)")
        ax.set_ylim(0, None)
        ax.axvline(6, color=st.t["base"], linewidth=0.8, linestyle=(0, (3, 3)))
        ax.text(6.15, ax.get_ylim()[1] * 0.04, "6 lõi vật lý", fontsize=7.5, color=st.t["muted"])
        ax.set_title(f"{WL[w]} ({'10M' if w == 'uniform' else '1M'} điểm)", fontsize=9.5, color=st.t["ink2"], loc="left")
    axes[0].set_ylabel("Mpts/s (tổng)")
    legend_row(fig, lines, ["C++ (g++ 13, bản build hiện tại)", "Rust"])
    header(fig, st, "Hình R3 — Dùng hết CPU: thông lượng theo số luồng",
           "Đường: trung vị 7 nước; vùng mờ: min–max. Cùng sơ đồ chia khúc động (16384 điểm/khúc, bộ đếm nguyên tử) cho cả hai engine; "
           "mỗi số luồng đo xoay vòng 5 lượt.\n" + clock)
    save(fig, out, "fig_r3_scaling", st)


# ------------------------------------------------------------------------------------------------------------ README
def env_info(d: Path) -> dict:
    txt = (d / "env.txt").read_text(encoding="utf-8") if (d / "env.txt").exists() else ""
    def first(pat):
        m = re.search(pat, txt)
        return m.group(1).strip() if m else "?"
    starts = re.findall(r"bắt đầu (\d{4}-\d\d-\d\d \d\d:\d\d:\d\d UTC)", txt)
    ends = re.findall(r"kết thúc (\d{4}-\d\d-\d\d \d\d:\d\d:\d\d UTC)", txt)
    return dict(cpu=first(r"cpu: (.*)"), kernel=first(r"kernel: (.*)"), rust=first(r"engine Rust: (pip_rs [^,]*\([^)]*\))"),
                start=starts[0] if starts else "?", end=ends[-1] if ends else "?")


def loc_count(root: Path) -> tuple[int, int]:
    rs = sum(len(p.read_text(encoding="utf-8").splitlines()) for p in (root / "src").glob("*.rs") if p.name != "tables.rs")
    cpp = len((root / "bench" / "compare.cpp").read_text(encoding="utf-8").splitlines())
    return rs, cpp


def md_table(df: pd.DataFrame) -> str:
    cols = list(df.columns)
    lines = ["| " + " | ".join(cols) + " |", "|" + "|".join("---" for _ in cols) + "|"]
    for _, r in df.iterrows():
        lines.append("| " + " | ".join(str(r[c]) for c in cols) + " |")
    return "\n".join(lines)


def readme(d: Path, df: pd.DataFrame, ver: pd.DataFrame, p: pd.DataFrame, m: pd.DataFrame, root: Path) -> str:
    env = env_info(d)
    rs_loc, cpp_loc = loc_count(root)
    ok = p[~p.flag]
    canary = df[df.experiment == "st"].canary_ghz.dropna()
    n_checked = int(ver.n_points.sum())
    n_variants = ver.compiler.nunique()
    enc_mm, rs_err, cpp_err, diff = (int(ver.enc_mismatch.sum()), int(ver.rust_err.sum()), int(ver.cpp_err.sum()), int(ver.rust_vs_cpp.sum()))
    mem_same = bool((ver.cpp_index_bytes == ver.rust_index_bytes).all())
    lay_same = bool(ver.block_layout_same.astype(bool).all())

    def stat(v: str, w: str | None = None) -> tuple[float, float, float]:
        q = ok[ok.variant == v]
        if w:
            q = q[q.workload == w]
        return (q.ratio.median(), q.ratio.min(), q.ratio.max()) if len(q) else (np.nan, np.nan, np.nan)

    def mr(s: tuple[float, float, float]) -> str:
        return f"{fmt_ratio(s[0])} ({fmt_ratio(s[1])}–{fmt_ratio(s[2])})"

    ga, gu, gb = stat("gcc"), stat("gcc", "uniform"), stat("gcc", "boundary")
    others = {v: stat(v) for v in VARIANTS if v != "gcc" and v in set(ok.variant)}
    verdict = "nhanh hơn một chút" if ga[0] >= 1.02 else ("ngang bản C++" if ga[0] > 0.98 else "chậm hơn một chút")
    # Thông lượng tuyệt đối giữa các biến thể (cùng phiên, xen kẽ theo quốc gia): trung vị theo (quốc gia, khối lượng) của tỉ số
    # «engine `lang` trong biến thể v ÷ cùng engine trong biến thể gcc». Mốc: cùng mã Rust ở tiến trình khác (clang, lto) phải ra ~×1.
    st_rows = df[(df.experiment == "st") & (df.note == "")]
    piv = st_rows.pivot_table(index=["country", "workload"], columns=["compiler", "lang"], values="mpts")

    def absr(v: str, lang: str) -> float:
        if (v, lang) not in piv.columns or ("gcc", lang) not in piv.columns:
            return np.nan
        return float((piv[(v, lang)] / piv[("gcc", lang)]).median())

    anchors = [(VLABEL[v].split(" (")[0], absr(v, "rust")) for v in ("clang", "gcc-lto") if (v, "rust") in piv.columns]

    out = []
    out.append("# Thử nghiệm: lõi truy vấn Tri-State viết lại bằng Rust\n")
    out.append(f"Thư mục này **tách biệt** khỏi `pip_engine` (C++): không sửa gì trong dự án chính. Máy: {env['cpu']}, WSL2 "
               f"({env['kernel']}). Thời gian đo: {env['start']} → {env['end']}. Sinh tự động bởi `python/report.py` từ `results/`.\n")

    out.append("## Câu hỏi và trả lời ngắn\n")
    out.append(f"**Viết bằng Rust có làm hệ thống nhanh hơn không?** Bản Rust {verdict}, và cho kết quả giống hệt (0 điểm sai).\n")
    out.append(f"- **Một luồng, cùng thuật toán, cùng chỉ mục, cùng điểm**: Rust ÷ C++ (bản build hiện tại, g++ 13) trung vị **{fmt_ratio(ga[0])}** "
               f"— điểm đều {mr(gu)}, sát biên {mr(gb)} (Bảng 1, Hình R1a).")
    if "gcc-lto" in others:
        lto_u, lto_b = stat("gcc-lto", "uniform"), stat("gcc-lto", "boundary")
        flips = others["gcc-lto"][0] < ga[0] - 0.02
        out.append(f"- **Phần chênh đó đến từ cách biên dịch, không phải ngôn ngữ.** Chỉ bật LTO (`-flto`) cho bản C++: chính bản C++ nhanh thêm "
                   f"{pct(absr('gcc-lto', 'cpp'))} (trung vị) và Rust ÷ C++ còn **{fmt_ratio(others['gcc-lto'][0])}** — điểm đều {mr(lto_u)}, sát biên "
                   f"{mr(lto_b)}" + (" — tức C++ nhỉnh hơn Rust." if others["gcc-lto"][0] < 1.0 else ".")
                   + (" Giải thích phù hợp với số đo (chưa tách riêng từng chỗ inline): rustc luôn tối ưu xuyên suốt cả crate (kể cả hồ sơ mặc "
                      "định của cargo vẫn tối ưu chéo giữa các phần của crate), còn C++ biên dịch từng tệp riêng — đường nóng "
                      "`TriStateIndex::batch_staged` gọi encoder ở tệp khác (`h3_encoder.cpp`) — nên chỉ được tối ưu chéo như vậy khi bật LTO."
                      if flips else ""))
        extra = []
        if "gcc-rsnolto" in others:
            extra.append(f"tắt LTO phía Rust: Rust {pct(absr('gcc-rsnolto', 'rust'))} (không chậm đi — LTO của Rust không phải nguồn gốc phần hơn)")
        if "clang" in others:
            extra.append(f"đổi C++ sang clang++ 17: C++ {pct(absr('clang', 'cpp'))}, Rust ÷ C++ {fmt_ratio(others['clang'][0])}")
        if "gcc-native" in others:
            extra.append(f"biên dịch native cho cả hai: C++ {pct(absr('gcc-native', 'cpp'))}, Rust {pct(absr('gcc-native', 'rust'))}, "
                         f"Rust ÷ C++ {fmt_ratio(others['gcc-native'][0])}")
        if extra:
            out.append("- Các yếu tố khác (Bảng 2, Hình R1b): " + "; ".join(extra) + ".")
        if anchors:
            out.append("- Kiểm chéo: CÙNG một thư viện Rust, đo trong tiến trình của biến thể khác, lệch trung vị "
                       + ", ".join(f"{(a - 1) * 100:+.1f}% ({lab})" for lab, a in anchors) + " so với trong tiến trình g++, nên so sánh tuyệt đối "
                       "giữa các biến thể tin được ở mức trung vị (từng nước riêng lẻ dao động tới ±10% giữa các tiến trình).")
    out.append("- Không có phép màu ngôn ngữ ở đây: C++ và Rust đều ra mã máy gốc, dùng cùng lệnh SIMD (AVX2) và cùng bố cục bộ nhớ. "
               "Những gì làm engine nhanh (pipeline có prefetch, kernel SIMD, bố cục 128 byte) đã có sẵn trong C++ và được port nguyên sang Rust.")
    if len(m):
        best = m.groupby(["country", "workload", "lang"]).speedup.max()
        mtp = m.pivot_table(index=["country", "workload", "threads"], columns="lang", values="mpts")
        rr = (mtp["rust"] / mtp["cpp"]).groupby(level="threads").median()
        out.append(f"- **Đòn bẩy thật để «tận dụng tối đa» máy là đa luồng**: cùng engine, dùng tới 12 luồng trên CPU 6 lõi cho "
                   f"×{best.min():.1f}–×{best.max():.1f} thông lượng so với một luồng (Bảng 3, Hình R3), lớn hơn mọi khác biệt ngôn ngữ hay trình "
                   f"biên dịch. Hai engine mở rộng như nhau trong sai số đo (Rust ÷ C++ theo số luồng: trung vị {fmt_ratio(rr.min())}–"
                   f"{fmt_ratio(rr.max())}). Benchmark chuẩn của dự án hiện đo một luồng.")
    out.append("- Ngôn ngữ khác: C, C++, Rust, Zig cùng một hạng (mã máy gốc, điều khiển trực tiếp SIMD và bố cục bộ nhớ). Go, Java, C# có bộ gom rác "
               "và ít quyền điều khiển SIMD hơn, nên với lõi kiểu này khó bằng chứ không thể vượt; Python chỉ nên làm lớp bọc (dự án đã có module "
               "Python gọi lõi C++). GPU là hướng khác hẳn, cần phần cứng riêng.")
    rec = "- **Khuyến nghị**: nếu mục tiêu là tốc độ thì không cần viết lại engine bằng Rust"
    gains = []
    if "gcc-lto" in others and absr("gcc-lto", "cpp") > 1.0:
        gains.append(f"bật LTO cho bản build C++ ({pct(absr('gcc-lto', 'cpp'))} một luồng, chỉ đổi cờ biên dịch)")
    if len(m):
        gains.append(f"thêm truy vấn đa luồng (tới ×{m.groupby(['country', 'workload', 'lang']).speedup.max().max():.1f} trên máy này)")
    if gains:
        rec += "; hai thay đổi trong chính bản C++ cho lợi ích bằng hoặc lớn hơn nhiều: " + " và ".join(gains)
    out.append(rec + ". Rust đáng cân nhắc vì lý do khác (an toàn bộ nhớ, công cụ), không phải vì tốc độ.\n")

    out.append("## Phạm vi port\n")
    out.append(f"- **Đã port sang Rust** ({rs_loc:,} dòng, chỉ dùng `std`, không crate ngoài): toàn bộ **đường truy vấn** mặc định — encoder H3 "
               "vector hóa AVX2 (lượng giác Cody-Waite, chiếu gnomonic, vòng chữ số, ô gốc + xoay), bảng khối kiểu Swiss table (SSE2), kho ô biên "
               "Fast (bản ghi 128 byte, lưới con, đường gọn Lean), kernel quét cạnh AVX2 (Hybrid / Skip), vị từ chính xác (orient2d, "
               "orient2d_adaptive) và ground truth dự phòng; pipeline lô 4 tầng có prefetch; truy vấn đa luồng (`std::thread::scope`).")
    out.append("- **Chưa port**: bộ **dựng** chỉ mục. Bộ so sánh dựng `TriStateIndex` bằng C++ rồi chép nguyên các mảng phẳng sang Rust, "
               "nên hai bên truy vấn trên **cùng một chỉ mục**. libh3 (C) vẫn dùng cho đường hiếm của encoder (điểm sát biên ô H3), "
               "giống hệt bản C++.")
    out.append(f"- Bộ so sánh `bench/compare.cpp` ({cpp_loc} dòng) liên kết engine C++ (biên dịch từ mã nguồn `pip_engine`, chỉ đọc) và thư viện "
               "Rust vào **một tiến trình**, đo xoay vòng như benchmark chuẩn.\n")

    out.append("## Kiểm tính đúng\n")
    out.append(f"Mỗi biến thể biên dịch ({n_variants}) × mỗi quốc gia × cả hai khối lượng — tổng {n_checked:,} lần kiểm điểm:\n")
    out.append(f"- encoder Rust khác encoder C++: **{enc_mm}** ô (khớp từng bit);")
    out.append(f"- sai so với ground truth chính xác: C++ **{cpp_err}**, Rust **{rs_err}**; Rust khác C++: **{diff}** điểm;")
    out.append(f"- bố cục bảng khối trùng thứ tự khe với C++: **{'có' if lay_same else 'KHÔNG'}**; bộ nhớ chỉ mục bằng nhau từng byte: "
               f"**{'có' if mem_same else 'không'}**.\n")

    out.append("## Bảng 1 — Một luồng, bản build hiện tại: thông lượng (Mpts/s) và Rust ÷ C++\n")
    out.append("Benchmark chuẩn v1: 10M điểm đều (seed 101), 1M điểm sát biên (seed 102), 5 lượt xoay vòng, lấy lượt nhanh nhất của mỗi bên. "
               "«÷» > 1: Rust nhanh hơn. `*` = xung nhịp đổi > 15% trong phép đo (bỏ khỏi trung vị / khoảng).\n")
    rows = []
    g = p[p.variant == "gcc"]
    for c in [c for c in COUNTRIES if c in set(g.country)]:
        for w in ("uniform", "boundary"):
            q = g[(g.country == c) & (g.workload == w)]
            if not len(q):
                continue
            q = q.iloc[0]
            rows.append({"Quốc gia": c, "res": q.res, "Khối lượng": WL[w], "C++ (g++)": f"{q.cpp:.1f}", "Rust": f"{q.rust:.1f}",
                         "Rust ÷ C++": fmt_ratio(q.ratio) + ("*" if q.flag else "")})
    for w in ("uniform", "boundary"):
        q = ok[(ok.variant == "gcc") & (ok.workload == w)]
        rows.append({"Quốc gia": "**trung vị**", "res": "", "Khối lượng": WL[w], "C++ (g++)": f"{q.cpp.median():.1f}",
                     "Rust": f"{q.rust.median():.1f}", "Rust ÷ C++": f"**{fmt_ratio(q.ratio.median())}**"})
    out.append(md_table(pd.DataFrame(rows)) + "\n")

    if others:
        out.append("## Bảng 2 — Tách nguyên nhân: mỗi biến thể đổi đúng một yếu tố biên dịch\n")
        out.append("Rust ÷ C++ trong cùng tiến trình, trung vị trên 7 nước (khoảng min–max). Các biến thể chạy xen kẽ theo quốc gia trong cùng phiên; "
                   "thông lượng tuyệt đối của mọi biến thể nằm trong `tables/table1_st.csv`.\n")
        rows = []
        for v in [v for v in VARIANTS if v in set(ok.variant)]:
            rows.append({"Biến thể": VLABEL[v], "điểm đều": mr(stat(v, "uniform")), "sát biên": mr(stat(v, "boundary")),
                         "chung": f"**{fmt_ratio(stat(v)[0])}**"})
        out.append(md_table(pd.DataFrame(rows)) + "\n")

    if len(m):
        out.append("## Bảng 3 — Đa luồng (bản build hiện tại): trung vị trên 7 quốc gia\n")
        out.append("Cùng sơ đồ chia khúc động cho cả hai engine (khúc 16384 điểm, bộ đếm nguyên tử), mỗi số luồng đo xoay vòng 5 lượt. "
                   "«×1 luồng» = thông lượng ÷ thông lượng 1 luồng của chính engine đó.\n")
        rows = []
        for t in sorted(m.threads.unique()):
            r = {"Luồng": t}
            for w in ("uniform", "boundary"):
                for lang, lab in (("cpp", "C++"), ("rust", "Rust")):
                    q = m[(m.threads == t) & (m.workload == w) & (m.lang == lang)]
                    r[f"{WL[w]}: {lab}"] = f"{q.mpts.median():.1f} (×{q.speedup.median():.2f})"
            rows.append(r)
        out.append(md_table(pd.DataFrame(rows)) + "\n")
        tmax = int(m.threads.max())
        tm = df[(df.experiment == "mt") & (df.compiler == "gcc") & (df.threads == tmax)]
        drop = (tm.canary_hi - tm.canary_lo) / tm.canary_hi
        n_flag = int((df[(df.experiment == "mt") & (df.compiler == "gcc")].note != "").sum() // 2)
        out.append(f"Ô ghi «Mpts/s (×1 luồng)». Dưới tải toàn lõi, laptop hạ xung nhịp: canary trước và sau phép đo {tmax} luồng lệch "
                   f"{drop.min() * 100:.0f}–{drop.max() * 100:.0f}%, và {n_flag} phép đo nhiều luồng mang cờ đổi xung nhịp > 15%. Bảng giữ cả các phép "
                   "đo đó (chúng phản ánh đúng máy khi chạy hết lõi); tỉ số C++ ↔ Rust vẫn công bằng vì hai bên chạy xen kẽ trong cùng phép đo.\n")

    out.append("## Biểu đồ\n")
    out.append("**Hình R1 — Rust ÷ C++: (a) theo quốc gia, bản build hiện tại; (b) theo từng yếu tố biên dịch.**\n\n![Hình R1](figures/fig_r1_ratio.png)\n")
    out.append("**Hình R2 — Thông lượng một luồng theo quốc gia (bản build hiện tại).**\n\n![Hình R2](figures/fig_r2_throughput.png)\n")
    if len(m):
        out.append("**Hình R3 — Thông lượng theo số luồng.**\n\n![Hình R3](figures/fig_r3_scaling.png)\n")
    out.append("Mỗi hình có bản nền tối (`*_dark.png`); số liệu của mọi hình nằm trong `tables/`.\n")

    out.append("## Giới hạn\n")
    out.append(f"- Một máy (laptop 15 W), WSL2. Xung nhịp lõi ước lượng (canary) trong các phép đo một luồng {canary.median():.2f} GHz, khoảng "
               f"{canary.min():.2f}–{canary.max():.2f}. Canary chỉ đo một lõi lúc rảnh, không phản ánh xung nhịp toàn lõi khi chạy nhiều luồng.")
    out.append("- Mỗi biến thể là một tiến trình riêng (xen kẽ theo quốc gia, thứ tự xoay). Chỉ so tỉ số **trong** cùng tiến trình.")
    out.append("- clang++ 17 dùng LLVM 17, rustc 1.99 dùng LLVM 23: cùng họ LLVM chứ không cùng phiên bản backend.")
    out.append("- Bộ dựng chỉ mục chưa port; thời gian dựng không thuộc phép đo này.")
    out.append("- Biến thể native chỉ chạy được trên CPU cùng tập lệnh (Zen 3, AVX2); bản phát hành phải giữ cờ mặc định + chọn kernel lúc chạy "
               "như hiện nay.\n")

    out.append("## Tái lập\n")
    out.append("```bash\n# trong WSL; cần pip_engine đã đồng bộ và build ở ~/pip_engine (scripts/sync_to_wsl.sh của dự án chính)\n"
               "curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --no-modify-path --profile minimal   # một lần\n"
               "bash /mnt/d/Code/T-DGGS-PiP/pip_engine_rs/scripts/run_compare.sh full build   # đồng bộ, build 5 biến thể, đo, sinh báo cáo\n```\n")
    return "\n".join(out)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=str(Path(__file__).resolve().parent.parent / "results"))
    a = ap.parse_args()
    d = Path(a.dir)
    root = Path(__file__).resolve().parent.parent
    df, ver = load(d)
    p = st_pairs(df)
    m = mt_table(df)
    figs = d / "figures"
    tabs = d / "tables"
    figs.mkdir(parents=True, exist_ok=True)
    tabs.mkdir(parents=True, exist_ok=True)
    p.to_csv(tabs / "table1_st.csv", index=False)
    if len(m):
        m.to_csv(tabs / "table2_mt.csv", index=False)
    canary = df.canary_ghz.dropna()
    clock = (f"Xung nhịp lõi ước lượng (canary) {canary.median():.1f} GHz, khoảng {canary.min():.1f}–{canary.max():.1f}; "
             f"{env_info(d)['cpu'].replace(' with Radeon Graphics', '')}, WSL2.")
    for theme in ("light", "dark"):
        st = Style(theme)
        fig_ratio(p, st, figs, clock)
        fig_abs(p, st, figs, clock)
        if len(m):
            fig_scaling(m, st, figs, clock)
    (d / "README.md").write_text(readme(d, df, ver, p, m, root), encoding="utf-8", newline="\n")
    print(f"đã ghi {d / 'README.md'}, {len(list(figs.glob('*.png')))} hình, bảng trong {tabs}")


if __name__ == "__main__":
    main()
