#!/usr/bin/env python3
"""Tóm tắt A/B LTO (§14): benchmark chuẩn «bench» chạy bằng hai bản build (LTO / không LTO), xen kẽ theo quốc gia.

    python python/summarize_lto_ab.py --dir docs/results/opt4_lto

Đầu vào: <dir>/results_lto.csv, <dir>/results_nolto.csv (phase5_bench bench). Đầu ra: <dir>/README.md, <dir>/figures/fig_lto_ab(.png,
_dark.png), <dir>/figures/tables/fig_lto_ab.csv. Tỉ số = thông lượng bản LTO ÷ bản không LTO của CÙNG phương pháp, cùng quốc gia, cùng
khối lượng; GEOS (thư viện ngoài, không được LTO ở cả hai bản) là mốc kiểm phiên đo.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
import visualize_results as vr  # noqa: E402
import visualize_rerun as vrr  # noqa: E402

T = "throughput_mpts"
METHODS = ["tristate", "juhasz", "slab", "geos"]
LABEL = {"tristate": "Tri-State", "juhasz": "Juhász (cùng encoder)", "slab": "Slab theo x (SIMD)", "geos": "GEOS (mốc: không LTO ở cả hai)"}
COUNTRIES = ["VNM", "NOR", "IDN", "CHL", "USA", "RUS", "CAN"]
WL = {"uniform": "điểm đều", "boundary": "sát biên"}


def load(d: Path) -> pd.DataFrame:
    a, b = vr.load(d / "results_lto.csv"), vr.load(d / "results_nolto.csv")
    key = ["polygon", "workload", "method"]
    a, b = a[a.experiment == "bench"], b[b.experiment == "bench"]
    m = a[key + [T, "canary_ghz", "note", "fp", "fn"]].merge(b[key + [T, "canary_ghz", "note", "fp", "fn"]], on=key, suffixes=("_lto", "_nolto"))
    m["ratio"] = m[f"{T}_lto"] / m[f"{T}_nolto"]
    m["flag"] = (m.note_lto.fillna("") != "") | (m.note_nolto.fillna("") != "")
    m["polygon"] = pd.Categorical(m.polygon, [c for c in COUNTRIES if c in set(m.polygon)], ordered=True)
    return m.sort_values(["polygon", "workload", "method"], ascending=[True, False, True]).reset_index(drop=True)


def fig(m: pd.DataFrame, st: vr.Style, out: Path) -> None:
    ok = m[~m.flag]
    fig_w = 10.0
    lines = vrr.wrap(["Tỉ số thông lượng bản LTO ÷ bản không LTO, cùng phương pháp, cùng quốc gia, cùng khối lượng; > ×1: LTO nhanh hơn. "
                      "Chấm nhỏ: từng quốc gia × khối lượng; chấm lớn: trung vị. GEOS không được LTO ở cả hai bản nên là mốc kiểm phiên đo."], fig_w)
    handles = [Line2D([], [], lw=0, marker="o", ms=7, mfc=st.t["series"][k], mec=st.t["surface"], label=lab)
               for k, lab in ((0, WL["uniform"]), (2, WL["boundary"]))]
    hd = vrr.head_h(len(lines), 2, 2)
    fig_h = 0.62 * len(METHODS) + 1.0 + hd + vr.FOOT_IN
    f, ax = plt.subplots(figsize=(fig_w, fig_h))
    f.subplots_adjust(left=0.27, right=0.97, top=1 - hd / fig_h, bottom=(vr.FOOT_IN + 0.4) / fig_h)
    vr.style_axes(ax, st, grid=False)
    ax.xaxis.grid(True, color=st.t["grid"], lw=0.8, zorder=0)
    rows = []
    for i, meth in enumerate(METHODS):
        y0 = len(METHODS) - 1 - i
        for j, wl in enumerate(("uniform", "boundary")):
            q = ok[(ok.method == meth) & (ok.workload == wl)]
            if not len(q):
                continue
            y = y0 + (0.13 if j == 0 else -0.13)
            col = st.t["series"][0 if j == 0 else 2]
            ax.scatter(q.ratio, [y] * len(q), s=22, color=col, alpha=0.55, edgecolor="none", zorder=3)
            med = float(q.ratio.median())
            ax.scatter([med], [y], s=70, color=col, edgecolor=st.t["surface"], linewidth=1.4, zorder=4)
            ax.annotate(f"×{med:.3f}", (med, y), xytext=(8, 0), textcoords="offset points", va="center", fontsize=8.0, color=st.t["ink2"])
            rows.append(dict(method=meth, workload=wl, median_ratio=med, min_ratio=float(q.ratio.min()), max_ratio=float(q.ratio.max()), n=len(q)))
    ax.axvline(1.0, color=st.t["ink2"], lw=1.0, zorder=2)
    ax.set_yticks(range(len(METHODS)))
    ax.set_yticklabels([LABEL[k] for k in reversed(METHODS)], fontsize=8.6, color=st.t["ink2"])
    lo, hi = min(0.95, float(ok.ratio.min()) - 0.01), max(1.10, float(ok.ratio.max()) + 0.03)
    ax.set_xlim(lo, hi)
    ax.set_ylim(-0.6, len(METHODS) - 0.4)
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"×{v:.2f}"))
    ax.tick_params(axis="x", labelsize=8.0, labelcolor=st.t["ink2"])
    vrr.header2(f, st, "LTO: thông lượng bản build có LTO so với không LTO (benchmark chuẩn, một luồng)", lines, 2, handles=handles)
    vr.save(f, st, out, "fig_lto_ab", pd.DataFrame(rows))


def readme(m: pd.DataFrame, d: Path) -> None:
    ok = m[~m.flag]
    med = {(k, w): ok[(ok.method == k) & (ok.workload == w)].ratio.median() for k in METHODS for w in ("uniform", "boundary")}
    allm = {k: ok[ok.method == k].ratio.median() for k in METHODS}
    errs = int((m[m.method != "juhasz"][["fp_lto", "fn_lto", "fp_nolto", "fn_nolto"]].sum()).sum())
    g = pd.concat([m.canary_ghz_lto, m.canary_ghz_nolto]).dropna()
    L = ["# A/B LTO (§14): bản build có LTO so với không LTO", "",
         "Benchmark chuẩn «bench» (một luồng; 7 quốc gia; 10M điểm đều + 1M điểm sát biên; mỗi bản đo xoay vòng 5 lượt), chạy bằng hai bản "
         "build của CÙNG mã nguồn — `build/` (LTO, mặc định từ §14) và `build-nolto/` (`-DPIP_ENABLE_LTO=OFF`) — xen kẽ theo quốc gia, thứ tự "
         "đổi mỗi quốc gia. Sinh bởi `python/summarize_lto_ab.py`; chạy lại: `bash scripts/run_lto_ab.sh`.", "",
         "## Kết quả", "",
         f"- **Tri-State**: LTO ÷ không LTO trung vị **×{allm['tristate']:.3f}** (điểm đều ×{med[('tristate', 'uniform')]:.3f}, sát biên "
         f"×{med[('tristate', 'boundary')]:.3f}).",
         f"- Juhász (cùng encoder H3 của dự án) ×{allm['juhasz']:.3f}; slab ×{allm['slab']:.3f}.",
         f"- **Mốc GEOS** (thư viện ngoài, không LTO ở cả hai bản): ×{allm['geos']:.3f} — phiên đo ổn định ở mức trung vị.",
         f"- Tri-State, GEOS, slab: **{errs} điểm sai** ở cả hai bản (ground truth chính xác trên mọi điểm).", "",
         "## Bảng — thông lượng (Mpts/s) và tỉ số LTO ÷ không LTO", "",
         "| Quốc gia | Khối lượng | Tri-State: không LTO | Tri-State: LTO | ÷ | Juhász ÷ | Slab ÷ | GEOS ÷ (mốc) |", "|---|---|---|---|---|---|---|---|"]
    for (c, w), q in m.groupby(["polygon", "workload"], observed=True, sort=False):
        r = {k: q[q.method == k] for k in METHODS}
        def rt(k):
            return f"×{r[k].ratio.iloc[0]:.3f}" + ("*" if r[k].flag.iloc[0] else "") if len(r[k]) else "-"
        tri = r["tristate"]
        L.append(f"| {c} | {WL[w]} | {tri[f'{T}_nolto'].iloc[0]:.1f} | {tri[f'{T}_lto'].iloc[0]:.1f} | **{rt('tristate')}** | {rt('juhasz')} | "
                 f"{rt('slab')} | {rt('geos')} |")
    L += ["", "`*` = xung nhịp đổi > 15% trong một trong hai phép đo (bỏ khỏi trung vị).", "",
          "![Hình LTO](figures/fig_lto_ab.png)", "",
          f"Điều kiện đo: xung nhịp lõi ước lượng (canary) {g.median():.2f} GHz, khoảng {g.min():.2f}–{g.max():.2f}; mỗi bản một tiến trình, "
          "xen kẽ theo quốc gia. Tỉ số từng quốc gia giữa hai tiến trình dao động vài %, nên chỉ đọc trung vị.", ""]
    (d / "README.md").write_text("\n".join(L), encoding="utf-8", newline="\n")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", type=Path, required=True)
    a = ap.parse_args()
    m = load(a.dir)
    g = pd.concat([m.canary_ghz_lto, m.canary_ghz_nolto]).dropna()
    vr.CLOCK_NOTE = f"Xung nhịp lõi ước lượng (canary) {g.median():.2f} GHz, khoảng {g.min():.2f}–{g.max():.2f}; AMD Ryzen 5 PRO 7530U, WSL2, AVX2"
    for th in ("light", "dark"):
        fig(m, vr.Style(th, False, 150, ["png"]), a.dir / "figures")
    readme(m, a.dir)
    print(f"đã ghi {a.dir / 'README.md'}")


if __name__ == "__main__":
    main()
