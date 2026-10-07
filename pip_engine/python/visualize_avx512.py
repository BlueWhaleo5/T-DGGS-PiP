#!/usr/bin/env python3
"""Biểu đồ và bảng cho kết quả Pha 5b (AVX-512 trên Intel Xeon, AWS) — dùng lại kiểu dáng của visualize_results.py.

    python python/visualize_avx512.py --csv docs/results/avx512_c6i/results.csv --out docs/results/avx512_c6i/figures
    python python/visualize_avx512.py --csv docs/results/avx512_c7i/results.csv --out docs/results/avx512_c7i/figures         --hw "Intel Xeon Platinum 8488C (AWS c7i.xlarge, 4 vCPU)"

Nhãn phần cứng và TSC đọc từ phase5_env.txt cạnh CSV (dòng model name, machine (DMI), TSC); --hw ghi đè nhãn (lần chạy c7i
không có dòng DMI).

Không dùng visualize_results.py trực tiếp cho CSV này vì nhãn/chú thích của nó gắn với «AVX2, AMD Ryzen» và hàm `tri()` của nó sẽ lấy
dòng `tristate` (ở đây là AVX-512) mà không gọi tên. Ở đây mỗi mức ISA là một chuỗi có tên rõ ràng:
    fig8_isa_tristate        Tri-State vô hướng / AVX2 ép buộc / AVX-512 (cùng phiên, cùng phần cứng): thông lượng theo số đỉnh
    fig9_avx512_baselines    Tri-State AVX-512 vs Juhász, GEOS, R-tree, slab AVX-512 (điểm đều, res 10)
    summary_avx512.md        bảng: ISA, so baseline, điểm bám biên, ablation (E6), độ chính xác, bộ nhớ
Màu: thang một sắc xanh (Tri-State) sáng → đậm = vô hướng → AVX2 → AVX-512 (thứ tự độ lớn); baseline giữ màu thực thể như Pha 5.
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

sys.path.insert(0, str(Path(__file__).resolve().parent))
import visualize_results as vr  # noqa: E402

T = "throughput_mpts"
ISA_KEYS = ["isa_scalar", "isa_avx2", "isa_avx512"]
ISA_LABEL = {"isa_scalar": "Tri-State vô hướng (encoder + Stage 2)", "isa_avx2": "Tri-State AVX2 (ép buộc)", "isa_avx512": "Tri-State AVX-512"}
ISA_COLOR = {  # cùng một sắc xanh, đậm dần theo mức SIMD
    "light": {"isa_scalar": "#a9c8f0", "isa_avx2": "#5b9be6", "isa_avx512": "#1c5fb0"},
    "dark": {"isa_scalar": "#2f4f7a", "isa_avx2": "#4a82cf", "isa_avx512": "#8db8f0"},
}
BASE_LABEL = {"tristate": "Tri-State AVX-512", "juhasz": "Juhász (encoder vector AVX-512)", "geos": "GEOS (prepared)",
              "rtree": "R-tree cạnh + ray casting", "slab": "Slab theo x AVX-512 (≈ Simba)"}
HW = "Intel Xeon (AVX-512), một luồng"  # đặt lại trong main() từ phase5_env.txt / --hw
POLYS = ["F1K", "F10K", "F100K"]


class IsaStyle(vr.Style):
    def color(self, key: str) -> str:
        return ISA_COLOR[self.name][key] if key in ISA_COLOR[self.name] else super().color(key)

    def label(self, key: str) -> str:
        return ISA_LABEL.get(key) or BASE_LABEL.get(key) or super().label(key)


def one(df: pd.DataFrame, **kw) -> float:
    d = df
    for k, v in kw.items():
        d = d[d[k] == v]
    return float(d[T].iloc[0]) if len(d) else float("nan")


def isa_value(df: pd.DataFrame, key: str, polygon: str, workload: str, res: int) -> float:
    exp = "e1" if workload == "uniform" else "e3"
    d = df[(df.experiment == exp) & (df.polygon == polygon) & (df.workload == workload) & (df.res == res)]
    method = {"isa_scalar": "tristate_scalar", "isa_avx2": "tristate_avx2", "isa_avx512": "tristate"}[key]
    d = d[d.method == method]
    if key == "isa_avx512":
        d = d[d.encoder == "vec"]
    return float(d[T].iloc[0]) if len(d) else float("nan")


def fig8(df: pd.DataFrame, st: IsaStyle, out: Path) -> None:
    wls, ress = ["uniform", "boundary"], [10, 12]
    hd = vr.head_in(3)
    fig_h = 3.0 * len(wls) + hd + vr.FOOT_IN
    fig, axes = plt.subplots(len(wls), len(ress), figsize=(4.6 * len(ress) + 1.0, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.075, right=0.985, top=1 - hd / fig_h, bottom=vr.FOOT_IN / fig_h, wspace=0.12, hspace=0.42)
    rows, panels = [], {}
    for r, wl in enumerate(wls):
        for c, res in enumerate(ress):
            s = {k: [isa_value(df, k, p, wl, res) for p in POLYS] for k in ISA_KEYS}
            panels[(r, c)] = s
            for i, p in enumerate(POLYS):
                for k in ISA_KEYS:
                    rows.append(dict(workload=wl, res=res, polygon=p, level=k, throughput_mpts=s[k][i]))
    for r, wl in enumerate(wls):
        row_max = max(v for c in range(len(ress)) for k in ISA_KEYS for v in panels[(r, c)][k] if not math.isnan(v))
        for c, res in enumerate(ress):
            ax = axes[r][c]
            ax.set_ylim(0, row_max * 1.14)
            vr.style_axes(ax, st, ylabel="Mpts/s (triệu điểm/giây)" if c == 0 else None)
            fig.canvas.draw()
            vr.grouped_bars(ax, st, [vr.poly_label(p) for p in POLYS], panels[(r, c)], ISA_KEYS, label_keys=set(ISA_KEYS))
            ax.set_title(f"res {res} · {vr.WORKLOAD_LABEL[wl]}", loc="left", fontsize=9, color=st.t["ink2"], pad=6)
            if r == len(wls) - 1:
                ax.set_xlabel("Số đỉnh vòng ngoài (đa giác fractal có 2 lỗ)", fontsize=8.6, color=st.t["ink2"])
    u = [isa_value(df, "isa_avx512", p, "uniform", 10) / isa_value(df, "isa_avx2", p, "uniform", 10) for p in POLYS]
    b = [isa_value(df, "isa_avx512", p, "boundary", res) / isa_value(df, "isa_avx2", p, "boundary", res) for p in POLYS for res in (10, 12)]
    vr.header(fig, st, "Tri-State: vô hướng → AVX2 → AVX-512 (cùng phiên, cùng phần cứng)",
              f"AVX-512 nhanh hơn AVX2 {min(u):.2f}–{max(u):.2f}× (điểm đều) và {min(b):.2f}–{max(b):.2f}× (điểm bám biên); 0 điểm sai ở cả ba mức",
              ISA_KEYS)
    vr.save(fig, st, out, "fig8_isa_tristate", pd.DataFrame(rows))


def fig9(df: pd.DataFrame, st: IsaStyle, out: Path) -> None:
    keys = ["tristate", "juhasz", "geos", "rtree", "slab"]
    ress = [10, 12]
    hd = vr.head_in(len(keys))
    fig_h = 3.0 + hd + vr.FOOT_IN
    fig, axes = plt.subplots(1, 2, figsize=(10.2, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.075, right=0.985, top=1 - hd / fig_h, bottom=vr.FOOT_IN / fig_h, wspace=0.12)
    e1 = df[(df.experiment == "e1") & (df.workload == "uniform")]
    rows, panels = [], []
    for res in ress:
        s = {}
        for k in keys:
            vals = []
            for p in POLYS:
                q = e1[e1.polygon == p]
                if k == "tristate":
                    v = one(q[(q.encoder == "vec")], method="tristate", res=res)
                elif k == "juhasz":
                    v = one(q[(q.encoder == "vec")], method="juhasz", res=res)
                elif k == "slab":
                    v = one(q, method="slab", simd="avx512")
                else:
                    v = one(q, method=k)
                vals.append(v)
                rows.append(dict(res=res, polygon=p, method=k, throughput_mpts=v))
            s[k] = vals
        panels.append(s)
    top = max(v for s in panels for k in keys for v in s[k] if not math.isnan(v))
    for c, res in enumerate(ress):
        ax = axes[0][c]
        ax.set_ylim(0, top * 1.14)
        vr.style_axes(ax, st, ylabel="Mpts/s (triệu điểm/giây)" if c == 0 else None)
        fig.canvas.draw()
        vr.grouped_bars(ax, st, [vr.poly_label(p) for p in POLYS], panels[c], keys, label_keys={"tristate", "juhasz", "slab"})
        ax.set_title(f"res {res} · điểm đều trong hộp bao (10M điểm)", loc="left", fontsize=9, color=st.t["ink2"], pad=6)
        ax.set_xlabel("Số đỉnh vòng ngoài (đa giác fractal có 2 lỗ)", fontsize=8.6, color=st.t["ink2"])
    vr.header(fig, st, "AVX-512: Tri-State vs Juhász, GEOS, R-tree, slab (cùng phiên)",
              "Mọi phương pháp trừ Juhász đều exact (0 điểm sai); slab dùng cùng kernel Stage 2 AVX-512; Juhász không exact (hình 2 của Pha 5)",
              keys, labels={k: BASE_LABEL[k] for k in keys})
    vr.save(fig, st, out, "fig9_avx512_baselines", pd.DataFrame(rows))


# ------------------------------------------------------------------------------------------------------ bảng
def md_table(head: list[str], rows: list[list]) -> list[str]:
    return vr.md_table(head, rows) + [""]


def r2(a: float, b: float) -> str:
    return f"{a / b:.2f}×" if b and not math.isnan(a) and not math.isnan(b) else "-"


def summary(df: pd.DataFrame, out: Path) -> None:
    L = ["# Tóm tắt số liệu Pha 5b: AVX-512 trên Intel Xeon (sinh tự động từ results.csv)", ""]
    g = df.canary_ghz.dropna()
    L += [f"- {len(df)} dòng; {HW}; chế độ ground truth: {', '.join(sorted(df.ground_truth_mode.dropna().unique()))}",
          f"- xung nhịp lõi ước lượng (canary): trung vị {g.median():.2f} GHz, khoảng {g.min():.2f}–{g.max():.2f} "
          f"(dao động {100 * (g.max() - g.min()) / g.median():.1f}%)", ""]
    exact = df[df.method.str.startswith("tristate") | df.method.isin(["rtree", "slab", "geos", "exact_scalar"])]
    L += [f"- dòng của phương pháp exact có FP/FN > 0: {int(((exact.fp > 0) | (exact.fn > 0)).sum())}  (mong đợi 0)",
          f"- dòng của phương pháp exact khác GEOS: {int((exact.vs_geos_mismatch > 0).sum())}  (mong đợi 0)", ""]

    L += ["## 1. Mức ISA của Tri-State (điểm đều, 10M điểm; Mpts/s)", ""]
    rows = []
    for res in (10, 12):
        for p in POLYS:
            s, a2, a5 = (isa_value(df, k, p, "uniform", res) for k in ISA_KEYS)
            rows.append([p, res, f"{s:.2f}", f"{a2:.2f}", f"{a5:.2f}", r2(a2, s), r2(a5, a2), r2(a5, s)])
    L += md_table(["đa giác", "res", "vô hướng", "AVX2", "AVX-512", "AVX2/vô hướng", "AVX-512/AVX2", "AVX-512/vô hướng"], rows)

    L += ["## 2. Điểm bám biên (E3, 10M điểm; Mpts/s) — toàn bộ là Stage 2", ""]
    rows = []
    e3 = df[(df.experiment == "e3") & (df.workload == "boundary")]
    for res in (10, 12):
        for p in POLYS:
            s, a2, a5 = (isa_value(df, k, p, "boundary", res) for k in ISA_KEYS)
            sl = one(e3[e3.polygon == p], method="slab", simd="avx512")
            ju = one(e3[(e3.polygon == p) & (e3.encoder == "vec")], method="juhasz", res=res)
            rows.append([p, res, f"{s:.2f}", f"{a2:.2f}", f"{a5:.2f}", r2(a5, a2), f"{sl:.2f}", r2(a5, sl), f"{ju:.2f}"])
    L += md_table(["đa giác", "res", "vô hướng", "AVX2", "AVX-512", "AVX-512/AVX2", "slab AVX-512", "Tri-State/slab", "Juhász (không exact)"], rows)

    L += ["## 3. Tri-State AVX-512 so với các baseline (E1, điểm đều, res 10)", ""]
    e1 = df[(df.experiment == "e1") & (df.workload == "uniform")]
    rows = []
    for p in POLYS:
        q = e1[e1.polygon == p]
        t5 = one(q[q.encoder == "vec"], method="tristate", res=10)
        vals = {"geos": one(q, method="geos"), "rtree": one(q, method="rtree"), "slab AVX2": one(q, method="slab", simd="avx2"),
                "slab AVX-512": one(q, method="slab", simd="avx512"), "juhasz": one(q[q.encoder == "vec"], method="juhasz", res=10)}
        rows.append([p, f"{t5:.2f}"] + [f"{vals[k]:.2f} ({r2(t5, vals[k])})" for k in vals])
    L += md_table(["đa giác", "Tri-State", "GEOS (÷)", "R-tree (÷)", "slab AVX2 (÷)", "slab AVX-512 (÷)", "Juhász (÷)"], rows)
    L += ["Số trong ngoặc là Tri-State chia baseline (> 1 = Tri-State nhanh hơn).", ""]

    L += ["## 4. Ablation (E6, Mpts/s) — tách đóng góp của AVX-512 trong encoder và Stage 2", ""]
    e6 = df[df.experiment == "e6"]
    order = ["tristate", "tristate_avx2", "tristate_s2_avx2", "tristate_enc_avx2", "tristate_simd_scalar", "tristate_enc_scalarfma",
             "tristate_scalar", "tristate_enc_libh3"]
    desc = {"tristate": "đầy đủ (encoder AVX-512 + Stage 2 AVX-512)", "tristate_avx2": "encoder AVX2 + Stage 2 AVX2",
            "tristate_s2_avx2": "encoder AVX-512 + Stage 2 AVX2", "tristate_enc_avx2": "encoder AVX2 + Stage 2 AVX-512",
            "tristate_simd_scalar": "encoder AVX-512 + Stage 2 vô hướng", "tristate_enc_scalarfma": "encoder vô hướng + Stage 2 AVX-512",
            "tristate_scalar": "encoder vô hướng + Stage 2 vô hướng", "tristate_enc_libh3": "encoder libh3 + Stage 2 AVX-512"}
    for wl in ("uniform", "boundary"):
        rows = []
        for m in order:
            q = e6[(e6.method == m) & (e6.workload == wl)]
            rows.append([desc[m]] + [f"{one(q[q.polygon == p], method=m):.2f}" for p in ("F10K", "F100K", "VNM", "USA")])
        L += [f"**{vr.WORKLOAD_LABEL[wl]}**", ""] + md_table(["biến thể", "F10K res 10", "F100K res 12", "VNM res 9", "USA res 6"], rows)

    L += ["## 5. Độ chính xác theo độ phân giải (E4; Juhász so với Tri-State)", ""]
    e4 = df[df.experiment == "e4"]
    rows = []
    for wl in ("uniform", "boundary"):
        for p in ("F10K",):
            for res in sorted(e4.res.unique()):
                j = e4[(e4.method == "juhasz") & (e4.polygon == p) & (e4.workload == wl) & (e4.res == res)]
                t = e4[(e4.method == "tristate") & (e4.polygon == p) & (e4.workload == wl) & (e4.res == res)]
                if len(j) and len(t):
                    rows.append([wl, p, res, f"{100 * float(j.fpr.iloc[0]):.2f}%", f"{100 * float(j.fnr.iloc[0]):.2f}%",
                                 f"{100 * float(t.fpr.iloc[0]):.2f}%", f"{100 * float(t.fnr.iloc[0]):.2f}%"])
    L += md_table(["workload", "đa giác", "res", "Juhász FPR", "Juhász FNR", "Tri-State FPR", "Tri-State FNR"], rows)

    L += ["## 6. Thông lượng theo số điểm (E2, F10K res 10, Mpts/s)", ""]
    e2 = df[df.experiment == "e2"]
    ns = sorted(e2.n_points.unique())
    rows = []
    for m in ("tristate", "juhasz", "geos", "rtree", "slab"):
        rows.append([m] + [f"{one(e2[(e2.n_points == n)], method=m):.2f}" if m != "slab" else f"{one(e2[(e2.n_points == n)], method='slab', simd='avx512'):.2f}" for n in ns])
    L += md_table(["phương pháp"] + [f"{int(n):,}" for n in ns], rows)
    (out / "summary_avx512.md").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("  ✓ summary_avx512.md")


def env_info(csv: Path) -> dict:
    """model / machine (DMI) / TSC / số luồng từ phase5_env.txt cạnh CSV (thiếu dòng nào thì để trống)."""
    info = {"model": "", "machine": "", "tsc": None, "threads": ""}
    env = csv.with_name("phase5_env.txt")
    if env.exists():
        for line in env.read_text(encoding="utf-8").splitlines():
            key, _, val = line.partition(":")
            if key.startswith("model name"):
                info["model"] = val.replace("(R)", "").split(" CPU @")[0].strip()
            elif key.startswith("machine (DMI)"):
                info["machine"] = val.strip()
            elif key.startswith("TSC"):
                info["tsc"] = float(val.split()[0])
            elif key.startswith("hardware_concurrency"):
                info["threads"] = val.strip()
    return info


def main() -> None:
    global HW
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--csv", required=True, type=Path)
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--dpi", type=int, default=200)
    ap.add_argument("--formats", default="png,svg")
    ap.add_argument("--hw", default=None, help="nhãn phần cứng (ghi đè phase5_env.txt)")
    args = ap.parse_args()
    df = vr.load(args.csv)
    info = env_info(args.csv)
    if args.hw:
        hw = args.hw
    else:
        inst = info["machine"].replace("Amazon EC2 ", "AWS ")
        hw = info["model"] + (f" ({inst}, {info['threads']} vCPU)" if inst else "") if info["model"] else "Intel Xeon"
    HW = f"{hw}, AVX-512, một luồng"
    g = df.canary_ghz.dropna()
    tsc = f"TSC {info['tsc']:.1f} GHz; " if info["tsc"] else ""
    vr.CLOCK_NOTE = f"Xung nhịp lõi ước lượng (canary) {g.median():.1f} GHz, khoảng {g.min():.1f}–{g.max():.1f}; {tsc}{HW}"
    args.out.mkdir(parents=True, exist_ok=True)
    for th, tex in (("light", False), ("dark", False), ("light", True)):
        print(f"[{th}{', họa tiết' if tex else ''}]")
        st = IsaStyle(th, tex, args.dpi, args.formats.split(","))
        fig8(df, st, args.out)
        fig9(df, st, args.out)
    summary(df, args.out)


if __name__ == "__main__":
    main()
