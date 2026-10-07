"""Tổng hợp phép đo phân rã chi phí theo tầng (tools/cost_breakdown) -> summary.md.

    python python/summarize_cost_breakdown.py [docs/results/opt2_profile]

Mọi giá trị là chi phí trên MỖI ĐIỂM của dãy (lượt nhanh nhất). ns đo bằng TSC nên phụ thuộc xung nhịp của phiên (cột canary_ghz);
chu kỳ, lệnh, nhánh đoán sai và trượt L1D đọc từ PMU (chỉ user space) nên không phụ thuộc xung nhịp. Ba thứ tự điểm: thuc (khối lượng
thật), nong (tập ô nhỏ, nằm trong cache, thứ tự ngẫu nhiên), xep (cùng tập nhưng xếp theo ô): thuc − nong ≈ chờ bộ nhớ, nong − xep ≈
dự đoán nhánh sai cùng phần còn lại, xep ≈ tính toán thuần.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
STAGES = ["enc", "probe", "table", "head", "scan"]
STAGE_LABEL = {"enc": "mã hóa", "probe": "A băm", "table": "B bảng", "head": "C đầu truy vấn", "scan": "D quét SoA"}
WORKLOADS = ["boundary", "boundary_offset", "boundary_degenerate", "uniform"]
WL_LABEL = {"boundary": "bám biên (E3/E7)", "boundary_offset": "bám biên: chỉ điểm lệch", "boundary_degenerate": "bám biên: chỉ điểm suy biến",
            "uniform": "đều"}
ORDERS = ["thuc", "nong", "xep"]


def load(d: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    res = pd.read_csv(d / "results.csv")
    st = pd.read_csv(d / "stages.csv")
    bad = int(res[res.method == "tristate"].mismatch.sum())
    if bad:
        raise SystemExit(f"LỖI: {bad} điểm của Tri-State khác ground truth")
    return res, st


def stage_table(st: pd.DataFrame, col: str) -> pd.DataFrame:
    """index = (dataset, res, workload, order, method), cột = tầng."""
    return st.pivot_table(index=["dataset", "res", "workload", "order", "method"], columns="stage", values=col, sort=False).reindex(
        columns=STAGES)


def main() -> None:
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "docs" / "results" / "opt2_profile"
    res, st = load(d)
    env = (d / "env.txt").read_text(encoding="utf-8") if (d / "env.txt").exists() else ""
    ns = stage_table(st, "ns_point").fillna(0.0)
    cyc = stage_table(st, "cycles_point").fillna(0.0)
    ins = stage_table(st, "instructions_point").fillna(0.0)
    brm = stage_table(st, "branch_misses_point").fillna(0.0)
    l1m = stage_table(st, "l1d_misses_point").fillna(0.0)
    r = res.set_index(["dataset", "res", "workload", "order", "method"])
    configs = list(dict.fromkeys(zip(res.dataset, res.res)))

    md = ["# Phân rã chi phí mỗi điểm theo tầng: Tri-State so với Juhász", "",
          "Sinh bởi `python/summarize_cost_breakdown.py` từ `results.csv` và `stages.csv` (`tools/cost_breakdown`). Một luồng, lượt nhanh nhất",
          "của các lượt; Tri-State = cấu hình mặc định (bố cục Fast, lưới con G = 4 / E = 64, Stage 1 Auto, pipeline Staged), 0 điểm lệch",
          "ground truth ở mọi dãy. Tầng: mã hóa (encoder H3 vector hóa, chung cho cả hai phương pháp); A = băm + prefetch bảng khối; B = tra",
          "bảng khối (Juhász: tra bảng băm); C = đầu truy vấn ô biên (hộp, Stage 1, lưới con, Stage 2 cho ô ≤ 2 cạnh); D = quét SoA (ô",
          "nhiều cạnh). Giá trị trên **mỗi điểm của dãy** (không phải mỗi điểm vào tầng đó).", "",
          "```", env.strip(), "```", ""]

    # 1. Tổng quan: thứ tự thật
    md += ["## 1. Tổng quan (thứ tự thật, ns/điểm)", "",
           "| Đa giác | res | khối lượng | Tri-State | mã hóa | A | B | C | D | Juhász | mã hóa | bảng băm | Tri ÷ Juh (thông lượng) | Juhász sai |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for ds, rs in configs:
        for wl in WORKLOADS:
            kt, kj = (ds, rs, wl, "thuc", "tristate"), (ds, rs, wl, "thuc", "juhasz")
            if kt not in ns.index:
                continue
            t, j = ns.loc[kt], ns.loc[kj]
            tt, tj = r.loc[kt].ns_point, r.loc[kj].ns_point
            err = r.loc[kj].mismatch / r.loc[kj].n_points
            md.append(f"| {ds} | {rs} | {WL_LABEL[wl]} | **{tt:.1f}** | {t['enc']:.1f} | {t['probe']:.1f} | {t['table']:.1f} | {t['head']:.1f} | {t['scan']:.1f} |"
                      f" **{tj:.1f}** | {j['enc']:.1f} | {j['table']:.1f} | {tj / tt:.2f} | {100 * err:.1f}% |")
    md += ["", "Tổng của Tri-State / Juhász là thời gian của cả lần gọi có đo tầng; tổng các tầng nhỏ hơn một chút (phần đếm ngoài tầng).",
           "Chi phí của chính phép đo (so với lần chạy không đo cùng lượt):", ""]
    oh = res.assign(oh=res.ns_point / res.ns_point_unprofiled)
    md.append(f"- Tri-State: × {oh[oh.method == 'tristate'].oh.median():.3f} (trung vị), {oh[oh.method == 'tristate'].oh.min():.3f}–"
              f"{oh[oh.method == 'tristate'].oh.max():.3f}; Juhász: × {oh[oh.method == 'juhasz'].oh.median():.3f} (trung vị).")
    ghz = res[res.order == "thuc"].groupby(["dataset", "res"]).agg(eff=("ghz_effective", "median"), can=("canary_ghz", "first"))
    md.append("- Xung nhịp lõi hiệu dụng (chu kỳ PMU ÷ thời gian) theo cấu hình: "
              + "; ".join(f"{a} res {b}: {x.eff:.2f} GHz (canary {x.can:.2f})" for (a, b), x in ghz.iterrows()) + ".")
    md.append("")

    # 2. Ba thứ tự điểm: bộ nhớ / nhánh / tính toán, tầng B và C (và bảng băm Juhász)
    md += ["## 2. Bộ nhớ, nhánh hay tính toán? (chu kỳ/điểm theo thứ tự điểm)", "",
           "Chu kỳ lõi (PMU) mỗi điểm của dãy. bộ nhớ ≈ thuc − nong; nhánh ≈ nong − xep; tính toán ≈ xep.", "",
           "| Đa giác | res | khối lượng | tầng | thuc | nong | xep | bộ nhớ | nhánh | tính toán | IPC (thuc) | nhánh sai/điểm (thuc) | trượt L1D/điểm (thuc) |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for ds, rs in configs:
        for wl in WORKLOADS:
            for meth, stage in [("tristate", "enc"), ("tristate", "table"), ("tristate", "head"), ("tristate", "scan"), ("juhasz", "table")]:
                keys = [(ds, rs, wl, o, meth) for o in ORDERS]
                if keys[0] not in cyc.index:
                    continue
                c = [cyc.loc[k][stage] for k in keys]
                if meth == "tristate" and stage == "scan" and c[0] < 1.0:
                    continue
                if wl == "uniform" and stage in ("head", "scan"):
                    continue
                i0 = ins.loc[keys[0]][stage]
                name = ("Juhász bảng băm" if meth == "juhasz" else STAGE_LABEL[stage])
                md.append(f"| {ds} | {rs} | {WL_LABEL[wl]} | {name} | {c[0]:.0f} | {c[1]:.0f} | {c[2]:.0f} | {c[0] - c[1]:.0f} | {c[1] - c[2]:.0f} |"
                          f" {c[2]:.0f} | {i0 / c[0] if c[0] else 0:.2f} | {brm.loc[keys[0]][stage]:.2f} | {l1m.loc[keys[0]][stage]:.2f} |")
    md.append("")

    # 3. Theo mỗi điểm vào tầng: C và D
    md += ["## 3. Chi phí trên mỗi điểm VÀO tầng C / D (thứ tự thật)", "",
           "| Đa giác | res | khối lượng | vào C | C: ns | C: chu kỳ | C: lệnh | vào D | khe/lần quét | D: ns | D: chu kỳ | D: lệnh |",
           "|---|---|---|---|---|---|---|---|---|---|---|---|"]
    for ds, rs in configs:
        for wl in WORKLOADS:
            k = (ds, rs, wl, "thuc", "tristate")
            if k not in ns.index or wl == "uniform":
                continue
            fb, fe = r.loc[k].frac_boundary, r.loc[k].frac_ext
            cpart = (f"{ns.loc[k]['head'] / fb:.1f} | {cyc.loc[k]['head'] / fb:.0f} | {ins.loc[k]['head'] / fb:.0f}" if fb > 0 else "– | – | –")
            dpart = (f"{r.loc[k].slots_per_ext:.1f} | {ns.loc[k]['scan'] / fe:.1f} | {cyc.loc[k]['scan'] / fe:.0f} | {ins.loc[k]['scan'] / fe:.0f}"
                     if fe > 0 else "– | – | – | –")
            md.append(f"| {ds} | {rs} | {WL_LABEL[wl]} | {100 * fb:.0f}% | {cpart} | {100 * fe:.1f}% | {dpart} |")
    md.append("")

    # 4. Bộ nhớ chỉ mục
    mem = res[(res.order == "thuc") & (res.workload == "boundary") & (res.method == "tristate")]
    md += ["## 4. Kích thước cấu trúc (MB)", "", "| Đa giác | res | ô biên | có lưới con | bản ghi | SoA | bảng khối | Tri-State tổng | Juhász |",
           "|---|---|---|---|---|---|---|---|---|"]
    for _, x in mem.iterrows():
        md.append(f"| {x.dataset} | {x.res} | {x.boundary_cells} | {x.sub_cells} | {x.rec_bytes / 1e6:.2f} | {x.soa_bytes / 1e6:.2f} |"
                  f" {x.block_table_bytes / 1e6:.2f} | {x.index_bytes / 1e6:.2f} | {x.juhasz_bytes / 1e6:.2f} |")
    md.append("")
    (d / "summary.md").write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"đã ghi {d / 'summary.md'}")


if __name__ == "__main__":
    main()
