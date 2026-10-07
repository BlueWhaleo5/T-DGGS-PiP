"""Tổng hợp phép đo A/B lưới con (tools/subgrid_probe) -> summary.md.

    python python/summarize_subgrid_ab.py [docs/results/opt1_subgrid]

Các biến thể được đo xen kẽ theo lượt trong cùng tiến trình (off = như bài báo / Pha 6; gG_eE = lưới con G×G cho ô có > E cạnh), nên
tỉ số giữa chúng và với Juhász (đo cùng lượt) so được với nhau; giá trị tuyệt đối phụ thuộc xung nhịp của phiên (cột canary_ghz).
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
KEYS = ["dataset", "n_vertices", "res"]


def load(d: Path) -> pd.DataFrame:
    df = pd.read_csv(d / "results.csv")
    bad = int(df[df.variant != "juhasz"].mismatch.sum())
    if bad:
        raise SystemExit(f"LỖI: {bad} điểm của Tri-State khác ground truth")
    return df


def pivot(df: pd.DataFrame, workload: str, col: str) -> pd.DataFrame:
    q = df[df.workload == workload]
    return q.pivot_table(index=KEYS, columns="variant", values=col, sort=False)


def main() -> None:
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "docs" / "results" / "opt1_subgrid"
    df = load(d)
    env = (d / "env.txt").read_text(encoding="utf-8") if (d / "env.txt").exists() else ""
    variants = [v for v in df.variant.unique() if v not in ("off", "off_aa", "juhasz")]
    tb = pivot(df, "boundary", "throughput_mpts")
    tu = pivot(df, "uniform", "throughput_mpts")
    mem = pivot(df[df.variant != "juhasz"], "boundary", "index_bytes")
    jerr = df[(df.variant == "juhasz") & (df.workload == "boundary")].set_index(KEYS).eval("(fp + fn) / n_points")
    cells = df[(df.workload == "boundary") & (df.variant != "juhasz")].pivot_table(index=KEYS, columns="variant", values="sub_cells", sort=False)
    ncell = df[(df.workload == "boundary") & (df.variant == "off")].set_index(KEYS).boundary_cells

    md = ["# A/B: lưới con của ô biên nhiều cạnh (off → gG_eE)", "",
          "Sinh bởi `python/summarize_subgrid_ab.py` từ `results.csv` (`tools/subgrid_probe`). Biến thể đo xen kẽ theo lượt trong cùng",
          "tiến trình, lần nhanh nhất của các lượt, 1M điểm, một luồng; mọi biến thể Tri-State = ground truth (0 điểm lệch).",
          "`off_aa` là bản sao của `off` (đối chứng A/A): tỉ số off_aa ÷ off cho biết dải nhiễu đo của chính phiên này.", "",
          "```", env.strip(), "```", ""]

    md += ["## Thông lượng Tri-State, khối lượng bám biên (Mpts/s; × = so với off)", "",
           "| Đa giác | res | off | " + " | ".join(variants) + " | Juhász | ÷Juhász off → tốt nhất | Juhász sai |",
           "|---|---|---|" + "---|" * len(variants) + "---|---|---|"]
    for key, r in tb.iterrows():
        best = max(variants, key=lambda v: r[v])
        cellsv = " | ".join(f"{r[v]:.2f} (×{r[v] / r.off:.2f})" for v in variants)
        md.append(f"| {key[0]} | {key[2]} | {r.off:.2f} | {cellsv} | {r.juhasz:.2f} | {r.off / r.juhasz:.2f} → {r[best] / r.juhasz:.2f} ({best}) |"
                  f" {100 * jerr[key]:.1f}% |")
    md += ["", "## Đối chứng: điểm đều (× so với off)", "",
           "| Đa giác | res | off (Mpts/s) | " + " | ".join(variants) + " | ÷Juhász off |", "|---|---|---|" + "---|" * len(variants) + "---|"]
    for key, r in tu.iterrows():
        md.append(f"| {key[0]} | {key[2]} | {r.off:.2f} | " + " | ".join(f"×{r[v] / r.off:.2f}" for v in variants) + f" | {r.off / r.juhasz:.2f} |")
    md += ["", "## Bộ nhớ chỉ mục Tri-State (MB; × so với off) và tỉ lệ ô biên có lưới con", "",
           "| Đa giác | res | ô biên | off | " + " | ".join(variants) + " |", "|---|---|---|---|" + "---|" * len(variants)]
    for key, r in mem.iterrows():
        md.append(f"| {key[0]} | {key[2]} | {int(ncell[key])} | {r.off / 1e6:.2f} | "
                  + " | ".join(f"{r[v] / 1e6:.2f} (×{r[v] / r.off:.2f}; {100 * cells.loc[key, v] / ncell[key]:.0f}% ô)" for v in variants) + " |")

    aa_b, aa_u = tb.off_aa / tb.off, tu.off_aa / tu.off
    md += ["", "## Tóm tắt", "",
           f"- **Nhiễu đo (A/A, off_aa ÷ off)**: bám biên ×{aa_b.min():.2f}–{aa_b.max():.2f}, điểm đều ×{aa_u.min():.2f}–{aa_u.max():.2f}. "
           "Chênh lệch nằm trong dải này không có ý nghĩa."]
    for v in variants:
        sb, su, sm = tb[v] / tb.off, tu[v] / tu.off, mem[v] / mem.off
        md.append(f"- **{v}**: bám biên ×{sb.min():.2f}–{sb.max():.2f} (trung vị ×{sb.median():.2f}); điểm đều ×{su.min():.2f}–{su.max():.2f}; "
                  f"bộ nhớ ×{sm.min():.2f}–{sm.max():.2f} (trung vị ×{sm.median():.2f}).")
    md.append(f"- canary {df.canary_ghz.min():.2f}–{df.canary_ghz.max():.2f} GHz.")
    (d / "summary.md").write_text("\n".join(md) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
