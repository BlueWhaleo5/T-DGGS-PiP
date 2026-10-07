"""Tổng hợp phép đo A/B hướng 2 (tools/opt2_probe) -> summary.md.

    python python/summarize_opt2_ab.py [docs/results/opt2_ab]

Các biến thể chạy xen kẽ theo lượt trên CÙNG một chỉ mục (đổi tại chỗ, bố cục bộ nhớ giữ nguyên). Thước đo chính là chu kỳ lõi mỗi điểm
(PMU, chỉ user space), không phụ thuộc xung nhịp đang dao động của laptop; ns chỉ để tham khảo. base = đúng engine đã đo ở §12.3
(query_head là lời gọi hàm thật, kernel Skip); base_aa = bản sao của base (đối chứng A/A).
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
KEYS = ["dataset", "res"]
VARIANTS = ["base_aa", "inline", "lean", "hybrid", "both"]
WL_LABEL = {"boundary": "bám biên (E3/E7)", "boundary_offset": "bám biên: chỉ điểm lệch", "uniform": "đều"}


def load(d: Path) -> tuple[pd.DataFrame, pd.DataFrame]:
    res = pd.read_csv(d / "results.csv")
    st = pd.read_csv(d / "stages.csv")
    bad = int(res[res.variant != "juhasz"].mismatch.sum())
    if bad:
        raise SystemExit(f"LỖI: {bad} điểm của Tri-State khác ground truth")
    return res, st


def main() -> None:
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "docs" / "results" / "opt2_ab"
    res, st = load(d)
    env = (d / "env.txt").read_text(encoding="utf-8") if (d / "env.txt").exists() else ""
    md = ["# A/B hướng 2: đường gọn tầng C (2a) và kernel quét lai (2b)", "",
          "Sinh bởi `python/summarize_opt2_ab.py` từ `results.csv` và `stages.csv` (`tools/opt2_probe`). Biến thể đo xen kẽ theo lượt trên",
          "cùng một chỉ mục (đổi tại chỗ), lượt tốt nhất của các lượt, 1M điểm (điểm lệch: ~0.8M), một luồng; mọi biến thể Tri-State = ground",
          "truth (0 điểm lệch). Thước đo chính: **chu kỳ lõi mỗi điểm** (PMU). × = chu kỳ của base ÷ chu kỳ của biến thể (> 1 là nhanh hơn).",
          "base = engine đã đo ở §12.3 (tầng C gọi `query_head` như một hàm thật, kernel quét Skip); base_aa = bản sao (đối chứng A/A);",
          "inline = `query_head` để trình biên dịch tự quyết; lean = 2a; hybrid = 2b; both = 2a + 2b.", "",
          "```", env.strip(), "```", ""]

    for wl in ["boundary", "boundary_offset", "uniform"]:
        q = res[res.workload == wl]
        cyc = q.pivot_table(index=KEYS, columns="variant", values="cycles_point", sort=False)
        ns = q.pivot_table(index=KEYS, columns="variant", values="ns_point", sort=False)
        err = q[q.variant == "juhasz"].set_index(KEYS).eval("mismatch / n_points")
        md += [f"## {WL_LABEL[wl]}", "",
               "| Đa giác | res | base (chu kỳ/điểm) | " + " | ".join(VARIANTS) + " | Tri ÷ Juh: base → both | both (ns/điểm) | Juhász sai |",
               "|---|---|---|" + "---|" * len(VARIANTS) + "---|---|---|"]
        for key, r in cyc.iterrows():
            cells = " | ".join(f"×{r.base / r[v]:.3f}" for v in VARIANTS)
            md.append(f"| {key[0]} | {key[1]} | {r.base:.0f} | {cells} | {r.juhasz / r.base:.2f} → {r.juhasz / r.both:.2f} |"
                      f" {ns.loc[key].both:.1f} | {100 * err[key]:.1f}% |")
        aa = (cyc.base / cyc.base_aa)
        md += ["", f"A/A (base ÷ base_aa, chu kỳ): {aa.min():.3f}–{aa.max():.3f}. Trung vị ×: "
               + ", ".join(f"{v} {(cyc.base / cyc[v]).median():.3f}" for v in VARIANTS[1:]) + ".", ""]

    # Theo tầng: C và D, base so với both (bám biên)
    s = st[st.workload == "boundary"]
    piv = s.pivot_table(index=KEYS + ["stage"], columns="variant", values="cycles_point", sort=False)
    ins = s.pivot_table(index=KEYS + ["stage"], columns="variant", values="instructions_point", sort=False)
    brm = s.pivot_table(index=KEYS + ["stage"], columns="variant", values="branch_misses_point", sort=False)
    md += ["## Theo tầng (bám biên): chu kỳ / lệnh / nhánh sai mỗi điểm, base → lean / hybrid / both", "",
           "| Đa giác | res | C: chu kỳ base → lean | C: lệnh base → lean | D: chu kỳ base → hybrid | D: nhánh sai base → hybrid | C+D: base → both |",
           "|---|---|---|---|---|---|---|"]
    for key in res[["dataset", "res"]].drop_duplicates().itertuples(index=False):
        k = (key.dataset, key.res)
        c, dd = piv.loc[k + ("head",)], piv.loc[k + ("scan",)]
        md.append(f"| {k[0]} | {k[1]} | {c.base:.0f} → {c.lean:.0f} | {ins.loc[k + ('head',)].base:.0f} → {ins.loc[k + ('head',)].lean:.0f} |"
                  f" {dd.base:.0f} → {dd.hybrid:.0f} | {brm.loc[k + ('scan',)].base:.2f} → {brm.loc[k + ('scan',)].hybrid:.2f} |"
                  f" {c.base + dd.base:.0f} → {c.both + dd.both:.0f} |")
    md.append("")
    (d / "summary.md").write_text("\n".join(md), encoding="utf-8", newline="\n")
    print(f"đã ghi {d / 'summary.md'}")


if __name__ == "__main__":
    main()
