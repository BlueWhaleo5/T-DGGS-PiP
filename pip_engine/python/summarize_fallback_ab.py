"""Tổng hợp phép đo A/B đường chính xác dự phòng (tools/fallback_probe) -> summary.md.

    python python/summarize_fallback_ab.py [docs/results/opt3_fallback]

Hai chế độ được đo XEN KẼ trong cùng tiến trình (expansion = như Pha 0–6, adaptive = orient2d_adaptive), nên tỉ số giữa chúng và tỉ số với
Juhász (đo cùng lượt) so được với nhau; giá trị tuyệt đối phụ thuộc xung nhịp của phiên (cột canary_ghz).
"""
from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]


def load(d: Path) -> pd.DataFrame:
    df = pd.read_csv(d / "results.csv")
    exact = df[df.method != "juhasz"]
    bad = int(exact.mismatch.sum())
    if bad:
        raise SystemExit(f"LỖI: {bad} điểm của phương pháp chính xác khác ground truth")
    return df


def wide(df: pd.DataFrame, group: str, workload: str) -> pd.DataFrame:
    """Một hàng / cấu hình: thông lượng mỗi phương pháp ở hai chế độ + Juhász."""
    q = df[(df.group == group) & (df.workload == workload)]
    keys = ["dataset", "n_vertices", "res"]
    out = q[keys].drop_duplicates().set_index(keys)
    for m in ("tristate", "slab", "rtree"):
        for mode in ("expansion", "adaptive"):
            s = q[(q.method == m) & (q.fallback == mode)].set_index(keys).throughput_mpts
            out[f"{m}_{mode}"] = s
    out["juhasz"] = q[q.method == "juhasz"].set_index(keys).throughput_mpts
    out["juhasz_err"] = q[q.method == "juhasz"].set_index(keys).eval("(fp + fn) / n_points")
    out["unsure_pp"] = q[(q.method == "tristate") & (q.fallback == "adaptive")].set_index(keys).unsure_per_point
    out["ghz"] = q.groupby(keys).canary_ghz.mean()
    return out.reset_index()


def fmt_table(w: pd.DataFrame, with_baselines: bool) -> str:
    head = "| Đa giác | res | không chắc/điểm | Tri-State trước → sau (Mpts/s) | × | ÷Juhász trước → sau |"
    sep = "|---|---|---|---|---|---|"
    if with_baselines:
        head += " slab × | R-tree × | Juhász sai |"
        sep += "---|---|---|"
    lines = [head, sep]
    for _, r in w.iterrows():
        t0, t1, j = r.tristate_expansion, r.tristate_adaptive, r.juhasz
        line = (f"| {r.dataset} | {int(r.res)} | {r.unsure_pp:.3f} | {t0:.2f} → {t1:.2f} | {t1 / t0:.2f} | "
                f"{t0 / j:.2f} → {t1 / j:.2f} |")
        if with_baselines:
            line += (f" {r.slab_adaptive / r.slab_expansion:.2f} | {r.rtree_adaptive / r.rtree_expansion:.2f} |"
                     f" {100 * r.juhasz_err:.1f}% |")
        lines.append(line)
    return "\n".join(lines)


def main() -> None:
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "docs" / "results" / "opt3_fallback"
    df = load(d)
    env = (d / "env.txt").read_text(encoding="utf-8") if (d / "env.txt").exists() else ""
    b = wide(df, "all", "boundary")
    u = wide(df, "all", "uniform")
    md = ["# A/B: đường chính xác dự phòng của Stage 2 (expansion → adaptive)", "",
          "Sinh bởi `python/summarize_fallback_ab.py` từ `results.csv` (`tools/fallback_probe`). Hai chế độ đo xen kẽ trong cùng tiến trình,",
          "lần nhanh nhất của 5 lượt, 1M điểm, một luồng; mọi phương pháp chính xác = ground truth ở cả hai chế độ (0 điểm lệch).", "",
          "```", env.strip(), "```", "",
          "## Khối lượng bám biên (E3 / E7: 10% đúng đỉnh, 10% nội suy trên cạnh, 80% lệch 1e-3…1e-9 độ)", "",
          fmt_table(b, True), "",
          "## Đối chứng: điểm đều (không có lane không chắc ⇒ phải không đổi)", "",
          fmt_table(u, False), ""]
    g = df[(df.workload == "boundary") & (df.group != "all") & (df.method != "juhasz")]
    if len(g):
        md += ["## Tri-State theo nhóm điểm bám biên", "",
               "| Đa giác | res | nhóm | không chắc/điểm | trước (ns/điểm) | sau (ns/điểm) | × |", "|---|---|---|---|---|---|---|"]
        for (ds, res, grp), q in g.groupby(["dataset", "res", "group"], sort=False):
            e = q[q.fallback == "expansion"].iloc[0]
            a = q[q.fallback == "adaptive"].iloc[0]
            md.append(f"| {ds} | {res} | {grp} | {a.unsure_per_point:.3f} | {e.ns_per_point:.1f} | {a.ns_per_point:.1f} | "
                      f"{e.ns_per_point / a.ns_per_point:.2f} |")
        md.append("")
    sp = b.tristate_adaptive / b.tristate_expansion
    su = u.tristate_adaptive / u.tristate_expansion
    md += ["## Tóm tắt", "",
           f"- Bám biên: Tri-State nhanh hơn ×{sp.min():.2f}–{sp.max():.2f} (trung vị ×{sp.median():.2f}); "
           f"÷Juhász {(b.tristate_expansion / b.juhasz).min():.2f}–{(b.tristate_expansion / b.juhasz).max():.2f} → "
           f"{(b.tristate_adaptive / b.juhasz).min():.2f}–{(b.tristate_adaptive / b.juhasz).max():.2f}.",
           f"- Slab ×{(b.slab_adaptive / b.slab_expansion).min():.2f}–{(b.slab_adaptive / b.slab_expansion).max():.2f}, "
           f"R-tree ×{(b.rtree_adaptive / b.rtree_expansion).min():.2f}–{(b.rtree_adaptive / b.rtree_expansion).max():.2f} "
           "(cùng lớp vị từ nên so sánh giữa các phương pháp chính xác vẫn công bằng).",
           f"- Điểm đều (đối chứng): Tri-State ×{su.min():.2f}–{su.max():.2f} (nhiễu đo; không có lane không chắc).",
           f"- canary {df.canary_ghz.min():.2f}–{df.canary_ghz.max():.2f} GHz."]
    (d / "summary.md").write_text("\n".join(md) + "\n", encoding="utf-8", newline="\n")
    print("\n".join(md))


if __name__ == "__main__":
    main()
