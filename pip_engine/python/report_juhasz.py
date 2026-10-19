"""Phần «theo thước đo của Juhász» của benchmark chuẩn (§15): Bảng 4 và Hình 6–8, tương ứng Fig. 3–5 của bài demo của Juhász
(SIGSPATIAL '26, docs/Accelerating Point-in-Polygon Predicates via Algebraic.pdf). Gọi từ report_benchmark.py.

Đầu vào trong <dir>: results_juhasz.csv (tools/juhasz_bench) và juhasz_map_*.csv (dữ liệu bản đồ). Mỗi hàng của CSV là một
(kịch bản, đa giác, res, số điểm, phương pháp, số luồng) với thời gian từng pha đo RIÊNG:
    encode_s  mã hóa điểm → cell id      (GEOS: 0, không có pha này)
    cover_s   phủ ô đa giác / dựng chỉ mục (Juhász: polygonToCells libh3 + bảng băm; Tri-State: TriStateIndex::build; GEOS: prepare)
    join_s    join với điểm đã mã hóa      (GEOS: PreparedIntersects từng điểm)
    fused_s   đường một lệnh contains_batch (nhận lon/lat thô; Tri-State: lưới thô §17 loại điểm ở xa trước khi mã hóa ở res mịn)
Ở hàng nhiều luồng, cover_s của Tri-State là bộ dựng song song (§18); Juhász / GEOS không có bộ dựng song song nên giữ số một luồng.
Các chỉ số của bài suy ra như sau:
    total latency (on-the-fly)  = encode + cover + join   (tách pha, như bài)
    on-the-fly một lệnh         = cover + fused           (Tri-State, Juhász; GEOS: prepare + join) — cách một người dùng gọi engine
    pre-indexed Level 1         = cover + join        (điểm đã mã hóa sẵn)
    pre-indexed Level 2         = join                (cả điểm lẫn phần phủ đã có sẵn; GEOS: hình học đã prepare sẵn)
    encode rate                 = số điểm ÷ encode_s
    vector matched              = số điểm thật sự trong đa giác (ground truth chính xác; GEOS trùng)
    DGGS matched / missed / extra = số điểm phương pháp trả lời «trong» / FN / FP
    join speedup (cách của bài) = thời gian cả truy vấn vector (GEOS: prepare + join) ÷ pha join của phương pháp DGGS
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Polygon as MplPolygon
from matplotlib.ticker import FuncFormatter, LogLocator, NullLocator

import visualize_results as vr
import visualize_rerun as vrr

METHODS = ["tristate", "juhasz", "juhasz_tuned", "juhasz_h3", "geos"]
FIG6_METHODS = ["tristate", "juhasz", "juhasz_h3", "geos"]  # Hình 6 như Fig. 3 của bài; Juhász tối ưu chỉ khác pha join (rất nhỏ ở đây)
NAME = {"tristate": "Tri-State", "juhasz": "Juhász", "juhasz_tuned": "Juhász · bảng tối ưu", "juhasz_h3": "Juhász · encoder libh3", "geos": "GEOS (vector)"}
# Pha theo thứ tự pipeline: slot 3 / 6 / 7 của bảng màu chung (không trùng màu của phương pháp; đã chạy validate_palette.js cả hai nền)
PHASE_SLOT = {"encode": 3, "cover": 6, "join": 7}
PHASE_NAME = {"encode": "mã hóa điểm", "cover": "phủ ô đa giác / dựng chỉ mục", "join": "join"}


def load(d: Path) -> pd.DataFrame:
    p = d / "results_juhasz.csv"
    if not p.exists():
        return pd.DataFrame()
    df = pd.read_csv(p)
    df["note"] = df["note"].fillna("")
    df["encode_s"] = df.encode_s.fillna(0.0)
    df["onfly"] = df.encode_s + df.cover_s + df.join_s
    df["onfly1"] = np.where(df.fused_s.notna(), df.cover_s + df.fused_s, df.onfly)
    df["l1"] = df.cover_s + df.join_s
    df["l2"] = df.join_s
    df["enc_rate"] = np.where(df.method == "geos", np.nan, df.n_points / df.encode_s.replace(0, np.nan) / 1e6)
    key = ["scenario", "polygon", "res", "n_points", "threads"]
    g = df[df.method == "geos"].set_index(key)
    vec = (g.cover_s + g.join_s).rename("vec_lat")
    gj = g.join_s.rename("geos_join")
    df = df.join(vec, on=key).join(gj, on=key)
    df["speedup_paper"] = df.vec_lat / df.join_s          # định nghĩa của bài: cả truy vấn vector ÷ pha join DGGS
    df["speedup_onfly"] = df.vec_lat / df.onfly           # đầu–cuối, on-the-fly tách pha
    df["speedup_onfly1"] = df.vec_lat / df.onfly1         # đầu–cuối, on-the-fly một lệnh
    df["speedup_l2"] = df.geos_join / df.join_s           # Level 2 công bằng: GEOS cũng đã prepare sẵn
    return df


def configs(df: pd.DataFrame) -> list[tuple]:
    """Các cấu hình đưa vào Bảng 4: mọi res của «urban»; «global» ở số điểm lớn nhất."""
    out = []
    u = df[df.scenario == "urban"]
    for (p, r, n), _ in u.groupby(["polygon", "res", "n_points"]):
        out.append(("urban", p, int(r), int(n)))
    g = df[df.scenario == "global"]
    if len(g):
        nmax = int(g.n_points.max())
        for (p, r), _ in g[g.n_points == nmax].groupby(["polygon", "res"], sort=False):
            out.append(("global", p, int(r), nmax))
    return out


def cfg_label(c: tuple) -> str:
    s, p, r, n = c
    where = "London (vùng đô thị)" if p == "LON_URBAN" else {"BRA": "Brazil", "ZAF": "Nam Phi"}.get(p, p)
    pts = f"{n / 1e6:g}M" if n >= 1e6 else f"{n / 1e3:g}k"
    return f"{where} · res {r} · {pts} điểm {'cụm đô thị' if s == 'urban' else 'Fibonacci toàn cầu'}"


def sec(v: float) -> str:
    if not (v == v):
        return "—"
    if v >= 10:
        return f"{v:.1f} s"
    if v >= 1:
        return f"{v:.2f} s"
    if v >= 0.01:
        return f"{v * 1e3:.0f} ms"
    return f"{v * 1e3:.2f} ms"


def times(v: float) -> str:
    if not (v == v):
        return "—"
    return f"×{v:.0f}" if v >= 100 else (f"×{v:.1f}" if v >= 10 else f"×{v:.2f}")


def row(df, c, m, threads=1):
    s, p, r, n = c
    q = df[(df.scenario == s) & (df.polygon == p) & (df.res == r) & (df.n_points == n) & (df.method == m) & (df.threads == threads)]
    return q.iloc[0] if len(q) else None


# ------------------------------------------------------------------------------------------------------------ README
def readme_section(df: pd.DataFrame) -> list[str]:
    if df.empty:
        return []
    hw = int(df.threads.max())
    cs = configs(df)
    L = ["## Bảng 4 — Theo thước đo của Juhász (Fig. 3–5 của bài demo)", "",
         "Bài demo của Juhász (SIGSPATIAL '26) đo pipeline DGGS bằng các chỉ số **total latency, encode rate, vector matched, DGGS matched "
         "(missed / extra), join speedup** và ba kịch bản: **on-the-fly** (mã hóa điểm + phủ ô đa giác + join), **pre-indexed Level 1** "
         "(điểm đã mã hóa sẵn) và **Level 2** (điểm lẫn phần phủ đã có sẵn, chỉ còn join). Phần này đo đúng các chỉ số đó cho ba phương pháp, "
         "trên dữ liệu gần với bài nhất có trong Natural Earth:",
         "- **urban** (như Fig. 3–4): vùng đô thị London (`ne_10m_urban_areas`) và điểm hỗn hợp Gaussian 5 cụm, H3 res 9 và 10;",
         "- **global** (như Fig. 5): Brazil và Nam Phi với lưới Fibonacci toàn cầu 100k / 1M / 5M điểm, res thô và mịn (≈30K và ≈220K ô phủ).",
         "",
         "Mỗi pha đo riêng (lượt nhanh nhất của nhiều lượt xoay vòng). Phủ ô của Juhász là `polygonToCells` của libh3, đúng hàm mà phía H3 "
         "trong dashboard của bài gọi, cộng bước dựng bảng băm. Tập ô này **trùng tuyệt đối** với tập «tâm ô trong đa giác» của Tri-State "
         "(lệch 0 ô ở mọi cấu hình). «Juhász · encoder libh3» là cùng phương pháp nhưng mã hóa điểm bằng `latLngToCell` của libh3 như bài; "
         "«Juhász» dùng encoder vector của dự án, giống Tri-State"
         + ("; «Juhász · bảng tối ưu» (§22) dùng cùng phủ và cùng encoder nhưng bảng của bước join chỉ lưu khóa và tra theo lô có prefetch "
            "(cùng kết quả)" if (df.method == "juhasz_tuned").any() else "")
         + ". Phía vector là GEOS PreparedGeometry gọi thẳng từ C++, không phải DuckDB `ST_Intersects`. Bảng ở 1 luồng." + flag_text(df), ""]
    # ---- 4a: telemetry
    L += ["**Bảng 4a — Các chỉ số trên bảng telemetry của bài** (Fig. 3 và 5)", "",
          "| Kịch bản | Phương pháp | Total latency (on-the-fly, tách pha) | On-the-fly một lệnh | Encode rate | Vector matched | DGGS matched | Missed / Extra | Join speedup (cách bài) | So với GEOS, đầu–cuối (tách pha / một lệnh) |",
          "|---|---|---|---|---|---|---|---|---|---|"]
    for c in cs:
        for m in METHODS:
            r = row(df, c, m)
            if r is None:
                continue
            name = f"**{NAME[m]}**" if m == "tristate" else NAME[m]
            one = sec(r.onfly1) if r.fused_s == r.fused_s or m == "geos" else "—"
            if m == "geos":
                L.append(f"| {cfg_label(c)} | {name} | {sec(r.onfly)} | {one} | — | {int(r.vector_matched):,} | {int(r.matched):,} (exact) | "
                         f"{int(r.missed):,} / {int(r.extra):,} | mốc | mốc |")
            else:
                vs = times(r.speedup_onfly) + (f" / {times(r.speedup_onfly1)}" if r.fused_s == r.fused_s else "")
                L.append(f"| {cfg_label(c)} | {name} | {sec(r.onfly)} | {one} | {r.enc_rate:.1f}M ops/s | {int(r.vector_matched):,} | {int(r.matched):,} | "
                         f"{int(r.missed):,} / {int(r.extra):,} | {times(r.speedup_paper)} | {vs} |")
    L += ["", "«Join speedup (cách bài)» = thời gian cả truy vấn vector (GEOS: prepare + join) ÷ chỉ pha join của phương pháp DGGS — đúng cách "
          "bài tính 566× (8.7 s ÷ 0.015 s), tức **không** tính mã hóa điểm và phủ ô. Có hai cách tính on-the-fly, cả hai đều không có gì dựng "
          "sẵn: **tách pha** = mã hóa mọi điểm + phủ ô + join, như pipeline của bài; **một lệnh** = phủ ô / dựng + một lệnh `contains_batch` "
          "nhận lon/lat thô — cách người dùng gọi engine. Với Tri-State, lệnh này dùng lưới thô (§17) loại điểm ở xa đa giác trước khi mã hóa ở "
          "res mịn, nên rẻ hơn hẳn khi phần lớn điểm nằm ngoài (kịch bản toàn cầu); với Juhász nó chỉ gộp mã hóa và tra băm (≈ tách pha). "
          "GEOS: prepare + join ở cả hai cách. «So với GEOS» = thời gian GEOS ÷ thời gian phương pháp; nhỏ hơn 1 nghĩa là chậm hơn GEOS.", ""]
    # ---- 4b: phân rã pha + kịch bản
    L += ["**Bảng 4b — Phân rã theo pha và ba kịch bản** (thanh pipeline breakdown của Fig. 3; Level 2 là Fig. 5)", "",
          f"| Kịch bản | Phương pháp | Mã hóa điểm | Phủ ô / dựng | Join | On-the-fly | On-the-fly một lệnh | Level 1 | Level 2 | "
          f"On-the-fly một lệnh, {hw} luồng | Level 2, {hw} luồng |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for c in cs:
        for m in ("tristate", "juhasz", "juhasz_tuned", "geos"):
            r, rm = row(df, c, m), row(df, c, m, hw)
            if r is None:
                continue
            cover = sec(r.cover_s)
            if m == "tristate" and r.cover_delta_s == r.cover_delta_s:
                cover += f" (δ tính sẵn; ước lượng cũ {sec(r.cover_delta_s)})"
            if m == "tristate" and rm is not None and rm.cover_s < r.cover_s * 0.97:  # lượt từ sau §19 có bộ dựng song song ở hàng nhiều luồng
                cover += f" ({sec(rm.cover_s)} với {hw} luồng)"
            if m.startswith("juhasz") and r.cover_polyfill_s == r.cover_polyfill_s:
                cover += f" (polygonToCells {sec(r.cover_polyfill_s)})"
            name = f"**{NAME[m]}**" if m == "tristate" else NAME[m]
            enc = "—" if m == "geos" else sec(r.encode_s)
            L.append(f"| {cfg_label(c)} | {name} | {enc} | {cover} | {sec(r.join_s)} | {sec(r.onfly)} | {sec(r.onfly1)} | {sec(r.l1)} | {sec(r.l2)} | "
                     f"{sec(rm.onfly1) if rm is not None else '—'} | {sec(rm.l2) if rm is not None else '—'} |")
    L += ["", "GEOS không có pha mã hóa; ở Level 2 hình học của GEOS cũng coi như đã prepare sẵn (chỉ còn join), cho công bằng với phần phủ ô "
          f"đã dựng sẵn của hai phương pháp DGGS. Cột {hw} luồng: mã hóa / join chạy song song ở mọi phương pháp; phủ ô của Tri-State dùng bộ "
          "dựng song song (§18), còn `polygonToCells` của libh3 và prepare của GEOS không có bản song song nên giữ thời gian một luồng. Từ §19 bộ dựng Tri-State dùng hộp cung chính xác của từng ô thay cho δ(res) ước lượng "
          "bằng lấy mẫu, nên không còn chi phí δ (lượt §15–§18 trong history.zip có thêm số «ước lượng cũ» = thời gian chạy riêng "
          "`estimate_delta_deg(res)`, không nằm trong cột phủ ô / dựng).", ""]
    L += findings(df)
    return L


def flag_text(df: pd.DataFrame) -> str:
    key = ["scenario", "polygon", "res", "n_points"]
    cfg = df.groupby(key).note.apply(lambda s: (s != "").any())
    if not cfg.any():
        return ""
    names = ", ".join(cfg_label(c) for c, f in cfg.items() if f)
    return (f" {int(cfg.sum())}/{len(cfg)} cấu hình có canary đầu và cuối phép đo lệch > 15% ({names}): giữa hai lần đo canary có phần "
            "12 luồng làm laptop hạ xung, như ở Bảng 3; các phương pháp vẫn đo xoay vòng trong cùng điều kiện nên tỉ số giữa chúng vẫn dùng được.")


def findings(df: pd.DataFrame) -> list[str]:
    """Các ý chính, sinh từ số đo (không viết sẵn)."""
    L = ["**Đọc Bảng 4:**", ""]
    one = df[df.threads == 1]
    tri, juh, juh3, geos = (one[one.method == m] for m in ("tristate", "juhasz", "juhasz_h3", "geos"))
    # 1. độ chính xác kiểu Fig. 4
    u = juh[juh.scenario == "urban"].sort_values("res")
    if len(u):
        r0 = u.iloc[0]
        diff = int(r0.matched) - int(r0.vector_matched)
        L.append(f"1. **Matched / missed / extra (Fig. 4).** London res {int(r0.res)}: Juhász báo {int(r0.matched):,} điểm trong so với "
                 f"{int(r0.vector_matched):,} điểm thật (lệch {diff:+,}), nhưng tập điểm sai khác {int(r0.missed):,} missed + {int(r0.extra):,} extra. "
                 "Hai lỗi bù trừ nên con số tổng gần khớp, đúng như bài nhận xét ở Fig. 4. "
                 f"Tri-State: missed = extra = {int(tri.missed.sum() + tri.extra.sum())} ở mọi cấu hình (kiểm exact trong ô biên).")
    key = ["scenario", "polygon", "res", "n_points"]
    # 2. encode rate
    if len(juh3) and len(juh):
        ratio = juh.set_index(key).enc_rate / juh3.set_index(key).enc_rate
        L.append(f"2. **Encode rate.** `latLngToCell` của libh3 đạt {juh3.enc_rate.min():.1f}–{juh3.enc_rate.max():.1f}M ops/s một luồng "
                 f"(bài báo 1.1M ops/s cho H3); encoder vector của dự án {juh.enc_rate.min():.0f}–{juh.enc_rate.max():.0f}M ops/s, "
                 f"nhanh hơn ×{ratio.min():.0f}–{ratio.max():.0f}.")
    # 3. on-the-fly: phủ ô chi phối
    big = juh.sort_values("cover_s").iloc[-1] if len(juh) else None
    if big is not None:
        t_big = tri[(tri.polygon == big.polygon) & (tri.res == big.res) & (tri.n_points == big.n_points)].iloc[0]
        share = (big.cover_s / big.onfly) * 100
        L.append(f"3. **On-the-fly: phủ ô chi phối.** Phủ ô chiếm tới {share:.0f}% total latency của Juhász "
                 f"({cfg_label((big.scenario, big.polygon, int(big.res), int(big.n_points)))}: polygonToCells {sec(big.cover_polyfill_s)}). "
                 f"Bộ dựng Tri-State cho cùng đa giác mất {sec(t_big.cover_s)}"
                 + (f" (δ đã tính sẵn từ §16; ước lượng lúc chạy từng tốn thêm {sec(t_big.cover_delta_s)}). " if t_big.cover_delta_s == t_big.cover_delta_s
                    else " (hộp cung chính xác của từng ô, §19; không còn bước ước lượng δ). ")
                 +
                 f"GEOS chỉ cần prepare {sec(geos.cover_s.min())}–{sec(geos.cover_s.max())}, nên với một truy vấn đơn lẻ (on-the-fly, tách pha như "
                 f"bài) GEOS nhanh hơn Tri-State ở {int((tri.speedup_onfly < 1).sum())}/{len(tri)} cấu hình và nhanh hơn Juhász ở "
                 f"{int((juh.speedup_onfly < 1).sum())}/{len(juh)} cấu hình: ở kịch bản toàn cầu GEOS loại phần lớn điểm bằng hộp bao, còn pipeline "
                 "tách pha bắt DGGS mã hóa mọi điểm ở res mịn." + onecall_text(df) + win_text(tri, juh))
    # 4. join speedup kiểu bài vs công bằng
    if len(tri):
        L.append(f"4. **Join speedup.** Tính như bài (truy vấn vector ÷ pha join): Tri-State {times(tri.speedup_paper.min())}–{times(tri.speedup_paper.max())}, "
                 f"Juhász {times(juh.speedup_paper.min())}–{times(juh.speedup_paper.max())}. So hai bên cùng đã dựng sẵn (Level 2, GEOS đã prepare): "
                 f"Tri-State {times(tri.speedup_l2.min())}–{times(tri.speedup_l2.max())}, Juhász {times(juh.speedup_l2.min())}–{times(juh.speedup_l2.max())}. "
                 + geos_vs_duckdb(geos))
    # 5. Level 2: Tri-State so với Juhász (bảng như bài, và bảng tối ưu nếu lượt đo có)
    if len(tri):
        k4 = ["scenario", "polygon", "res", "n_points"]
        tj = tri.set_index(k4).join_s

        def says(m2):
            return "join của Tri-State nhanh hơn" if m2.median() > 1.05 else ("join của Juhász nhanh hơn" if m2.median() < 0.95 else "hai bên ngang nhau")
        m2 = juh.set_index(k4).join_s / tj
        s = (f"5. **Level 2 (chỉ còn join):** thời gian join của Juhász như bài ÷ Tri-State = ×{m2.min():.2f}–{m2.max():.2f} (trung vị ×{m2.median():.2f}): "
             f"{says(m2)}. Join của Juhász như bài là tra bảng băm từng điểm (không prefetch); join của Tri-State đi qua pipeline lô có prefetch "
             "và còn kiểm exact các điểm rơi vào ô biên.")
        jt = one[one.method == "juhasz_tuned"]
        if len(jt):
            m3 = jt.set_index(k4).join_s / tj
            s += (f" Với bảng tối ưu (chỉ khóa, tra theo lô có prefetch), Juhász ÷ Tri-State = ×{m3.min():.2f}–{m3.max():.2f} (trung vị "
                  f"×{m3.median():.2f}): {says(m3)}.")
        L.append(s + " Tri-State đúng tuyệt đối, Juhász sai ở biên.")
    L.append("")
    return L


def onecall_text(df: pd.DataFrame) -> str:
    """On-the-fly theo đường một lệnh của Tri-State (phủ ô / dựng + contains_batch), 1 luồng và mọi luồng, so với GEOS."""
    hw = int(df.threads.max())
    parts = []
    for T in sorted({1, hw}):
        t = df[(df.threads == T) & (df.method == "tristate") & df.fused_s.notna()]
        if not len(t):
            return ""
        lose = t[t.speedup_onfly1 < 1]
        s = f"{len(lose)}/{len(t)} cấu hình ở {T} luồng"
        if len(lose):
            s += " (" + ", ".join(f"{r.polygon} res {int(r.res)} {pts_label(int(r.n_points))}" for _, r in lose.iterrows()) + ")"
        parts.append(s)
    g = df[df.method == "geos"]
    t1 = df[(df.threads == 1) & (df.method == "tristate")]
    return (" Tính theo đường một lệnh của Tri-State (dựng + `contains_batch`, lưới thô loại điểm ở xa trước khi mã hóa), GEOS nhanh hơn ở "
            + "; ".join(parts) + ". Chỗ còn thua là khi số điểm quá ít để bù chi phí dựng: dựng chỉ mục Tri-State "
            f"({sec(t1.cover_s.min())}–{sec(t1.cover_s.max())} một luồng) đắt hơn cả truy vấn GEOS, mà prepare của GEOS chỉ "
            f"{sec(g.cover_s.min())}–{sec(g.cover_s.max())}; bộ dựng song song (§18) thu hẹp nhưng không xóa được khoảng này.")


def pts_label(n: int) -> str:
    return f"{n / 1e6:g}M" if n >= 1e6 else f"{n / 1e3:g}k"


def win_text(tri: pd.DataFrame, juh: pd.DataFrame) -> str:
    """Câu về chỗ DGGS thắng GEOS, theo số đo (không viết sẵn)."""
    on = [(NAME[m], q[q.speedup_onfly > 1]) for m, q in (("tristate", tri), ("juhasz", juh))]
    l2 = [(NAME[m], int((q.speedup_l2 > 1).sum()), len(q)) for m, q in (("tristate", tri), ("juhasz", juh))]
    parts = []
    wins = [(n, q) for n, q in on if len(q)]
    if wins:
        parts.append("On-the-fly tách pha vẫn nhanh hơn GEOS ở: " + "; ".join(
            f"{n} — " + ", ".join(cfg_label((r.scenario, r.polygon, int(r.res), int(r.n_points))) for _, r in q.iterrows()) for n, q in wins) + ".")
    else:
        parts.append(f"Trong mọi cấu hình đo (tới {int(tri.n_points.max()):,} điểm), on-the-fly tách pha của DGGS chưa bù được chi phí phủ ô / dựng chỉ mục.")
    parts.append("Khi phần phủ đã dựng sẵn (Level 2), DGGS nhanh hơn GEOS ở " + ", ".join(f"{a}/{b} cấu hình của {n}" for n, a, b in l2) + ".")
    return " " + " ".join(parts)


def geos_vs_duckdb(geos: pd.DataFrame) -> str:
    """Đặt con số 566× của bài vào bối cảnh: thông lượng của phía vector trong bài so với GEOS ở đây (cùng kịch bản đô thị 1M điểm)."""
    u = geos[geos.scenario == "urban"]
    if not len(u):
        return ""
    mpts = float((u.n_points / u.join_s).median() / 1e6)
    paper = 1.0 / 8.7  # 1M điểm trong 8.7 s (Fig. 3 của bài)
    return (f"Con số 566× của bài lớn chủ yếu vì phía vector của bài là DuckDB `ST_Intersects`: 8.7 s cho 1M điểm, tức ~{paper:.2f} triệu điểm/s, "
            f"trong khi GEOS PreparedGeometry gọi trực tiếp ở đây đạt {mpts:.1f} triệu điểm/s trên kịch bản đô thị (khác máy và khác đa giác, "
            "nên chỉ để thấy cỡ chênh lệch).")


# ------------------------------------------------------------------------------------------------------------ hình
def phase_color(st, ph: str) -> str:
    return st.t["series"][PHASE_SLOT[ph]]


def fig_b6(df: pd.DataFrame, st, out: Path) -> None:
    """Fig. 3: thanh pipeline theo pha, kịch bản urban (mỗi res một ô), 1 luồng."""
    u = df[(df.scenario == "urban") & (df.threads == 1)]
    if u.empty:
        return
    ress = sorted(u.res.unique())
    fig_w = 11.0
    r9 = u[u.res == ress[0]]
    tri0, juh0 = r9[r9.method == "tristate"].iloc[0], r9[r9.method == "juhasz"].iloc[0]
    lines = vrr.wrap([f"London (vùng đô thị Natural Earth), {int(r9.n_points.iloc[0]) / 1e6:g}M điểm hỗn hợp Gaussian 5 cụm; mỗi pha đo riêng, 1 luồng. "
                      f"Như Fig. 3 của bài: thanh = total latency on-the-fly, chia theo pha. Vector matched {int(tri0.vector_matched):,}; "
                      f"Juhász missed {int(juh0.missed):,} / extra {int(juh0.extra):,} (res {ress[0]}); Tri-State và GEOS 0 / 0."], fig_w)
    handles = [Patch(facecolor=phase_color(st, ph), edgecolor="none", label=PHASE_NAME[ph]) for ph in ("encode", "cover", "join")]
    hd = vrr.head_h(len(lines), len(handles), 3)
    per = 1.75
    fig_h = per * len(ress) + hd + vr.FOOT_IN + 0.3
    fig, axes = plt.subplots(len(ress), 1, figsize=(fig_w, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.2, right=0.9, top=1 - hd / fig_h, bottom=(vr.FOOT_IN + 0.3) / fig_h, hspace=0.75)
    xmax = float(u.onfly.max()) * 1.02
    rows_out = []
    for i, r in enumerate(ress):
        ax = axes[i][0]
        q = u[u.res == r].set_index("method")
        ms = [m for m in FIG6_METHODS if m in q.index]
        vr.style_axes(ax, st, grid=False)
        ax.xaxis.grid(True, color=st.t["grid"], linewidth=0.8, zorder=0)
        ax.set_xlim(0, xmax)
        ax.set_ylim(-0.6, len(ms) - 0.4)
        fig.canvas.draw()
        for j, m in enumerate(ms):
            y = len(ms) - 1 - j
            left = 0.0
            for ph, col in (("encode", "encode_s"), ("cover", "cover_s"), ("join", "join_s")):
                w = float(q.loc[m, col])
                if w > 0:
                    ax.barh(y, w, left=left, height=0.56, color=phase_color(st, ph), edgecolor=st.t["surface"], linewidth=1.0, zorder=3)
                left += w
            tot = float(q.loc[m, "onfly"])
            ax.annotate(f"{sec(tot)}", (tot, y), xytext=(5, 0), textcoords="offset points", va="center", fontsize=8.0, color=st.t["ink"],
                        annotation_clip=False)
            rows_out.append(dict(res=r, method=m, encode_s=q.loc[m, "encode_s"], cover_s=q.loc[m, "cover_s"], join_s=q.loc[m, "join_s"], total_s=tot))
        ax.set_yticks(range(len(ms)))
        ax.set_yticklabels([NAME[m] for m in reversed(ms)], fontsize=8.4, color=st.t["ink2"])
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g} s"))
        ax.tick_params(axis="x", labelsize=8.0, labelcolor=st.t["ink2"])
        ax.set_title(f"H3 res {r}", loc="left", fontsize=9.2, color=st.t["ink2"], pad=6)
    vrr.header2(fig, st, "Phân rã total latency theo pha (kịch bản đô thị, như Fig. 3 của Juhász)", lines, 3, handles=handles)
    vr.save(fig, st, out, "fig_b6_pipeline_breakdown", pd.DataFrame(rows_out))


def fig_b7(d: Path, df: pd.DataFrame, st, out: Path) -> None:
    """Fig. 4: bản đồ missed / extra của Juhász ở biên London (toàn vùng + khung zoom với ô biên H3)."""
    u = df[(df.scenario == "urban") & (df.threads == 1)]
    if u.empty:
        return
    r = int(sorted(u.res.unique())[0])
    fp_ = d / f"juhasz_map_LON_URBAN_r{r}_points.csv"
    fc_ = d / f"juhasz_map_LON_URBAN_r{r}_cells.csv"
    fpoly = d / "juhasz_map_LON_URBAN_polygon.csv"
    fwin = d / f"juhasz_map_LON_URBAN_r{r}_window.csv"
    if not (fp_.exists() and fc_.exists() and fpoly.exists() and fwin.exists()):
        return
    pts, cells, poly, win = pd.read_csv(fp_), pd.read_csv(fc_), pd.read_csv(fpoly), pd.read_csv(fwin).iloc[0]
    juh = u[(u.method == "juhasz") & (u.res == r)].iloc[0]
    fig_w = 12.6
    lines = vrr.wrap([f"Juhász, res {r}: {int(juh.missed):,} điểm missed (thật sự trong nhưng ô có tâm ngoài đa giác) và {int(juh.extra):,} điểm extra "
                      "(ngoài đa giác nhưng ô có tâm trong). Tri-State và GEOS: 0 / 0. Phải: khung zoom quanh chỗ dày lỗi nhất, ô biên H3 tô theo "
                      "cách Juhász xử lý (cả ô vào tập phủ, hay cả ô bị bỏ); Tri-State kiểm exact từng điểm trong chính các ô này."], fig_w)
    c_cov, c_gap = st.t["series"][6], st.t["series"][3]
    c_miss, c_extra = st.t["series"][3], st.t["series"][7]
    c_in, c_out = st.t["muted"], st.t["grid"]
    handles = [Line2D([], [], lw=0, marker="o", ms=5, mfc=c_in, mec="none", label="trong, đúng (lấy mẫu)"),
               Line2D([], [], lw=0, marker="o", ms=5, mfc=c_out, mec="none", label="ngoài, đúng (lấy mẫu)"),
               Line2D([], [], lw=0, marker="o", ms=6, mfc=c_miss, mec=st.t["surface"], label="missed (FN)"),
               Line2D([], [], lw=0, marker="^", ms=6.5, mfc=c_extra, mec=st.t["surface"], label="extra (FP)"),
               Line2D([], [], color=st.t["ink"], lw=1.2, label="biên đa giác"),
               Patch(facecolor=c_cov, alpha=0.25, edgecolor=c_cov, label="ô biên trong tập phủ (tâm trong)"),
               Patch(facecolor="none", edgecolor=c_gap, linewidth=1.4, label="ô biên bị bỏ (tâm ngoài)")]
    hd = vrr.head_h(len(lines), len(handles), 4)
    fig_h = 5.2 + hd + vr.FOOT_IN
    fig = plt.figure(figsize=(fig_w, fig_h))
    gs = fig.add_gridspec(1, 2, left=0.035, right=0.985, top=1 - hd / fig_h, bottom=(vr.FOOT_IN + 0.15) / fig_h, wspace=0.08, width_ratios=[1.45, 1.0])
    lat0 = float(poly.lat.mean())
    aspect = 1.0 / np.cos(np.radians(lat0))

    def draw_poly(ax, lw):
        for _, g in poly.groupby("ring"):
            xs, ys = list(g.lon) + [g.lon.iloc[0]], list(g.lat) + [g.lat.iloc[0]]
            ax.plot(xs, ys, color=st.t["ink"], lw=lw, zorder=4)

    def draw_pts(ax, q, s_ok, s_bad):
        tn, tp = q[q.kind == "tn"], q[q.kind == "tp"]
        ax.scatter(tn.lon, tn.lat, s=s_ok, color=c_out, edgecolor="none", zorder=2, rasterized=True)
        ax.scatter(tp.lon, tp.lat, s=s_ok, color=c_in, edgecolor="none", zorder=2, rasterized=True)
        mi, ex = q[q.kind == "fn"], q[q.kind == "fp"]
        ax.scatter(mi.lon, mi.lat, s=s_bad, color=c_miss, edgecolor="none", zorder=5, rasterized=True)
        ax.scatter(ex.lon, ex.lat, s=s_bad * 1.3, marker="^", color=c_extra, edgecolor="none", zorder=5, rasterized=True)

    ax = fig.add_subplot(gs[0, 0])
    draw_pts(ax, pts, 0.6, 2.2)
    draw_poly(ax, 0.8)
    xs, ys = poly.lon, poly.lat
    padx, pady = (xs.max() - xs.min()) * 0.04, (ys.max() - ys.min()) * 0.06
    ax.set_xlim(xs.min() - padx, xs.max() + padx)
    ax.set_ylim(ys.min() - pady, ys.max() + pady)
    wx = float(win.xmin), float(win.xmax)
    wy = float(win.ymin), float(win.ymax)
    ax.add_patch(plt.Rectangle((wx[0], wy[0]), wx[1] - wx[0], wy[1] - wy[0], fill=False, edgecolor=st.t["ink"], lw=1.6, zorder=6))
    ax.annotate("khung zoom", (wx[1], wy[1]), xytext=(4, 4), textcoords="offset points", fontsize=7.6, color=st.t["ink"])
    ax.set_aspect(aspect)
    ax.set_title(f"Toàn vùng đô thị · {len(pts[pts.kind.isin(['fn', 'fp'])]):,} điểm sai của Juhász (đủ) trên nền mẫu điểm đúng", loc="left", fontsize=9.0,
                 color=st.t["ink2"], pad=6)
    ax.axis("off")

    az = fig.add_subplot(gs[0, 1])
    for (cid, kind), g in cells.groupby(["cell", "kind"]):
        xy = np.column_stack([g.lon, g.lat])
        if kind == "cover":
            az.add_patch(MplPolygon(xy, closed=True, facecolor=c_cov, alpha=0.22, edgecolor=c_cov, lw=0.9, zorder=1))
        else:
            az.add_patch(MplPolygon(xy, closed=True, facecolor="none", edgecolor=c_gap, lw=1.3, zorder=3))
    q = pts[pts.in_window == 1]
    draw_pts(az, q, 3.0, 9.0)
    draw_poly(az, 1.4)
    az.set_xlim(*wx)
    az.set_ylim(*wy)
    az.set_aspect(aspect)
    n_bad = int(q.kind.isin(["fn", "fp"]).sum())
    az.set_title(f"Khung zoom · {n_bad} điểm sai trong khung", loc="left", fontsize=9.0, color=st.t["ink2"], pad=6)
    az.set_xticks([])
    az.set_yticks([])
    for s in az.spines.values():
        s.set_visible(True)
        s.set_color(st.t["ink2"])
        s.set_linewidth(1.2)
    vrr.header2(fig, st, f"Độ chính xác ở biên: Juhász so với ground truth (London, res {r}; như Fig. 4 của Juhász)", lines, 4, handles=handles)
    table = pts.groupby("kind").size().rename("n_points").reset_index()
    vr.save(fig, st, out, "fig_b7_boundary_map", table)


def fig_b8(df: pd.DataFrame, st, out: Path) -> None:
    """Fig. 5: kịch bản global theo số điểm — on-the-fly và Level 2, 1 luồng, res mịn của mỗi nước (trục log)."""
    g = df[(df.scenario == "global") & (df.threads == 1)]
    if g.empty:
        return
    polys = list(dict.fromkeys(g.polygon))
    fine = {p: int(g[g.polygon == p].res.max()) for p in polys}
    keys = ["tristate", "juhasz", "geos"]
    fig_w = 11.0
    split = g.fused_s.notna().any()  # lượt cũ không có fused_s thì panel trái là on-the-fly tách pha như trước
    left = "on-the-fly một lệnh (phủ ô / dựng + contains_batch; GEOS: prepare + join), nét đứt: Tri-State tách pha (mã hóa + dựng + join)" if split \
        else "on-the-fly (mã hóa + phủ ô + join)"
    lines = vrr.wrap([f"Lưới Fibonacci toàn cầu (như Fig. 5 của bài), res mịn của mỗi nước, 1 luồng. Trái: {left}; "
                      "phải: Level 2, phần phủ / hình học đã dựng sẵn, chỉ còn join. Hai trục log."], fig_w)
    handles = [Line2D([], [], color=st.color(k), lw=2.0, marker="o", ms=5.5, mfc=st.color(k), mec=st.t["surface"], label=NAME[k]) for k in keys]
    if split:
        handles.append(Line2D([], [], color=st.color("tristate"), lw=1.6, ls="--", label="Tri-State, tách pha"))
    hd = vrr.head_h(len(lines), len(handles), 3)
    fig_h = 2.7 * len(polys) + hd + vr.FOOT_IN + 0.25
    fig, axes = plt.subplots(len(polys), 2, figsize=(fig_w, fig_h), squeeze=False)
    fig.subplots_adjust(left=0.085, right=0.95, top=1 - hd / fig_h, bottom=(vr.FOOT_IN + 0.25) / fig_h, hspace=0.62, wspace=0.22)
    rows_out = []
    for i, p in enumerate(polys):
        q = g[(g.polygon == p) & (g.res == fine[p])]
        for j, col in enumerate(("onfly1" if split else "onfly", "l2")):
            ax = axes[i][j]
            vr.style_axes(ax, st, ylabel="giây" if j == 0 else None)
            ax.set_xscale("log")
            ax.set_yscale("log")
            ends = []
            if j == 0 and split:
                s = q[q.method == "tristate"].sort_values("n_points")
                ax.plot(s.n_points, s.onfly, color=st.color("tristate"), lw=1.6, ls="--", zorder=2)
                for _, rr in s.iterrows():
                    rows_out.append(dict(polygon=p, res=fine[p], method="tristate", scenario="onfly_split", n_points=int(rr.n_points),
                                         seconds=float(rr.onfly)))
            for k in keys:
                s = q[q.method == k].sort_values("n_points")
                ax.plot(s.n_points, s[col], color=st.color(k), lw=2.0, marker="o", ms=5.5, mfc=st.color(k), mec=st.t["surface"], zorder=3)
                ends.append((float(s.iloc[-1][col]), float(s.iloc[-1].n_points)))
            ends.sort()
            offs = [0.0] * len(ends)
            for e in range(1, len(ends)):  # nhãn gần nhau (< ×1.35 trên trục log) thì đẩy lệch nhau 9 pt
                if ends[e][0] / ends[e - 1][0] < 1.35:
                    offs[e - 1] -= 4.5
                    offs[e] += 4.5
            for (v, nx), dy in zip(ends, offs):
                ax.annotate(sec(v), (nx, v), xytext=(6, dy), textcoords="offset points", va="center", fontsize=7.6, color=st.t["ink2"],
                            annotation_clip=False)
                for _, rr in s.iterrows():
                    rows_out.append(dict(polygon=p, res=fine[p], method=k, scenario=col, n_points=int(rr.n_points), seconds=float(rr[col])))
            ax.xaxis.set_major_locator(LogLocator(base=10))
            ax.xaxis.set_minor_locator(NullLocator())
            ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v / 1e6:g}M" if v >= 1e6 else f"{v / 1e3:g}k"))
            ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1.0, 3.0)))
            ax.yaxis.set_minor_locator(NullLocator())
            ax.yaxis.set_major_formatter(FuncFormatter(tick_s))
            ax.tick_params(axis="both", labelsize=7.8, labelcolor=st.t["ink2"])
            ax.set_xlim(float(q.n_points.min()) / 1.5, float(q.n_points.max()) * 2.2)
            where = {"BRA": "Brazil", "ZAF": "Nam Phi"}.get(p, p)
            ax.set_title(f"{where} · res {fine[p]} · {'Level 2 (chỉ join)' if col == 'l2' else ('on-the-fly một lệnh' if split else 'on-the-fly')}",
                         loc="left", fontsize=9.0,
                         color=st.t["ink2"], pad=6)
            if i == len(polys) - 1:
                ax.set_xlabel("số điểm Fibonacci toàn cầu", fontsize=8.4, color=st.t["ink2"])
    vrr.header2(fig, st, "Kịch bản toàn cầu theo số điểm: on-the-fly và pre-indexed (như Fig. 5 của Juhász)", lines, 3, handles=handles)
    vr.save(fig, st, out, "fig_b8_global_scaling", pd.DataFrame(rows_out))


def figures_md(df: pd.DataFrame) -> list[str]:
    if df.empty:
        return []
    return ["**Hình 6 — Phân rã total latency theo pha** (kịch bản đô thị; như Fig. 3 của Juhász).", "",
            "![Hình 6](figures/fig_b6_pipeline_breakdown.png)", "",
            "**Hình 7 — Missed / extra của Juhász ở biên London** (như Fig. 4 của Juhász).", "", "![Hình 7](figures/fig_b7_boundary_map.png)", "",
            "**Hình 8 — Kịch bản toàn cầu theo số điểm, on-the-fly và Level 2** (như Fig. 5 của Juhász).", "",
            "![Hình 8](figures/fig_b8_global_scaling.png)", ""]


def definition_rows(df: pd.DataFrame) -> list[str]:
    if df.empty:
        return []
    g = df[df.scenario == "global"]
    gres = "; ".join(f"{p} res {', '.join(str(int(r)) for r in sorted(g[g.polygon == p].res.unique()))}" for p in dict.fromkeys(g.polygon))
    gn = ", ".join(f"{n / 1e6:g}M" if n >= 1e6 else f"{n / 1e3:g}k" for n in sorted(g.n_points.unique()))
    u = df[df.scenario == "urban"]
    return [f"| Bảng 4 (thước đo Juhász, §15) | urban: vùng đô thị London (Natural Earth), {int(u.n_points.max()) / 1e6:g}M điểm hỗn hợp Gaussian 5 cụm "
            f"(seed 201), res {', '.join(str(int(r)) for r in sorted(u.res.unique()))}; global: lưới Fibonacci toàn cầu {gn} điểm, {gres}; mỗi pha "
            f"(mã hóa / phủ ô / join) đo riêng ở 1 và {int(df.threads.max())} luồng, cộng đường một lệnh `contains_batch`; phủ ô một luồng, riêng "
            "Tri-State có thêm bộ dựng song song ở hàng nhiều luồng |"]


def headline(df: pd.DataFrame) -> str | None:
    """Một ý cho mục «Kết quả chính» của README."""
    if df.empty:
        return None
    one = df[df.threads == 1]
    tri, juh = one[one.method == "tristate"], one[one.method == "juhasz"]
    u = juh[juh.scenario == "urban"].sort_values("res")
    if not len(u):
        return None
    r0 = u.iloc[0]
    return (f"**Theo thước đo của Juhász (Bảng 4, Hình 6–8):** ở kịch bản đô thị London res {int(r0.res)}, Juhász báo {int(r0.matched):,} điểm so với "
            f"{int(r0.vector_matched):,} điểm thật nhưng sai {int(r0.missed):,} missed + {int(r0.extra):,} extra; Tri-State 0 / 0 ở mọi cấu hình. "
            f"Join speedup tính như bài: Tri-State {times(tri.speedup_paper.min())}–{times(tri.speedup_paper.max())}, Juhász "
            f"{times(juh.speedup_paper.min())}–{times(juh.speedup_paper.max())}; nhưng tính cả mã hóa và phủ ô (on-the-fly, tách pha như bài) thì "
            f"GEOS nhanh hơn ở {int((tri.speedup_onfly < 1).sum())}/{len(tri)} cấu hình của Tri-State, vì phủ ô / dựng chỉ mục là pha đắt nhất"
            + (f"; theo đường một lệnh của Tri-State (dựng + `contains_batch`) còn {int((tri.speedup_onfly1 < 1).sum())}/{len(tri)}."
               if tri.fused_s.notna().all() else "."))


def limitation_rows(df: pd.DataFrame) -> list[str]:
    if df.empty:
        return []
    return ["- Bảng 4 không lặp lại được nguyên cấu hình của bài Juhász:",
            "  - Phía vector của bài là DuckDB `ST_Intersects`; ở đây là GEOS PreparedGeometry gọi trực tiếp, nhanh hơn nhiều, nên join speedup "
            "không so thẳng với 566×.",
            "  - Không có ranh giới hành chính London từ OSM: dùng vùng đô thị của Natural Earth.",
            "  - Bài không công bố độ rộng cụm Gaussian và res «thô / mịn»: σ = 0.12 × đường chéo hộp bao và các res ở đây là lựa chọn của dự án.",
            "  - Pipeline của bài chạy qua Python / DuckDB; ở đây mọi pha là C++.",
            "- Bảng 4: pha mã hóa đo 1 luồng và 12 luồng xen kẽ trong cùng vòng xoay (pha join đo riêng từng số luồng), nên số mã hóa một luồng "
            "có thể thấp hơn một chút do máy vừa chạy hết lõi; pha phủ ô lấy lần nhanh nhất của tối đa 3 lần dựng (1 lần nếu một vòng > 20 s)."]


def tick_s(v: float, _pos=None) -> str:
    """Nhãn trục thời gian gọn (1 s, 300 ms, 3 ms)."""
    return f"{v:g} s" if v >= 1 else f"{v * 1e3:g} ms"
