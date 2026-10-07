"""Streamlit: dashboard tương tác theo kiểu demo của Juhász (SIGSPATIAL '26, Fig. 3–5) nhưng thêm Tri-State (Pha 6).

    streamlit run python/app.py             # trong WSL, sau `pip install -e .`; mở http://localhost:8501

Năm kịch bản: On-the-Fly Global (lưới Fibonacci), On-the-Fly Urban (hỗn hợp Gauss quanh các «thành phố»), Pure SQL (một CTE DuckDB
h3 + spatial), Pre-Indexed Level 1 (điểm đã mã hóa sẵn) và Level 2 (điểm và phần phủ ô đều có sẵn). Nguồn điểm có thể đổi sang
«bám biên» (điểm quanh đường biên, chỗ khó nhất) hoặc tải file CSV / Parquet có cột lon, lat. Bản đồ vẽ được cả ô Cin / Cbound của
chỉ mục Tri-State. Ba phương pháp chạy trên CÙNG đa giác, CÙNG điểm:

    ST_Intersects  shapely/GEOS (prepare + intersects_xy)            — baseline vector, cũng là «vector matched» của bài
    Juhász         phủ ô theo quy tắc TÂM Ô + hash-join cell id      — không exact: có missed (FN) và extra (FP) ở biên
    Tri-State      PolygonIndex của pip_engine (join exact; Level 1/2 dùng join(cells=...) trên ô mã sẵn, không mã hóa lại)

Telemetry tách ba pha (encode / cover / join). Ghi chú thành thật: phần phủ ô của Juhász ở đây dựng từ cùng bước liệt kê ô của
Tri-State (ô Cin + ô Cbound có tâm trong đa giác), không gọi libh3 polygonToCells; encode dùng encoder vector của engine.
Con số tuyệt đối của bài (DuckDB + libh3) vì thế khác, nhưng tập kết quả matched/missed/extra là của quy tắc tâm ô thật.
"""
from __future__ import annotations

import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import plotly.graph_objects as go
import pydeck as pdk
import shapely
import streamlit as st

sys.path.insert(0, str(Path(__file__).resolve().parent))
import io  # noqa: E402

import pipeline as pl  # noqa: E402

import pip_engine as pe  # noqa: E402

# Màu theo ý nghĩa (khớp Hình 4 của bài): ô phủ xanh dương, ô «gap» viền cam; điểm matched xanh lục, missed đỏ, extra tím.
C_COVER, C_GAP, C_OK, C_MISS, C_EXTRA, C_EDGE = [42, 120, 214], [235, 104, 52], [27, 175, 122], [227, 73, 72], [150, 90, 200], [11, 11, 11]
PHASE_COLOR = {"encode": "#2a78d6", "cover": "#eb6834", "join": "#1baf7a"}
MAX_MAP_POINTS = 40_000
MAX_DRAW_CELLS = 60_000

st.set_page_config(page_title="Tri-State vs Juhász — PiP benchmark", layout="wide")


# ------------------------------------------------------------------------------------------------------------ dữ liệu
@st.cache_data(show_spinner=False)
def countries() -> pd.DataFrame:
    import shapefile  # pyshp

    sf = shapefile.Reader(str(pl.DEFAULT_SHP), encoding="utf-8")
    fields = [f[0] for f in sf.fields[1:]]
    rows = [dict(zip(fields, r)) for r in sf.records()]
    df = pd.DataFrame({"code": [r["ADM0_A3"] for r in rows], "name": [r["NAME"] for r in rows]})
    return df.drop_duplicates("code").sort_values("name").reset_index(drop=True)


@st.cache_resource(show_spinner=False, max_entries=4)
def load_polygon(code: str):
    polys, names = pe.load_natural_earth(pl.DEFAULT_SHP, [code])
    rings = [shapely.Polygon(r) for r in polys[0]]
    rings.sort(key=lambda g: -g.area)
    geom = rings[0]
    for r in rings[1:]:
        geom = geom.symmetric_difference(r)  # quy tắc chẵn-lẻ như engine (vòng sau là lỗ hoặc phần rời)
    return polys, names, geom


def cell_centers(cells: np.ndarray) -> np.ndarray:
    """Tâm ô = trung bình đỉnh (đủ chính xác cho quy tắc tâm ô ở các res ≥ 3; ô vắt kinh tuyến 180° được dồn về một phía)."""
    out = np.empty((len(cells), 2))
    for i, r in enumerate(pe.cell_boundaries(cells)):
        if r[:, 0].max() - r[:, 0].min() > 180:
            r = r.copy()
            r[r[:, 0] < 0, 0] += 360
        out[i] = r.mean(axis=0)
    out[:, 0] = (out[:, 0] + 180) % 360 - 180
    return out


@st.cache_resource(show_spinner=False, max_entries=6)
def build_index(code: str, res: int):
    """Phần «cover» của cả ba phương pháp, tính một lần rồi giữ cache (đây cũng chính là Level 2 «phủ ô có sẵn»)."""
    polys, names, geom = load_polygon(code)
    idx = pe.PolygonIndex.build(polys, res, names=names)
    t_tri = idx.build_seconds
    cells, state = idx.cells(0)
    t0 = time.perf_counter()
    bd = cells[state == 2]
    ctr = cell_centers(bd)
    keep = shapely.contains_xy(geom, ctr[:, 0], ctr[:, 1])  # quy tắc tâm ô của polygonToCells
    cover = np.concatenate([cells[state == 1], bd[keep]])
    t_juh = t_tri + (time.perf_counter() - t0)
    t0 = time.perf_counter()
    prep = shapely.prepare(geom) or geom  # shapely.prepare làm tại chỗ
    t_geos = time.perf_counter() - t0
    return {"idx": idx, "cells": cells, "state": state, "bd": bd, "bd_ctr": ctr, "bd_in": keep, "cover": np.unique(cover),
            "t_cover": {"geos": t_geos, "juhasz": t_juh, "tristate": t_tri}}


@st.cache_data(show_spinner=False, max_entries=6)
def fibonacci(m: int, bbox: tuple, n_target: int | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Điểm lưới Fibonacci (diện tích đều) của một mặt cầu m điểm, chỉ giữ phần trong hộp bao (sinh theo dải vĩ độ, từng khối)."""
    x0, y0, x1, y1 = bbox
    phi = (1 + 5 ** 0.5) / 2
    i_lo = max(int(np.ceil(((1 - np.sin(np.radians(y1))) * m - 1) / 2)), 0)
    i_hi = min(int(np.floor(((1 - np.sin(np.radians(y0))) * m - 1) / 2)), m - 1)
    xs, ys = [], []
    for s in range(i_lo, i_hi + 1, 4_000_000):
        i = np.arange(s, min(s + 4_000_000, i_hi + 1), dtype=np.float64)
        lat = np.degrees(np.arcsin(1 - (2 * i + 1) / m))
        lon = (360.0 * i / phi) % 360.0 - 180.0
        k = (lon >= x0) & (lon <= x1)
        xs.append(lon[k])
        ys.append(lat[k])
    return (np.concatenate(xs), np.concatenate(ys)) if xs else (np.empty(0), np.empty(0))


@st.cache_data(show_spinner=False, max_entries=6)
def make_points(code: str, kind: str, n: int, seed: int, n_centers: int, sigma_km: float) -> tuple[np.ndarray, np.ndarray]:
    _, _, geom = load_polygon(code)
    x0, y0, x1, y1 = geom.bounds
    if kind == "global":
        return fibonacci(n, (x0, y0, x1, y1))
    if kind == "bbox":
        f = (x1 - x0) / 360 * (np.sin(np.radians(y1)) - np.sin(np.radians(y0))) / 2
        return fibonacci(int(n / max(f, 1e-9)), (x0, y0, x1, y1))
    rng = np.random.default_rng(seed)  # urban: hỗn hợp Gauss quanh các tâm nằm trong đa giác
    cx, cy = [], []
    while len(cx) < n_centers:
        px, py = rng.uniform(x0, x1, 2000), rng.uniform(y0, y1, 2000)
        ok = shapely.contains_xy(geom, px, py)
        cx += list(px[ok][: n_centers - len(cx)])
        cy += list(py[ok][: n_centers - len(cy)])
    c = rng.integers(0, n_centers, n)
    sd = sigma_km / 111.0
    lat = np.clip(np.array(cy)[c] + rng.normal(0, sd, n), -90, 90)
    lon = np.clip(np.array(cx)[c] + rng.normal(0, sd / np.cos(np.radians(np.array(cy)[c])), n), -180, 180)
    return lon, lat


def boundary_points(polys, n: int, seed: int, sigma_deg: float) -> tuple[np.ndarray, np.ndarray]:
    """n điểm quanh các cạnh đa giác: chọn cạnh ngẫu nhiên, một điểm trên cạnh, cộng nhiễu Gauss sigma_deg (chỗ Juhász sai nhiều nhất)."""
    rng = np.random.default_rng(seed)
    seg = np.concatenate([np.c_[r, np.roll(r, -1, axis=0)] for p in polys for r in p])  # (m, 4): x0 y0 x1 y1
    pick = seg[rng.integers(0, len(seg), n)]
    t = rng.random(n)[:, None]
    p = pick[:, :2] + t * (pick[:, 2:] - pick[:, :2]) + rng.normal(0, sigma_deg, (n, 2))
    return np.clip(p[:, 0], -180, 180), np.clip(p[:, 1], -90, 90)


@st.cache_resource(show_spinner=False, max_entries=2)
def duck_points(key: tuple, _lon: np.ndarray, _lat: np.ndarray):
    """Kết nối DuckDB (spatial + h3) với bảng điểm đã nạp sẵn; nạp bảng không tính vào thời gian truy vấn (như bài)."""
    import duckdb

    con = duckdb.connect()
    con.execute("LOAD spatial")
    con.execute("LOAD h3")
    con.register("pts", pd.DataFrame({"id": np.arange(len(_lon)), "lon": _lon, "lat": _lat}))
    con.execute("CREATE TABLE p AS SELECT * FROM pts")
    return con


def sql_cte(res: int) -> str:
    """Toàn bộ encode → polyfill → join trong MỘT truy vấn SQL. ST_Dump tách MultiPolygon vì h3_polygon_wkt_to_cells chỉ nhận Polygon."""
    return f"""WITH parts AS (SELECT unnest(ST_Dump(ST_GeomFromText(?))).geom AS g),
     cover AS (SELECT DISTINCT unnest(h3_polygon_wkt_to_cells(ST_AsText(g), {res})) AS cell FROM parts)
SELECT p.id FROM p JOIN cover ON h3_latlng_to_cell(p.lat, p.lon, {res}) = cover.cell"""


# ------------------------------------------------------------------------------------------------------------ giao diện
st.title("Tri-State vs Juhász — point-in-polygon trên lưới H3")
st.caption(f"pip_engine {pe.__version__} · SIMD {pe.simd_level()} · giao diện dựng theo dashboard demo của Juhász (SIGSPATIAL '26)")

try:
    cdf = countries()
except Exception as e:  # noqa: BLE001
    st.error(f"Không đọc được shapefile Natural Earth ({pl.DEFAULT_SHP}): {e}")
    st.stop()

SCEN = {
    "On-the-Fly · Global (lưới Fibonacci)": "global",
    "On-the-Fly · Urban (hỗn hợp Gauss)": "urban",
    "Pure SQL · DuckDB (h3 + spatial, một CTE)": "sql",
    "Pre-Indexed · Level 1 (điểm đã mã hóa)": "l1",
    "Pre-Indexed · Level 2 (điểm + phủ ô có sẵn)": "l2",
}
with st.sidebar:
    st.header("Bảng điều khiển")
    scen_name = st.radio("Kịch bản", list(SCEN))
    scen = SCEN[scen_name]
    labels = [f"{n} ({c})" for c, n in zip(cdf.code, cdf.name)]
    default = int(np.flatnonzero(cdf.code == "BRA")[0]) if (cdf.code == "BRA").any() else 0
    choice = st.selectbox("Đa giác (quốc gia)", range(len(cdf)), index=default, format_func=lambda i: labels[i])
    code = str(cdf.code[choice])
    res = st.slider("Độ phân giải H3", 3, 9, 6, help="Mỗi mức tăng ≈ ×7 số ô phủ. Res cao trên nước lớn có thể chậm.")
    n_points = st.select_slider("Số điểm", [100_000, 500_000, 1_000_000, 2_000_000, 5_000_000], value=1_000_000)
    n_centers, sigma_km = 3, 8.0
    if scen == "urban":
        n_centers = st.slider("Số tâm đô thị", 1, 8, 3)
        sigma_km = st.select_slider("Độ rải quanh tâm (km)", [1.0, 3.0, 8.0, 20.0, 50.0], value=8.0)
    dense = False
    if scen == "global":
        dense = st.checkbox("Chỉ sinh lưới trong hộp bao đa giác (dày hơn)", True,
                            help="Tắt: lưới Fibonacci toàn cầu đúng như bài (ít điểm rơi vào một nước). Bật: cùng độ phủ đều nhưng N điểm nằm trong hộp bao.")
    seed = st.number_input("Seed", 0, 10_000, 1)
    source = st.radio("Nguồn điểm", ["Theo kịch bản", "Bám biên", "Tải file"],
                      help="«Bám biên» và «Tải file» thay phân bố của kịch bản; cách tính pha (encode / cover) vẫn theo kịch bản.")
    sigma = st.select_slider("Độ lệch khỏi biên (độ)", [1e-6, 1e-5, 1e-4, 1e-3, 1e-2], value=1e-3, disabled=source != "Bám biên")
    upload = st.file_uploader("CSV / Parquet có cột lon, lat", type=["csv", "parquet"]) if source == "Tải file" else None
    st.divider()
    show_pts = st.checkbox("Vẽ điểm (mẫu ≤ 40 000)", True)
    show_in = st.checkbox("Vẽ ô Cin của chỉ mục Tri-State", False)
    show_bd = st.checkbox("Vẽ ô Cbound của chỉ mục Tri-State", False)
    show_which = st.radio("Phương pháp trên bản đồ", ["Juhász", "Tri-State"], horizontal=True)

kind = {"global": "bbox" if dense else "global", "urban": "urban", "sql": "bbox", "l1": "bbox", "l2": "bbox"}[scen]

with st.spinner("Dựng phần phủ ô (cover)…"):
    polys, _, geom = load_polygon(code)
    B = build_index(code, res)
with st.spinner("Sinh điểm…"):
    if source == "Tải file":
        if upload is None:
            st.info("Chọn một file CSV / Parquet có cột lon, lat.")
            st.stop()
        raw = pd.read_parquet(io.BytesIO(upload.getvalue())) if upload.name.endswith(".parquet") else pd.read_csv(upload)
        clean, rep_ = pl.clean_points(raw)
        lon, lat = clean["lon"].to_numpy(np.float64), clean["lat"].to_numpy(np.float64)
        st.caption(f"Đã làm sạch: {rep_.rows_in:,} dòng → {rep_.rows_out:,} điểm (NaN {rep_.dropped_nan:,}, ngoài miền "
                   f"{rep_.dropped_domain:,}, trùng {rep_.dropped_duplicate:,})")
        kind = f"upload:{upload.name}:{upload.size}"
    elif source == "Bám biên":
        lon, lat = boundary_points(polys, n_points, int(seed), float(sigma))
        kind = f"edge:{sigma}"
    else:
        lon, lat = make_points(code, kind, n_points, int(seed), n_centers, float(sigma_km))
if len(lon) == 0:
    st.warning("Không có điểm nào rơi trong hộp bao của đa giác — tăng số điểm hoặc bật «Chỉ sinh lưới trong hộp bao».")
    st.stop()
idx = B["idx"]

# --- chạy ba phương pháp, đo từng pha -----------------------------------------------------------------------------------------
t0 = time.perf_counter()
vec = shapely.intersects_xy(geom, lon, lat)  # ST_Intersects
t_geos_join = time.perf_counter() - t0

t0 = time.perf_counter()
cid = pe.latlng_to_cell(lon, lat, res)  # encode (encoder vector của engine)
t_enc = time.perf_counter() - t0
t0 = time.perf_counter()
juh = pd.Index(B["cover"]).get_indexer(cid) >= 0  # hash-join: cell id điểm ∈ tập ô phủ
t_juh_join = time.perf_counter() - t0

skip_enc = scen in ("l1", "l2")
skip_cover = scen == "l2"
idx.reset_stats()
t0 = time.perf_counter()
pt, _ = idx.join(lon, lat, cells=cid if skip_enc else None)  # Level 1/2: ô đã mã sẵn → engine không mã hóa lại
t_tri_total = time.perf_counter() - t0
tri = np.zeros(len(lon), bool)
tri[pt] = True
t_tri_enc = 0.0 if skip_enc else min(float(idx.stats().get("seconds_encode", 0.0)), t_tri_total)

sql_ok, t_sql, t_sql_vec = False, 0.0, 0.0
if scen == "sql":
    try:
        con = duck_points((code, kind, n_points, int(seed), len(lon), float(lon[:8].sum())), lon, lat)
        t0 = time.perf_counter()
        ids = con.execute(sql_cte(res), [geom.wkt]).fetchnumpy()["id"]
        t_sql = time.perf_counter() - t0
        t0 = time.perf_counter()
        ids_vec = con.execute("SELECT id FROM p WHERE ST_Intersects(ST_GeomFromText(?), ST_Point(lon, lat))", [geom.wkt]).fetchnumpy()["id"]
        t_sql_vec = time.perf_counter() - t0
        juh = np.zeros(len(lon), bool)
        juh[ids] = True  # kết quả Juhász lấy thẳng từ SQL
        vec = np.zeros(len(lon), bool)
        vec[ids_vec] = True  # «vector matched» lấy từ ST_Intersects của DuckDB spatial
        sql_ok = True
    except Exception as e:  # noqa: BLE001
        st.error(f"Không chạy được DuckDB (cần `pip install duckdb` và tải được extension spatial + h3 từ mạng): {e}")
        st.stop()

tc = B["t_cover"]
phases = {
    "ST_Intersects (GEOS)": {"encode": 0.0, "cover": 0.0 if skip_cover else tc["geos"], "join": t_geos_join},
    "Juhász (tâm ô + hash-join)": {"encode": 0.0 if skip_enc else t_enc, "cover": 0.0 if skip_cover else tc["juhasz"], "join": t_juh_join},
    "Tri-State (exact)": {"encode": 0.0 if skip_enc else t_tri_enc, "cover": 0.0 if skip_cover else tc["tristate"],
                          "join": t_tri_total - t_tri_enc},
}
if sql_ok:  # một truy vấn nguyên khối nên không tách pha được: hiện cả truy vấn như một thanh «join»
    phases = {
        "DuckDB ST_Intersects": {"encode": 0.0, "cover": 0.0, "join": t_sql_vec},
        "DuckDB SQL (h3, một CTE)": {"encode": 0.0, "cover": 0.0, "join": t_sql},
        "Tri-State (exact, pip_engine)": phases["Tri-State (exact)"],
    }
totals = {k: sum(v.values()) for k, v in phases.items()}

# --- chỉ số theo bài ----------------------------------------------------------------------------------------------------------
n_vec = int(vec.sum())


def classify(pred: np.ndarray) -> tuple[int, int, int]:
    return int((pred & vec).sum()), int((vec & ~pred).sum()), int((pred & ~vec).sum())  # matched, missed, extra


m_juh, mi_juh, ex_juh = classify(juh)
m_tri, mi_tri, ex_tri = classify(tri)
geos_tot, juh_tot, tri_tot = (totals[k] for k in phases)

c = st.columns(6)
c[0].metric("Điểm sinh ra", f"{len(lon):,}")
c[1].metric("Vector matched (ST_Intersects)", f"{n_vec:,}")
c[2].metric("Juhász matched / missed / extra", f"{m_juh:,} / {mi_juh:,} / {ex_juh:,}")
c[3].metric("Tri-State matched / missed / extra", f"{m_tri:,} / {mi_tri:,} / {ex_tri:,}")
def speed(t: float) -> str:
    r = geos_tot / t if t > 0 else float("nan")
    return "—" if r != r else (f"{r:,.0f}×" if r >= 10 else f"{r:.2f}×")  # <1× = chậm hơn GEOS, hiển thị thẳng


c[4].metric("Juhász so với ST_Intersects", speed(juh_tot), help="> 1× = nhanh hơn ST_Intersects; < 1× = chậm hơn")
c[5].metric("Tri-State so với ST_Intersects", speed(tri_tot), help="> 1× = nhanh hơn ST_Intersects; < 1× = chậm hơn")
if mi_tri or ex_tri:
    st.error(f"⚠ Tri-State lệch GEOS ở {mi_tri + ex_tri} điểm (điểm nằm đúng trên biên có thể do quy ước đóng/mở khác nhau).")
else:
    st.success("✓ Tri-State trùng ST_Intersects ở mọi điểm; Juhász bỏ sót / thêm thừa điểm ở biên đa giác.")

left, right = st.columns([3, 2])

# --- telemetry -----------------------------------------------------------------------------------------------------------------
with right:
    st.subheader("Telemetry: tách thời gian theo pha")
    fig = go.Figure()
    names = list(phases)[::-1]
    for ph in ("encode", "cover", "join"):
        fig.add_bar(y=names, x=[phases[n][ph] for n in names], name=ph, orientation="h", marker_color=PHASE_COLOR[ph],
                    hovertemplate="%{y}<br>" + ph + ": %{x:.4f} s<extra></extra>")
    fig.update_layout(barmode="stack", height=300, margin=dict(l=0, r=10, t=10, b=0), xaxis_title="giây (càng ngắn càng tốt)",
                      legend=dict(orientation="h", y=1.18), template="plotly_white")
    st.plotly_chart(fig, width="stretch")
    tab = pd.DataFrame(phases).T
    tab["tổng"] = tab.sum(axis=1)
    st.dataframe(tab.style.format("{:.4f}"), width="stretch")
    note = {"global": "On-the-Fly: cả ba pha tính trong truy vấn.",
            "urban": "On-the-Fly: cả ba pha tính trong truy vấn.",
            "sql": "Pure SQL: encode + polyfill + join chạy trong MỘT truy vấn DuckDB (extension h3), không có lớp Python ở giữa nên không tách được pha; so với ST_Intersects của DuckDB spatial như bài. Tri-State chạy ngoài DuckDB để đối chiếu.",
            "l1": "Level 1: điểm đã mã hóa sẵn → pha encode = 0 (Tri-State dùng join(cells=...) nên cũng không mã hóa lại).",
            "l2": "Level 2: điểm và phần phủ ô có sẵn → chỉ còn pha join (cả Tri-State: join trên ô mã sẵn)."}[scen]
    st.caption(note + " Baseline ở đây là shapely/GEOS vector hóa (prepared), nhanh hơn nhiều so với ST_Intersects của DuckDB trong bài "
               "(566×); vì vậy On-the-Fly có thể cho kết quả <1× — lợi thế DGGS xuất hiện rõ khi chỉ mục đã có sẵn (Level 2).")

# --- bản đồ ---------------------------------------------------------------------------------------------------------------------
pred = juh if show_which == "Juhász" else tri
cls = np.where(pred & vec, 0, np.where(vec & ~pred, 1, np.where(pred & ~vec, 2, 3)))  # 0 matched, 1 missed, 2 extra, 3 ngoài
COL = {0: C_OK, 1: C_MISS, 2: C_EXTRA}


def view_for(x0, y0, x1, y1) -> pdk.ViewState:
    span = max(x1 - x0, (y1 - y0) * 1.4, 1e-4)
    return pdk.ViewState(longitude=(x0 + x1) / 2, latitude=(y0 + y1) / 2, zoom=float(np.clip(np.log2(360 / span) + 0.6, 1, 17)))


def outline_layer():
    path = [r.tolist() + [r[0].tolist()] for r in polys[0]]
    return pdk.Layer("PathLayer", pd.DataFrame({"path": path}), get_path="path", get_color=C_EDGE + [230], width_min_pixels=1.2)


def point_layers(sel_idx: np.ndarray, show_outside: bool):
    out = []
    for k, col in COL.items():
        s = sel_idx[cls[sel_idx] == k]
        if len(s):
            out.append(pdk.Layer("ScatterplotLayer", pd.DataFrame({"lon": lon[s], "lat": lat[s]}), get_position=["lon", "lat"],
                                 get_fill_color=col + [220], radius_min_pixels=2 if k else 1.5, radius_max_pixels=6))
    if show_outside:
        s = sel_idx[cls[sel_idx] == 3]
        if len(s):
            out.insert(0, pdk.Layer("ScatterplotLayer", pd.DataFrame({"lon": lon[s], "lat": lat[s]}), get_position=["lon", "lat"],
                                    get_fill_color=[137, 135, 129, 120], radius_min_pixels=1, radius_max_pixels=2))
    return out


def cell_polys(cells: np.ndarray) -> list:
    out = []
    for r in pe.cell_boundaries(cells):
        if r[:, 0].max() - r[:, 0].min() > 180:
            r = r.copy()
            r[r[:, 0] < 0, 0] += 360
        out.append(r.tolist())
    return out


with left:
    tab_map, tab_edge = st.tabs(["Bản đồ tổng quan", "Biên (zoom, như Fig. 4)"])
    rng = np.random.default_rng(int(seed))
    with tab_map:
        layers = []
        if show_in or show_bd:
            ci, cb = B["cells"][B["state"] == 1], B["bd"]
            n_all = (len(ci) if show_in else 0) + (len(cb) if show_bd else 0)
            if n_all > MAX_DRAW_CELLS:
                st.warning(f"{n_all:,} ô vượt giới hạn vẽ {MAX_DRAW_CELLS:,}: vẽ mẫu ngẫu nhiên (giảm res để thấy đủ).")
            for on, arr, color, alpha in ((show_in, ci, C_COVER, 60), (show_bd, cb, C_GAP, 110)):
                if on and len(arr):
                    if n_all > MAX_DRAW_CELLS:
                        arr = np.random.default_rng(0).choice(arr, max(1, int(len(arr) * MAX_DRAW_CELLS / n_all)), replace=False)
                    layers.append(pdk.Layer("PolygonLayer", pd.DataFrame({"polygon": cell_polys(arr)}), get_polygon="polygon",
                                            get_fill_color=color + [alpha], get_line_color=color + [200], line_width_min_pixels=0.5,
                                            stroked=True))
        if show_pts:
            samp = rng.choice(len(lon), MAX_MAP_POINTS, replace=False) if len(lon) > MAX_MAP_POINTS else np.arange(len(lon))
            # luôn giữ mọi điểm sai (missed / extra) trong mẫu để lỗi không bị lấy mẫu mất
            bad = np.flatnonzero((cls == 1) | (cls == 2))[:MAX_MAP_POINTS]
            samp = np.union1d(samp, bad)
            layers += point_layers(samp, True)
        layers.append(outline_layer())
        st.pydeck_chart(pdk.Deck(layers=layers, initial_view_state=view_for(*geom.bounds), map_provider="carto", map_style="light"),
                        height=560)
        st.caption(f"Điểm {show_which}: **xanh lục** = matched, **đỏ** = missed (có trong vector, thiếu ở DGGS), **tím** = extra "
                   "(DGGS nói trong, vector nói ngoài), xám = ngoài. Mọi điểm sai đều được vẽ, phần còn lại là mẫu.")

    with tab_edge:
        bad = np.flatnonzero((juh != vec))
        if len(bad):
            g = np.floor(np.c_[lon[bad], lat[bad]] / 0.02).astype(np.int64)
            keys, cnt = np.unique(g, axis=0, return_counts=True)
            kx, ky = keys[np.argmax(cnt)] * 0.02
            frame = (kx - 0.02, ky - 0.02, kx + 0.04, ky + 0.04)
        else:
            c0 = B["bd_ctr"][0] if len(B["bd"]) else np.array([geom.centroid.x, geom.centroid.y])
            frame = (c0[0] - 0.03, c0[1] - 0.03, c0[0] + 0.03, c0[1] + 0.03)
        fx0, fy0, fx1, fy1 = frame
        in_f = (B["bd_ctr"][:, 0] >= fx0) & (B["bd_ctr"][:, 0] <= fx1) & (B["bd_ctr"][:, 1] >= fy0) & (B["bd_ctr"][:, 1] <= fy1)
        cov_b = B["bd"][in_f & B["bd_in"]]
        gap_b = B["bd"][in_f & ~B["bd_in"]]
        layers = []
        if len(cov_b):
            layers.append(pdk.Layer("PolygonLayer", pd.DataFrame({"polygon": cell_polys(cov_b)}), get_polygon="polygon",
                                    get_fill_color=C_COVER + [70], get_line_color=C_COVER + [220], line_width_min_pixels=1, stroked=True))
        if len(gap_b):
            layers.append(pdk.Layer("PolygonLayer", pd.DataFrame({"polygon": cell_polys(gap_b)}), get_polygon="polygon",
                                    get_fill_color=[0, 0, 0, 0], get_line_color=C_GAP + [255], line_width_min_pixels=2.5, stroked=True))
        near = np.flatnonzero((lon >= fx0) & (lon <= fx1) & (lat >= fy0) & (lat <= fy1))[:MAX_MAP_POINTS]
        layers += point_layers(near, True)
        layers.append(outline_layer())
        st.pydeck_chart(pdk.Deck(layers=layers, initial_view_state=view_for(*frame), map_provider="carto", map_style="light"), height=560)
        st.caption("Khung zoom tự chọn quanh nơi Juhász sai dày nhất. **Xanh dương** = ô biên nằm trong phần phủ (tâm ô trong đa giác); "
                   "**viền cam** = ô biên «gap» (tâm ngoài, bị loại khỏi phần phủ → điểm đỏ *missed* nằm ở đây); điểm tím *extra* nằm "
                   "trong ô phủ nhưng ngoài đa giác. Tri-State xử lý cả hai loại ô này bằng kiểm tra hình học nên không sai.")

with st.expander("Chi tiết"):
    info = idx.info(0)
    st.write(pd.DataFrame({
        "chỉ số": ["đỉnh", "ô Cin", "ô Cbound", "ô phủ của Juhász", "ô biên bị loại (gap)", "bộ nhớ chỉ mục Tri-State (MB)"],
        "giá trị": [f"{info['n_vertices']:,}", f"{int((B['state'] == 1).sum()):,}", f"{len(B['bd']):,}", f"{len(B['cover']):,}",
                    f"{int((~B['bd_in']).sum()):,}", f"{info['memory_bytes'] / 1e6:.2f}"],
    }))
    paths = idx.stats()["paths"]
    st.write(pd.DataFrame({"đường đi Tri-State (mẫu 1/32)": list(paths), "số lần": [f"{v:,}" for v in paths.values()]}))
    chk = idx.contains(0, lon[: min(len(lon), 200_000)], lat[: min(len(lat), 200_000)], method="juhasz")
    agree = float((chk == juh[: len(chk)]).mean())
    st.caption(f"Đối chiếu tập kết quả Juhász của app (tâm ô = trung bình đỉnh) với `contains(method='juhasz')` của engine trên "
               f"{len(chk):,} điểm đầu: trùng {agree * 100:.4f}%.")
