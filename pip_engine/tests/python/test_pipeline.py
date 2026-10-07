"""Pha 6: pipeline.py — làm sạch, join theo lô, ghép kết quả, metric Prometheus (qua HTTP thật)."""
import socket
import urllib.request

import numpy as np
import pandas as pd
import pytest

import pip_engine as pe
import pipeline as pl


def test_clean_points_counts_each_reason():
    df = pd.DataFrame({
        "id": [1, 2, 3, 4, 5, 6, 7, 8, 8],
        "lon": [106.0, np.nan, "x", 200.0, 106.0, np.inf, 106.5, 107.0, 107.0],
        "lat": [16.0, 16.0, 16.0, 16.0, -95.0, 16.0, 16.5, 17.0, 17.0],
    })
    out, rep = pl.clean_points(df)
    assert (rep.rows_in, rep.dropped_nan, rep.dropped_domain, rep.dropped_duplicate, rep.rows_out) == (9, 2, 3, 1, 3)
    assert out["lon"].dtype == np.float64 and out["id"].tolist() == [1, 7, 8]


def test_run_matches_exact_and_exports_metrics(tmp_path, shapes):
    path = tmp_path / "pts.parquet"
    pl.make_sample(path, 40_000, bbox=(99, 9, 110, 20), seed=1)
    polys = (pe.from_shapely(shapes), ["a", "b", "c"])
    m = pl.Metrics()
    res, rep = pl.run(path, polys, res=8, batch=7_000, metrics=m, out=tmp_path / "o.parquet", log=lambda s: None)
    assert rep.clean.dropped_nan > 0 and rep.clean.dropped_domain > 0 and rep.clean.dropped_duplicate > 0
    assert rep.points == rep.clean.rows_out and rep.batches == -(-rep.clean.rows_out // 7_000)
    # kết quả = ground truth chính xác từng đa giác trên dữ liệu đã làm sạch
    clean, _ = pl.clean_points(pd.read_parquet(path))
    idx = pe.PolygonIndex.build(polys[0], 8)
    exp = sorted((int(i), j) for j in range(3)
                 for i in np.flatnonzero(idx.contains(j, clean.lon.to_numpy(), clean.lat.to_numpy(), method="exact")))
    mm = clean.reset_index().merge(res, on=["id", "lon", "lat", "value"])  # merge đổi thứ tự dòng: lấy cả hai cột từ mm
    got = sorted(zip(mm["index"].tolist(), mm["poly_id"].tolist()))
    assert got == exp
    assert res["poly_name"].isin(["a", "b", "c"]).all()
    assert pd.read_parquet(tmp_path / "o.parquet").shape == res.shape
    text = m.text()
    for name in ("pip_points_total", "pip_pairs_total", "pip_throughput_mpts", "pip_latency_seconds_bucket", "pip_stage1_ratio",
                 "pip_fallback_ratio", "pip_etl_step_seconds_bucket", "pip_engine_seconds_total", "pip_rows_dropped_total"):
        assert name in text, name
    assert f"pip_points_total {float(rep.points)}" in text
    assert "pip_sample_mismatch_total 0.0" in text
    # §14: join nhiều luồng (threads=0: mọi luồng phần cứng) cho đúng cùng bảng kết quả
    res_mt, _ = pl.run(path, polys, res=8, batch=7_000, log=lambda s: None, threads=0)
    pd.testing.assert_frame_equal(res_mt, res)


def test_left_join_keeps_every_point_once():
    df = pd.DataFrame({"lon": [100.5, 106.0, 50.0, 108.0], "lat": [11.0, 17.0, 50.0, 18.0]})
    polys = ([[np.array([[100, 10], [102, 10], [102, 12], [100, 12]], float)],
              [np.array([[105, 15], [109, 15], [109, 19], [105, 19]], float)]], ["p", "q"])
    res, _ = pl.run(df, polys, res=6, how="left", log=lambda s: None)
    assert res["poly_id"].tolist() == [0, 1, -1, 1] and res["poly_name"].tolist() == ["p", "q", "", "q"]


def test_metrics_http_endpoint():
    m = pl.Metrics()
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    m.serve(port, addr="127.0.0.1")
    try:
        m.points.inc(5)
        body = urllib.request.urlopen(f"http://127.0.0.1:{port}/metrics", timeout=5).read().decode()
        assert "pip_points_total 5.0" in body
    finally:
        m.shutdown()


def test_unknown_suffix_rejected(tmp_path):
    with pytest.raises(ValueError):
        pl.read_points(tmp_path / "x.xlsx")
