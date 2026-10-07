#!/usr/bin/env python3
"""ETL điểm -> pip_engine -> DataFrame đã join, kèm metric Prometheus (Pha 6).

    # dữ liệu mẫu có lỗi cố ý (NaN, ngoài miền, trùng lặp) để thử bước làm sạch
    python python/pipeline.py make-sample --out data/sample_points.parquet --n 2000000
    # join với đa giác các nước (Natural Earth), xuất metric ở :8000 cho Prometheus / Grafana (monitoring/)
    python python/pipeline.py run --points data/sample_points.parquet --res 8 --batch 1000000 --out data/joined.parquet
    python python/pipeline.py run --points ... --repeat 0 --sleep 0.5      # chạy lặp mãi (demo dashboard), Ctrl+C để dừng

Các bước (mỗi bước được đo và xuất thành pip_etl_step_seconds{step}): read -> clean -> index -> join (theo lô) -> assemble -> write.
Đầu ra: mỗi cặp (điểm, đa giác) là một dòng gồm các cột gốc của điểm + poly_id + poly_name (how="left": thêm điểm không thuộc
đa giác nào với poly_id = -1). Đa giác có thể chồng nhau nên một điểm có thể ra nhiều dòng.
"""
from __future__ import annotations

import argparse
import os
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable

import numpy as np
import pandas as pd

import pip_engine as pe

ROOT = Path(__file__).resolve().parents[1]


def _find_ne_shp() -> Path:
    """Shapefile Natural Earth 50m: biến môi trường PIP_NE_SHP, rồi data/ cạnh repo, rồi cây Windows nhìn từ WSL (/mnt/d/...)."""
    name = Path("data") / "natural_earth" / "ne_50m_admin_0_countries.shp"
    cands = [Path(os.environ["PIP_NE_SHP"])] if os.environ.get("PIP_NE_SHP") else []
    cands += [ROOT.parent / name, ROOT / name, Path("/mnt/d/Code/T-DGGS-PiP") / name]
    return next((c for c in cands if c.exists()), cands[0])


DEFAULT_SHP = _find_ne_shp()
ASEAN = ["VNM", "THA", "LAO", "KHM", "MMR", "MYS", "SGP", "IDN", "PHL", "BRN", "TLS"]
STEPS = ("read", "clean", "index", "join", "assemble", "write")


# ------------------------------------------------------------------------------------------------------------ metric
class Metrics:
    """Metric Prometheus của pipeline trong một registry riêng (tạo nhiều Pipeline trong cùng tiến trình không bị trùng tên)."""

    LAT_BUCKETS = (0.001, 0.0025, 0.005, 0.01, 0.025, 0.05, 0.1, 0.25, 0.5, 1.0, 2.5, 5.0, 10.0)

    def __init__(self) -> None:
        from prometheus_client import CollectorRegistry, Counter, Gauge, Histogram

        r = self.registry = CollectorRegistry()
        self.points = Counter("pip_points", "Điểm đã đưa vào join (sau làm sạch)", registry=r)
        self.pairs = Counter("pip_pairs", "Cặp (điểm, đa giác) kết quả", registry=r)
        self.batches = Counter("pip_batches", "Số lô đã join", registry=r)
        self.dropped = Counter("pip_rows_dropped", "Dòng bị loại khi làm sạch", ["reason"], registry=r)
        self.throughput = Gauge("pip_throughput_mpts", "Thông lượng join của lô gần nhất (triệu điểm/giây)", registry=r)
        self.latency = Histogram("pip_latency_seconds", "Thời gian join một lô", buckets=self.LAT_BUCKETS, registry=r)
        self.stage1 = Gauge("pip_stage1_ratio", "Tỉ lệ Stage 1 phân định trong truy vấn ô biên (mẫu, lô gần nhất)", registry=r)
        self.fallback = Gauge("pip_fallback_ratio", "Tỉ lệ truy vấn rơi về exact toàn đa giác (mẫu, lô gần nhất)", registry=r)
        self.enc_fallback = Gauge("pip_encode_fallback_ratio", "Tỉ lệ điểm encoder phải gọi libh3 (lô gần nhất)", registry=r)
        self.mismatch = Counter("pip_sample_mismatch", "Mẫu tự kiểm tra: đường nhanh khác đường có QueryPath (mong đợi 0)",
                                registry=r)
        self.step = Histogram("pip_etl_step_seconds", "Thời gian từng bước ETL", ["step"],
                              buckets=(0.01, 0.05, 0.1, 0.25, 0.5, 1, 2.5, 5, 10, 30, 60, 120), registry=r)
        self.engine = Counter("pip_engine_seconds", "Thời gian trong engine theo bước (lọc hộp bao, mã hóa H3, truy vấn, mẫu); "
                              "khi join chạy nhiều luồng là tổng thời gian của các luồng",
                              ["step"], registry=r)
        self.batch_points = Gauge("pip_batch_points", "Số điểm của lô gần nhất", registry=r)
        self.index_info = Gauge("pip_index_polygons", "Số đa giác trong chỉ mục", ["res", "simd"], registry=r)
        self._server = None

    def serve(self, port: int, addr: str = "0.0.0.0") -> None:
        from prometheus_client import start_http_server

        self._server = start_http_server(port, addr=addr, registry=self.registry)

    def shutdown(self) -> None:
        if self._server is not None:
            server, thread = self._server
            server.shutdown()
            thread.join(timeout=5)
            self._server = None

    def text(self) -> str:
        from prometheus_client import generate_latest

        return generate_latest(self.registry).decode()


@dataclass
class CleanReport:
    rows_in: int = 0
    dropped_nan: int = 0
    dropped_domain: int = 0
    dropped_duplicate: int = 0
    rows_out: int = 0


@dataclass
class RunReport:
    clean: CleanReport = field(default_factory=CleanReport)
    steps: dict = field(default_factory=dict)  # bước -> giây (cộng dồn qua các lần lặp)
    batches: int = 0
    points: int = 0
    pairs: int = 0
    engine: dict = field(default_factory=dict)  # index.stats() cuối cùng


# ------------------------------------------------------------------------------------------------------------ các bước
def read_points(path: str | Path, columns: list[str] | None = None) -> pd.DataFrame:
    p = Path(path)
    if p.suffix.lower() in (".parquet", ".pq"):
        return pd.read_parquet(p, columns=columns)
    if p.suffix.lower() in (".csv", ".txt", ".gz"):
        try:
            return pd.read_csv(p, usecols=columns, engine="pyarrow")
        except (ImportError, ValueError):
            return pd.read_csv(p, usecols=columns)
    raise ValueError(f"định dạng không hỗ trợ: {p.suffix} (dùng .csv hoặc .parquet)")


def clean_points(df: pd.DataFrame, lon_col: str = "lon", lat_col: str = "lat",
                 dedup: list[str] | None = None) -> tuple[pd.DataFrame, CleanReport]:
    """Loại (theo thứ tự) dòng có lon/lat NaN hoặc không phải số, dòng ngoài miền lon [-180, 180] × lat [-90, 90] (kể cả ±inf),
    rồi dòng trùng lặp (mặc định: trùng trên mọi cột; giữ dòng đầu). lon/lat được ép về float64 liên tục để join không sao chép."""
    rep = CleanReport(rows_in=len(df))
    lon = pd.to_numeric(df[lon_col], errors="coerce").to_numpy(np.float64)
    lat = pd.to_numeric(df[lat_col], errors="coerce").to_numpy(np.float64)
    nan = np.isnan(lon) | np.isnan(lat)
    with np.errstate(invalid="ignore"):
        dom = ~nan & ~((lon >= -180) & (lon <= 180) & (lat >= -90) & (lat <= 90))
    keep = ~(nan | dom)
    rep.dropped_nan, rep.dropped_domain = int(nan.sum()), int(dom.sum())
    out = df.loc[keep].copy()
    out[lon_col], out[lat_col] = lon[keep], lat[keep]
    # Trùng lặp CHÍNH XÁC nhưng nhanh: băm từng dòng (vector hóa), chỉ những dòng chung giá trị băm với dòng khác mới được so
    # sánh đầy đủ bằng duplicated(). Dòng trùng thật luôn chung băm; va chạm băm bị loại ở bước so sánh đầy đủ. Kết quả giống hệt
    # out.duplicated(subset, keep="first") nhưng nhanh hơn ~4 lần (2M dòng: 0.35 s so với 1.49 s — spec §11.6).
    cols = list(dedup) if dedup is not None else list(out.columns)
    h = pd.util.hash_pandas_object(out[cols], index=False).to_numpy()
    cand = pd.Series(h).duplicated(keep=False).to_numpy()
    dup = np.zeros(len(out), dtype=bool)
    if cand.any():
        dup[np.flatnonzero(cand)] = out.loc[cand, cols].duplicated(keep="first").to_numpy()
    rep.dropped_duplicate = int(dup.sum())
    if rep.dropped_duplicate:
        out = out.loc[~dup]
    out = out.reset_index(drop=True)
    rep.rows_out = len(out)
    return out, rep


def join_points(index: pe.PolygonIndex, df: pd.DataFrame, lon_col: str = "lon", lat_col: str = "lat",
                batch: int = 1_000_000, metrics: Metrics | None = None, sleep: float = 0.0,
                on_batch: Callable[[int, int, float], None] | None = None) -> tuple[np.ndarray, np.ndarray]:
    """Join theo lô; trả (chỉ số dòng của df, poly_id). Mảng lon/lat là view liên tục của cột float64 => không sao chép."""
    lon = np.ascontiguousarray(df[lon_col].to_numpy(np.float64))
    lat = np.ascontiguousarray(df[lat_col].to_numpy(np.float64))
    pts, polys = [], []
    for b in range(0, len(lon), batch):
        e = min(len(lon), b + batch)
        before = index.stats()
        t0 = time.perf_counter()
        pt, poly = index.join(lon[b:e], lat[b:e])
        dt = time.perf_counter() - t0
        pts.append(pt + b)
        polys.append(poly)
        if metrics is not None:
            _observe_batch(metrics, before, index.stats(), e - b, len(pt), dt)
        if on_batch is not None:
            on_batch(e - b, len(pt), dt)
        if sleep > 0:
            time.sleep(sleep)
    if not pts:
        return np.empty(0, np.int64), np.empty(0, np.int32)
    return np.concatenate(pts), np.concatenate(polys)


def _observe_batch(m: Metrics, s0: dict, s1: dict, n: int, pairs: int, dt: float) -> None:
    d = {k: s1[k] - s0[k] for k in s1 if isinstance(s1[k], (int, float)) and not k.endswith("ratio") and k != "throughput_mpts"}
    paths = {k: s1["paths"][k] - s0["paths"][k] for k in s1["paths"]}
    s1n, s2n = paths["stage1_in"] + paths["stage1_out"], paths["stage2"]
    m.points.inc(n)
    m.pairs.inc(pairs)
    m.batches.inc()
    m.batch_points.set(n)
    m.latency.observe(dt)
    m.throughput.set(n / dt / 1e6 if dt > 0 else 0.0)
    if s1n + s2n:
        m.stage1.set(s1n / (s1n + s2n))
    if d["sampled"]:
        m.fallback.set((paths["fallback"] + paths["box_violation"]) / d["sampled"])
    if d["encoded"]:
        m.enc_fallback.set(d["encode_fallback"] / d["encoded"])
    if d["sample_mismatch"]:
        m.mismatch.inc(d["sample_mismatch"])
    for step in ("filter", "encode", "query", "sample"):
        m.engine.labels(step).inc(max(0.0, d[f"seconds_{step}"]))


def assemble(df: pd.DataFrame, pt: np.ndarray, poly: np.ndarray, names: list[str], how: str = "inner") -> pd.DataFrame:
    """DataFrame kết quả: dòng điểm (theo pt) + poly_id + poly_name; how="left" thêm điểm không thuộc đa giác nào (poly_id -1)."""
    order = np.lexsort((poly, pt))  # sắp theo điểm rồi theo đa giác: đầu ra tất định, dễ đọc
    pt, poly = pt[order], poly[order]
    if how == "left":
        miss = np.setdiff1d(np.arange(len(df), dtype=np.int64), pt, assume_unique=False)
        pt = np.concatenate([pt, miss])
        poly = np.concatenate([poly, np.full(len(miss), -1, np.int32)])
        order = np.lexsort((poly, pt))
        pt, poly = pt[order], poly[order]
    elif how != "inner":
        raise ValueError("how phải là 'inner' hoặc 'left'")
    out = df.iloc[pt].reset_index(drop=True)
    out["poly_id"] = poly
    name_arr = np.asarray(names + [""], dtype=object)  # -1 -> chuỗi rỗng
    out["poly_name"] = name_arr[poly]
    return out


def load_polygons(spec: str | None, codes: list[str] | None) -> tuple[list, list[str]]:
    """spec: .shp (Natural Earth, lọc theo codes), .geojson/.json, hoặc danh sách .txt (định dạng engine) ngăn cách bởi dấu phẩy."""
    if spec is None:
        spec = str(DEFAULT_SHP)
    p = Path(spec.split(",")[0])
    if p.suffix.lower() == ".shp":
        return pe.load_natural_earth(p, codes)
    if p.suffix.lower() in (".geojson", ".json"):
        return pe.load_geojson(p, name_key=None)
    if p.suffix.lower() == ".txt":
        files = [Path(s) for s in spec.split(",")]
        return [pe.load_txt(f) for f in files], [f.stem for f in files]
    raise ValueError(f"không đọc được đa giác từ {spec}")


# ------------------------------------------------------------------------------------------------------------ chạy
class Timer:
    def __init__(self, report: RunReport, metrics: Metrics | None):
        self.report, self.metrics = report, metrics

    def __call__(self, step: str):
        timer = self

        class _Ctx:
            def __enter__(self):
                self.t0 = time.perf_counter()

            def __exit__(self, *exc):
                dt = time.perf_counter() - self.t0
                timer.report.steps[step] = timer.report.steps.get(step, 0.0) + dt
                if timer.metrics is not None:
                    timer.metrics.step.labels(step).observe(dt)

        return _Ctx()


def run(points: str | Path | pd.DataFrame, polygons: tuple[list, list[str]], res: int = 8, batch: int = 1_000_000,
        lon_col: str = "lon", lat_col: str = "lat", how: str = "inner", out: str | Path | None = None,
        metrics: Metrics | None = None, repeat: int = 1, sleep: float = 0.0, dedup: list[str] | None = None,
        log: Callable[[str], None] | None = None, threads: int = 1) -> tuple[pd.DataFrame, RunReport]:
    log = log or (lambda s: print(s, flush=True))  # xả ngay: log vẫn còn khi tiến trình bị dừng giữa chừng
    rep = RunReport()
    tm = Timer(rep, metrics)
    with tm("read"):
        df = points if isinstance(points, pd.DataFrame) else read_points(points)
    with tm("clean"):
        df, rep.clean = clean_points(df, lon_col, lat_col, dedup)
    if metrics is not None:
        metrics.dropped.labels("nan").inc(rep.clean.dropped_nan)
        metrics.dropped.labels("domain").inc(rep.clean.dropped_domain)
        metrics.dropped.labels("duplicate").inc(rep.clean.dropped_duplicate)
    log(f"đọc {rep.clean.rows_in:,} dòng; loại NaN {rep.clean.dropped_nan:,}, ngoài miền {rep.clean.dropped_domain:,}, "
        f"trùng {rep.clean.dropped_duplicate:,} -> {rep.clean.rows_out:,} điểm")
    polys, names = polygons
    with tm("index"):
        index = pe.PolygonIndex.build(polys, res, names=names, query_threads=threads)
    if metrics is not None:
        metrics.index_info.labels(str(res), index.simd).set(len(index))
    log(f"chỉ mục: {len(index)} đa giác, res {res}, SIMD {index.simd}, dựng {index.build_seconds:.2f} s, "
        f"{index.memory_bytes / 1e6:.1f} MB; join {'mọi luồng phần cứng' if threads == 0 else f'{threads} luồng'}")
    k = 0
    result = pd.DataFrame()
    while repeat <= 0 or k < repeat:
        nb = (len(df) + batch - 1) // batch
        t0 = time.perf_counter()
        pt, poly = join_points(index, df, lon_col, lat_col, batch, metrics, sleep)
        dt = time.perf_counter() - t0 - sleep * nb  # không tính thời gian nghỉ giữa các lô (chế độ demo)
        rep.steps["join"] = rep.steps.get("join", 0.0) + dt
        if metrics is not None:
            metrics.step.labels("join").observe(dt)
        rep.batches += nb
        rep.points += len(df)
        rep.pairs += len(pt)
        with tm("assemble"):
            result = assemble(df, pt, poly, list(names), how)
        k += 1
        if repeat != 1:
            log(f"  lượt {k}: {len(pt):,} cặp")
    rep.engine = index.stats()
    if out is not None:
        with tm("write"):
            o = Path(out)
            o.parent.mkdir(parents=True, exist_ok=True)
            result.to_parquet(o, index=False) if o.suffix.lower() in (".parquet", ".pq") else result.to_csv(o, index=False)
    s = rep.engine
    log(f"join {rep.points:,} điểm -> {rep.pairs:,} cặp; engine {s['throughput_mpts']:.1f} Mpts/s "
        f"(lọc {s['seconds_filter']:.2f} s, mã hóa {s['seconds_encode']:.2f} s, truy vấn {s['seconds_query']:.2f} s), "
        f"Stage 1 {s['stage1_ratio']:.3f}, fallback {s['fallback_ratio']:.2e}, tự kiểm lệch {s['sample_mismatch']}")
    log("thời gian từng bước: " + ", ".join(f"{k} {v:.2f} s" for k, v in rep.steps.items()))
    return result, rep


def make_sample(out: str | Path, n: int, bbox=(92.0, -11.0, 141.0, 28.5), seed: int = 7, dirty: float = 0.002) -> pd.DataFrame:
    """Điểm đều trong hộp bao (mặc định: Đông Nam Á) + một phần nhỏ dòng lỗi cố ý: NaN, ngoài miền, chuỗi không phải số
    (thành NaN khi ép kiểu) và dòng trùng lặp — để bước làm sạch có việc làm."""
    rng = np.random.default_rng(seed)
    lon = rng.uniform(bbox[0], bbox[2], n)
    lat = rng.uniform(bbox[1], bbox[3], n)
    df = pd.DataFrame({"id": np.arange(n, dtype=np.int64), "lon": lon, "lat": lat,
                       "value": rng.gamma(2.0, 10.0, n).round(2)})
    k = max(1, int(n * dirty))
    idx = rng.choice(n, 3 * k, replace=False)
    df.loc[idx[:k], "lat"] = np.nan
    df.loc[idx[k:2 * k], "lon"] = rng.uniform(181, 360, k)
    df.loc[idx[2 * k:], "lat"] = rng.uniform(-200, -91, k)
    dup = df.sample(n=k, random_state=seed)
    df = pd.concat([df, dup], ignore_index=True)
    o = Path(out)
    o.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(o, index=False) if o.suffix.lower() in (".parquet", ".pq") else df.to_csv(o, index=False)
    return df


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="đọc -> làm sạch -> join -> ghi")
    r.add_argument("--points", required=True)
    r.add_argument("--polygons", default=None, help=".shp Natural Earth (mặc định ne_50m), .geojson, hoặc a.txt,b.txt")
    r.add_argument("--codes", default=",".join(ASEAN), help="mã ADM0_A3 khi đọc .shp; 'all' = mọi nước")
    r.add_argument("--res", type=int, default=8)
    r.add_argument("--batch", type=int, default=1_000_000)
    r.add_argument("--threads", type=int, default=0, help="số luồng của join (0 = mọi luồng phần cứng, 1 = một luồng như trước)")
    r.add_argument("--lon-col", default="lon")
    r.add_argument("--lat-col", default="lat")
    r.add_argument("--how", choices=["inner", "left"], default="inner")
    r.add_argument("--dedup", default=None, help="cột xét trùng lặp, ngăn cách dấu phẩy (mặc định: mọi cột)")
    r.add_argument("--out", default=None)
    r.add_argument("--metrics-port", type=int, default=8000, help="0 = không mở HTTP metric")
    r.add_argument("--repeat", type=int, default=1, help="số lượt join lặp lại (0 = mãi mãi, cho demo dashboard)")
    r.add_argument("--sleep", type=float, default=0.0, help="nghỉ giữa các lô (giây)")
    r.add_argument("--keep-alive", type=float, default=0.0, help="giữ HTTP metric thêm N giây sau khi xong")
    s = sub.add_parser("make-sample", help="sinh file điểm mẫu có dòng lỗi cố ý")
    s.add_argument("--out", required=True)
    s.add_argument("--n", type=int, default=2_000_000)
    s.add_argument("--seed", type=int, default=7)
    a = ap.parse_args(argv)

    if a.cmd == "make-sample":
        df = make_sample(a.out, a.n, seed=a.seed)
        print(f"đã ghi {len(df):,} dòng vào {a.out}")
        return 0

    codes = None if a.codes.lower() == "all" else [c.strip() for c in a.codes.split(",") if c.strip()]
    polygons = load_polygons(a.polygons, codes)
    metrics = Metrics()
    if a.metrics_port:
        metrics.serve(a.metrics_port)
        print(f"metric Prometheus: http://localhost:{a.metrics_port}/metrics", flush=True)
    try:
        _, rep = run(a.points, polygons, a.res, a.batch, a.lon_col, a.lat_col, a.how, a.out, metrics, a.repeat, a.sleep,
                     a.dedup.split(",") if a.dedup else None, threads=a.threads)
        if a.keep_alive > 0:
            time.sleep(a.keep_alive)
    except KeyboardInterrupt:
        print("dừng theo yêu cầu")
    finally:
        metrics.shutdown()
    return 0


if __name__ == "__main__":
    sys.exit(main())
