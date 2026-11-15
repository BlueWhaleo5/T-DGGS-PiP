#!/usr/bin/env python3
"""Dữ liệu NYC cho kịch bản join nhiều đa giác (spec §26): bộ mà ACT (Kipf và cộng sự, EDBT 2020) và cộng đồng dùng.

    python tools/export_nyc.py --out ~/pip_data/nyc [--points yellow_2015-01.parquet] [--max-points 12000000]

Đa giác: ba lớp ranh giới của Sở Quy hoạch NYC (dịch vụ ArcGIS công khai, WGS84) — boroughs (5), neighborhoods (NTA 2010) và
census blocks 2010. Mỗi lớp ghi một tệp <tên>.polys:
    <số đa giác>
    rồi mỗi đa giác: <số vòng>, mỗi vòng: <số đỉnh> + các dòng "lon lat" (như tools/polygon_io.hpp; vòng đóng ngầm, quy tắc chẵn-lẻ)
Một feature MultiPolygon thành MỘT đa giác (mọi vòng của mọi phần). Đỉnh trùng liên tiếp và đỉnh đóng vòng bị bỏ.
Điểm: điểm đón khách của taxi vàng (tệp parquet của TLC; các tháng tới 2016-06 còn tọa độ), lọc trong hộp bao của NYC, ghi
points.f64 = [n: uint64][lon: n × float64][lat: n × float64].
"""
from __future__ import annotations

import argparse
import json
import struct
import time
import urllib.parse
import urllib.request
from pathlib import Path

BASE = "https://services5.arcgis.com/GfwWNkhOj9bNBqoJ/arcgis/rest/services/{}/FeatureServer/0/query"
LAYERS = {"boroughs": "NYC_Borough_Boundary", "neighborhoods": "NYC_Neighborhood_Tabulation_Areas_2010",
          "census": "NYC_Census_Blocks_for_2010_US_Census"}
NYC_BBOX = (-74.30, 40.45, -73.65, 40.95)


def fetch(layer: str, offset: int, count: int) -> dict:
    q = urllib.parse.urlencode({"where": "1=1", "outFields": "OBJECTID", "outSR": "4326", "f": "geojson", "orderByFields": "OBJECTID",
                                "resultOffset": offset, "resultRecordCount": count})
    req = urllib.request.Request(BASE.format(layer) + "?" + q, headers={"User-Agent": "Mozilla/5.0"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=120) as r:
                return json.load(r)
        except Exception:  # noqa: BLE001 — mạng chập chờn: thử lại
            if attempt == 4:
                raise
            time.sleep(2 + 2 * attempt)
    raise RuntimeError("unreachable")


def rings_of(geom: dict) -> list[list[tuple[float, float]]]:
    polys = [geom["coordinates"]] if geom["type"] == "Polygon" else geom["coordinates"]
    out = []
    for poly in polys:
        for ring in poly:
            pts = []
            for x, y, *_ in ring:
                if not pts or pts[-1] != (x, y):
                    pts.append((x, y))
            if len(pts) > 1 and pts[0] == pts[-1]:
                pts.pop()
            if len(pts) >= 3:
                out.append(pts)
    return out


def export_layer(name: str, layer: str, out: Path) -> None:
    feats, page = [], 1000
    while True:
        d = fetch(layer, len(feats), page)
        got = d.get("features", [])
        feats += got
        if len(got) < page:
            break
    polys = [r for r in (rings_of(f["geometry"]) for f in feats if f.get("geometry")) if r]
    nv = sum(len(r) for p in polys for r in p)
    with open(out / f"{name}.polys", "w") as f:
        f.write(f"{len(polys)}\n")
        for p in polys:
            f.write(f"{len(p)}\n")
            for r in p:
                f.write(f"{len(r)}\n")
                f.writelines(f"{x!r} {y!r}\n" for x, y in r)
    print(f"{name}: {len(polys)} đa giác, {nv} đỉnh (trung bình {nv / max(len(polys), 1):.1f}), nguồn {layer}")


def export_points(parquet: Path, out: Path, max_points: int) -> None:
    import numpy as np
    import pyarrow.parquet as pq

    cols = pq.ParquetFile(parquet).schema_arrow.names
    lon_c = next(c for c in cols if c.lower() in ("pickup_longitude", "start_lon"))
    lat_c = next(c for c in cols if c.lower() in ("pickup_latitude", "start_lat"))
    t = pq.read_table(parquet, columns=[lon_c, lat_c])
    lon, lat = t[lon_c].to_numpy().astype(np.float64), t[lat_c].to_numpy().astype(np.float64)
    keep = (lon >= NYC_BBOX[0]) & (lon <= NYC_BBOX[2]) & (lat >= NYC_BBOX[1]) & (lat <= NYC_BBOX[3])
    lon, lat = lon[keep][:max_points], lat[keep][:max_points]
    with open(out / "points.f64", "wb") as f:
        f.write(struct.pack("<Q", len(lon)))
        f.write(lon.tobytes())
        f.write(lat.tobytes())
    print(f"points: {len(lon)} điểm đón khách trong hộp bao NYC ({int(keep.sum())} / {len(keep)} dòng hợp lệ), nguồn {parquet.name}")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", type=Path, required=True)
    ap.add_argument("--points", type=Path)
    ap.add_argument("--max-points", type=int, default=12_000_000)
    ap.add_argument("--only", choices=list(LAYERS))
    a = ap.parse_args()
    a.out.mkdir(parents=True, exist_ok=True)
    for name, layer in LAYERS.items():
        if a.only in (None, name):
            export_layer(name, layer, a.out)
    if a.points:
        export_points(a.points, a.out, a.max_points)


if __name__ == "__main__":
    main()
