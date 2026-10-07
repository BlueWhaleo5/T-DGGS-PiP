"""Đọc đa giác về dạng mà PolygonIndex.build nhận: list đa giác, mỗi đa giác là list vòng numpy (k, 2) [lon, lat] float64.

Vòng đóng (đỉnh cuối trùng đỉnh đầu) được bỏ đỉnh cuối; vòng suy biến (< 3 đỉnh) bị bỏ. Multipolygon => MỘT đa giác gồm mọi
vòng của mọi phần (engine dùng quy tắc chẵn-lẻ trên mọi vòng nên phần rời và lỗ đều đúng, giống tools/export_ne.py).
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any, Iterable, Sequence

import numpy as np

Ring = np.ndarray
Polygon = list  # list[Ring]


def _ring(coords: Any) -> Ring | None:
    a = np.asarray(coords, dtype=np.float64)
    if a.ndim != 2 or a.shape[1] < 2:
        raise ValueError(f"vòng phải có dạng (k, 2): nhận {a.shape}")
    a = np.ascontiguousarray(a[:, :2])
    if len(a) > 1 and np.array_equal(a[0], a[-1]):
        a = a[:-1]
    return a if len(a) >= 3 else None


def _polygon(rings: Iterable[Any]) -> Polygon:
    out = [r for r in (_ring(c) for c in rings) if r is not None]
    if not out:
        raise ValueError("đa giác không còn vòng hợp lệ nào (mọi vòng < 3 đỉnh)")
    return out


def _geometry_rings(geom: dict) -> list:
    t = geom.get("type")
    if t == "Polygon":
        return list(geom["coordinates"])
    if t == "MultiPolygon":
        return [ring for part in geom["coordinates"] for ring in part]
    if t == "GeometryCollection":
        return [r for g in geom["geometries"] for r in _geometry_rings(g)]
    raise ValueError(f"kiểu hình học không hỗ trợ: {t}")


def from_geojson(obj: dict, name_key: str | None = None) -> tuple[list[Polygon], list[str]]:
    """FeatureCollection / Feature / Geometry (dict) -> (polygons, names). name_key: thuộc tính dùng làm tên (mặc định: số thứ tự)."""
    if obj.get("type") == "FeatureCollection":
        feats = obj["features"]
    elif obj.get("type") == "Feature":
        feats = [obj]
    else:
        feats = [{"type": "Feature", "geometry": obj, "properties": {}}]
    polys, names = [], []
    for i, f in enumerate(feats):
        if not f.get("geometry"):
            continue
        polys.append(_polygon(_geometry_rings(f["geometry"])))
        props = f.get("properties") or {}
        names.append(str(props.get(name_key, i)) if name_key else str(i))
    return polys, names


def load_geojson(path: str | Path, name_key: str | None = None) -> tuple[list[Polygon], list[str]]:
    with open(path, encoding="utf-8") as f:
        return from_geojson(json.load(f), name_key)


def from_shapely(geoms: Any | Sequence[Any]) -> list[Polygon]:
    """Polygon / MultiPolygon của shapely (một hoặc danh sách) -> polygons."""
    if hasattr(geoms, "geom_type"):
        geoms = [geoms]
    out = []
    for g in geoms:
        parts = list(g.geoms) if g.geom_type == "MultiPolygon" else [g]
        rings = []
        for p in parts:
            rings.append(np.asarray(p.exterior.coords))
            rings.extend(np.asarray(h.coords) for h in p.interiors)
        out.append(_polygon(rings))
    return out


def load_natural_earth(shp: str | Path, codes: Sequence[str] | None = None, key: str = "ADM0_A3",
                       name_field: str = "NAME") -> tuple[list[Polygon], list[str]]:
    """Shapefile Natural Earth (pyshp) -> (polygons, names). codes: lọc theo trường `key` (vd. ADM0_A3 = VNM); None = tất cả."""
    import shapefile  # pyshp

    sf = shapefile.Reader(str(shp), encoding="utf-8")
    fields = [f[0] for f in sf.fields[1:]]
    want = None if codes is None else {c.upper() for c in codes}
    polys, names = [], []
    for sr in sf.iterShapeRecords():
        rec = dict(zip(fields, sr.record))
        code = str(rec.get(key, ""))
        if want is not None and code.upper() not in want:
            continue
        pts, parts = sr.shape.points, list(sr.shape.parts) + [len(sr.shape.points)]
        rings = [pts[parts[k]:parts[k + 1]] for k in range(len(parts) - 1)]
        try:
            polys.append(_polygon(rings))
        except ValueError:
            continue  # bản ghi rỗng / suy biến
        names.append(f"{code} {rec.get(name_field, '')}".strip())
    if codes is not None and not polys:
        raise ValueError(f"không tìm thấy mã nào trong {list(codes)} (trường {key})")
    return polys, names


def load_txt(path: str | Path) -> Polygon:
    """Định dạng text của engine (tools/polygon_io.hpp): "<n_rings>" rồi mỗi vòng "<n>" + n dòng "lon lat"."""
    tok = Path(path).read_text().split()
    pos, nr, rings = 1, int(tok[0]), []
    for _ in range(nr):
        n = int(tok[pos])
        pos += 1
        rings.append(np.array(tok[pos:pos + 2 * n], dtype=np.float64).reshape(n, 2))
        pos += 2 * n
    return _polygon(rings)
