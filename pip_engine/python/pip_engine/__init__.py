"""pip_engine — join điểm-trong-đa-giác CHÍNH XÁC trên chỉ mục Tri-State H3 (Pha 6).

    import numpy as np, pip_engine as pe
    polys, names = pe.load_natural_earth("data/natural_earth/ne_50m_admin_0_countries.shp", ["VNM", "THA"])
    idx = pe.PolygonIndex.build(polys, res=8, names=names)   # res=None: tự chọn res theo mô hình chi phí (expected_points=...)
    pt, poly = idx.join(lon, lat)        # numpy float64 liên tục: không sao chép; GIL được nhả trong lúc join
    idx.stats()                          # bộ đếm: điểm, cặp, tỉ lệ Stage 1 / fallback, thời gian từng bước

Mỗi đa giác là danh sách vòng (k, 2) [lon, lat] độ; mọi vòng xử lý theo quy tắc chẵn-lẻ (vòng trong là lỗ, multipolygon
là các vòng rời nhau). Điểm NaN hoặc ngoài miền lon [-180, 180] × lat [-90, 90] không thuộc đa giác nào.
"""
from ._core import (
    PolygonIndex,
    avx2_supported,
    avx512_supported,
    cell_boundaries,
    contains_oneshot,
    latlng_to_cell,
    simd_level,
    suggest_resolution,
)
from .io import from_geojson, from_shapely, load_geojson, load_natural_earth, load_txt

__version__ = "0.6.0"
__all__ = [
    "PolygonIndex",
    "avx2_supported",
    "avx512_supported",
    "cell_boundaries",
    "contains_oneshot",
    "from_geojson",
    "from_shapely",
    "latlng_to_cell",
    "load_geojson",
    "load_natural_earth",
    "load_txt",
    "simd_level",
    "suggest_resolution",
]
