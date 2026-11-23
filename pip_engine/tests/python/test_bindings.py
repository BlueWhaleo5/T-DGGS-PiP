"""Pha 6: module pip_engine (pybind11). Kết quả phải trùng shapely và ground truth chính xác; GIL được nhả; lỗi đầu vào rõ ràng."""
import json
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pytest
import shapely

import pip_engine as pe


@pytest.fixture(scope="module")
def index(shapes):
    return pe.PolygonIndex.build(pe.from_shapely(shapes), 9, names=["a", "b", "c"])


def expected_pairs(shapes, lon, lat):
    pts, polys = [], []
    for j, g in enumerate(shapes):
        inside = np.flatnonzero(shapely.contains_xy(g, lon, lat))
        pts.append(inside)
        polys.append(np.full(len(inside), j))
    pt, poly = np.concatenate(pts), np.concatenate(polys)
    o = np.lexsort((poly, pt))
    return pt[o], poly[o]


def sorted_pairs(pt, poly):
    o = np.lexsort((poly, pt))
    return pt[o], poly[o]


def test_import_and_capabilities():
    assert pe.simd_level() in {"scalar", "avx2", "avx512"}
    assert pe.avx2_supported() or pe.simd_level() == "scalar"
    assert pe.__version__ == "0.6.0"


def test_join_matches_shapely_and_exact(index, shapes, points):
    lon, lat = points
    pt, poly = index.join(lon, lat)
    assert pt.dtype == np.int64 and poly.dtype == np.int32
    got = sorted_pairs(pt, poly)
    exp = expected_pairs(shapes, lon, lat)
    np.testing.assert_array_equal(got[0], exp[0])
    np.testing.assert_array_equal(got[1], exp[1])
    for j in range(len(index)):
        np.testing.assert_array_equal(index.contains(j, lon, lat), index.contains(j, lon, lat, method="exact"))
    s = index.stats()
    assert s["sample_mismatch"] == 0 and s["paths"]["box_violation"] == 0
    assert s["pairs"] == len(pt) and s["points"] == len(lon)


def test_layouts_agree(shapes, points):
    """Ba bố cục kho ô biên (fast / compact / succinct, §21) cho cùng cặp join; succinct nhỏ nhất."""
    lon, lat = points
    # so bộ nhớ các bố cục trên cùng đường (chỉ mục riêng từng đa giác); bảng ô chung (§28) kiểm riêng ở dưới
    idx = {name: pe.PolygonIndex.build(pe.from_shapely(shapes), 9, layout=name, shared=False) for name in ("fast", "compact", "succinct")}
    assert not idx["succinct"].shared
    ref = sorted_pairs(*idx["fast"].join(lon, lat))
    for name in ("compact", "succinct"):
        got = sorted_pairs(*idx[name].join(lon, lat))
        np.testing.assert_array_equal(got[0], ref[0])
        np.testing.assert_array_equal(got[1], ref[1])
    assert idx["succinct"].memory_bytes < idx["compact"].memory_bytes < idx["fast"].memory_bytes
    sh = pe.PolygonIndex.build(pe.from_shapely(shapes), 9)
    assert sh.shared
    got = sorted_pairs(*sh.join(lon, lat))
    np.testing.assert_array_equal(got[0], ref[0])
    np.testing.assert_array_equal(got[1], ref[1])


def test_output_is_zero_copy_and_strided_input_works(index, points):
    lon, lat = points
    pt, _ = index.join(lon, lat)
    assert not pt.flags.owndata and pt.base is not None  # numpy bọc vùng nhớ C++ (capsule), không sao chép
    both = np.stack([lon, lat], axis=1)  # cột không liên tục => pybind11 chuyển đổi (có sao chép) nhưng kết quả phải như cũ
    pt2, poly2 = index.join(both[:, 0], both[:, 1])
    np.testing.assert_array_equal(sorted_pairs(pt2, poly2)[0], sorted_pairs(*index.join(lon, lat))[0])


def test_invalid_points_are_ignored(index):
    lon = np.array([np.nan, 106.0, 200.0, -181.0, np.inf, 106.0])
    lat = np.array([16.0, np.nan, 16.0, 16.0, 16.0, 95.0])
    index.reset_stats()
    pt, poly = index.join(lon, lat)
    assert len(pt) == 0
    assert index.stats()["points_invalid"] == 6
    for method in ("tristate", "exact", "juhasz"):
        assert not index.contains(0, lon, lat, method=method).any()


def test_gil_released_concurrent_joins_agree(index, points):
    lon, lat = points
    ref = sorted_pairs(*index.join(lon, lat))
    with ThreadPoolExecutor(4) as ex:
        outs = list(ex.map(lambda _: sorted_pairs(*index.join(lon, lat)), range(8)))
    for o in outs:
        np.testing.assert_array_equal(o[0], ref[0])
        np.testing.assert_array_equal(o[1], ref[1])


def test_internal_threads_give_identical_output(index, shapes, points):
    """§14: join / contains chạy nhiều luồng bên trong cho kết quả (cả THỨ TỰ cặp) giống hệt một luồng."""
    lon, lat = points
    ref = index.join(lon, lat, threads=1)
    for t in (0, 2, 7):
        got = index.join(lon, lat, threads=t)
        np.testing.assert_array_equal(got[0], ref[0])
        np.testing.assert_array_equal(got[1], ref[1])
    for method in ("tristate", "exact", "juhasz"):
        np.testing.assert_array_equal(index.contains(1, lon, lat, method=method, threads=0),
                                      index.contains(1, lon, lat, method=method, threads=1))
    assert index.query_threads == 1  # mặc định giữ hành vi một luồng
    idx_all = pe.PolygonIndex.build(pe.from_shapely(shapes), 9, query_threads=0)
    assert idx_all.query_threads == 0
    got = idx_all.join(lon, lat)
    np.testing.assert_array_equal(got[0], ref[0])
    np.testing.assert_array_equal(got[1], ref[1])
    with pytest.raises(TypeError):
        index.join(lon, lat, threads=-1)


def test_juhasz_is_not_exact_near_boundaries(index, shapes):
    ring = np.asarray(shapes[0].exterior.coords)[:-1]
    rng = np.random.default_rng(9)
    t = rng.uniform(0, 1, (len(ring), 50))
    nxt = np.roll(ring, -1, axis=0)
    p = ring[:, None, :] + t[..., None] * (nxt - ring)[:, None, :] + rng.normal(0, 1e-3, (len(ring), 50, 2))
    lon, lat = p[..., 0].ravel(), p[..., 1].ravel()
    exact = index.contains(0, lon, lat, method="exact")
    np.testing.assert_array_equal(index.contains(0, lon, lat), exact)
    assert (index.contains(0, lon, lat, method="juhasz") != exact).sum() > 0


def test_info_cells_and_boundaries(index):
    inf = index.info(0)
    assert inf["name"] == "a" and inf["n_rings"] == 2 and inf["n_boundary"] > 0
    cells, state = index.cells(0)
    assert cells.dtype == np.uint64 and set(np.unique(state)) <= {1, 2}
    assert (state == 2).sum() == inf["n_boundary"] and (state == 1).sum() == inf["n_interior"]
    rings = pe.cell_boundaries(cells[:5])
    assert all(r.shape in ((5, 2), (6, 2)) for r in rings)
    c = pe.latlng_to_cell(np.array([105.85]), np.array([21.03]), 9)
    assert c.dtype == np.uint64 and (int(c[0]) >> 52) & 0xF == 9  # trường res trong cell id H3


def test_input_errors(shapes, points):
    lon, lat = points
    polys = pe.from_shapely(shapes)
    with pytest.raises(ValueError):
        pe.PolygonIndex.build([], 8)
    with pytest.raises(ValueError):
        pe.PolygonIndex.build([[np.zeros((4, 3))]], 8)
    with pytest.raises(ValueError):
        pe.PolygonIndex.build(polys, 8, layout="nope")
    with pytest.raises(ValueError):
        pe.PolygonIndex.build(polys, 8, names=["x"])
    with pytest.raises(ValueError):
        pe.PolygonIndex.build([[np.array([[0.0, 0.0], [1.0, 0.0], [np.nan, 1.0]])]], 8)
    idx = pe.PolygonIndex.build(polys[:1], 7)
    with pytest.raises(ValueError):
        idx.join(lon, lat[:-1])
    with pytest.raises(ValueError):
        idx.join(np.zeros((2, 2)), np.zeros((2, 2)))
    with pytest.raises(IndexError):
        idx.contains(5, lon, lat)
    with pytest.raises(ValueError):
        idx.contains(0, lon, lat, method="nope")


def test_io_helpers(tmp_path):
    gj = {"type": "FeatureCollection", "features": [
        {"type": "Feature", "properties": {"name": "sq"},
         "geometry": {"type": "Polygon", "coordinates": [[[0, 0], [2, 0], [2, 2], [0, 2], [0, 0]],
                                                          [[0.5, 0.5], [1.5, 0.5], [1.5, 1.5], [0.5, 1.5], [0.5, 0.5]]]}},
        {"type": "Feature", "properties": {"name": "multi"},
         "geometry": {"type": "MultiPolygon", "coordinates": [[[[3, 0], [4, 0], [4, 1], [3, 0]]], [[[5, 0], [6, 0], [6, 1], [5, 0]]]]}},
    ]}
    p = tmp_path / "x.geojson"
    p.write_text(json.dumps(gj))
    polys, names = pe.load_geojson(p, name_key="name")
    assert names == ["sq", "multi"]
    assert [len(r) for r in polys[0]] == [4, 4]  # đỉnh đóng đã bỏ
    assert len(polys[1]) == 2
    idx = pe.PolygonIndex.build(polys, 6, names=names)
    pt, poly = idx.join(np.array([1.0, 0.25, 3.8, 5.8]), np.array([1.0, 0.25, 0.2, 0.2]))
    assert sorted(zip(pt.tolist(), poly.tolist())) == [(1, 0), (2, 1), (3, 1)]  # (1,1) nằm trong lỗ
    t = tmp_path / "x.txt"
    t.write_text("1\n4\n0 0\n2 0\n2 2\n0 2\n")
    assert pe.load_txt(t)[0].shape == (4, 2)


def test_join_with_precomputed_cells_is_identical(index, points):
    lon, lat = points
    cells = pe.latlng_to_cell(lon, lat, index.res)
    a = index.join(lon, lat)
    b = index.join(lon, lat, cells=cells)
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    c = index.join(lon, lat, cells=cells, threads=4)  # đường đa luồng cũng dùng ô mã sẵn
    assert np.array_equal(a[0], c[0]) and np.array_equal(a[1], c[1])
    index.reset_stats()
    index.join(lon, lat, cells=cells)
    assert index.stats()["encoded"] == 0  # không mã hóa lại


def test_join_precomputed_cells_validation(index, points):
    lon, lat = points
    lon, lat = lon[:1000], lat[:1000]
    with pytest.raises(ValueError, match="độ phân giải"):
        index.join(lon, lat, cells=pe.latlng_to_cell(lon, lat, index.res + 1))
    with pytest.raises(ValueError, match="cùng độ dài"):
        index.join(lon, lat, cells=pe.latlng_to_cell(lon, lat, index.res)[:10])


def test_auto_resolution_and_oneshot_are_exact(shapes, points):
    """§27 (2D): res=None chọn res bằng mô hình chi phí; contains_oneshot (cả đường pip lẫn index) trùng shapely."""
    lon, lat = points
    polys = pe.from_shapely(shapes)
    idx = pe.PolygonIndex.build(polys, None, expected_points=len(lon))
    assert 2 <= idx.res <= 12
    assert idx.res == pe.suggest_resolution(polys, expected_points=len(lon))["res"]
    exp = expected_pairs(shapes, lon, lat)
    got = sorted_pairs(*idx.join(lon, lat))
    np.testing.assert_array_equal(got[0], exp[0])
    np.testing.assert_array_equal(got[1], exp[1])
    small = pe.suggest_resolution(polys[:1], expected_points=100)
    big = pe.suggest_resolution(polys[:1], expected_points=1e9)
    assert small["res"] <= big["res"] and big["build_seconds"] > 0
    paths = set()
    for n in (200, len(lon)):  # ít điểm: kiểm exact trực tiếp; nhiều điểm: dựng lưới
        for threads in (1, 4):
            mask, info = pe.contains_oneshot(polys[0], lon[:n], lat[:n], threads=threads)
            assert mask.dtype == np.bool_
            np.testing.assert_array_equal(mask, shapely.contains_xy(shapes[0], lon[:n], lat[:n]))
            paths.add(info["path"])
    assert paths == {"pip", "index"}
    with pytest.raises(ValueError):
        pe.PolygonIndex.build(polys, 16)
