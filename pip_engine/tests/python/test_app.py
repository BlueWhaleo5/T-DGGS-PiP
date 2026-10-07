"""Pha 6: app Streamlit chạy không lỗi ở mọi kịch bản (AppTest, không cần trình duyệt); Tri-State khớp ST_Intersects (0 missed / 0 extra),
Juhász (tâm ô) thì sai ở biên."""
from pathlib import Path

import pytest

APP = Path(__file__).resolve().parents[2] / "python" / "app.py"
pytest.importorskip("streamlit")
pytest.importorskip("plotly")
pytest.importorskip("shapely")

SCEN = {"global": "On-the-Fly · Global (lưới Fibonacci)", "urban": "On-the-Fly · Urban (hỗn hợp Gauss)",
        "sql": "Pure SQL · DuckDB (h3 + spatial, một CTE)", "l1": "Pre-Indexed · Level 1 (điểm đã mã hóa)",
        "l2": "Pre-Indexed · Level 2 (điểm + phủ ô có sẵn)"}


def metrics(at):
    return {m.label: m.value for m in at.metric}


def triple(s):
    return tuple(int(x.replace(",", "")) for x in s.split(" / "))


@pytest.fixture()
def app():
    from streamlit.testing.v1 import AppTest

    import pipeline as pl

    if not pl.DEFAULT_SHP.exists():
        pytest.skip(f"thiếu shapefile Natural Earth: {pl.DEFAULT_SHP}")
    at = AppTest.from_file(str(APP), default_timeout=400)
    at.run()
    assert not at.exception, at.exception
    return at


def tri_exact(at):
    _, miss, extra = triple(metrics(at)["Tri-State matched / missed / extra"])
    return miss == 0 and extra == 0


def test_default_scenario_and_boundary_points(app):
    assert tri_exact(app)
    app.sidebar.radio[1].set_value("Bám biên").run()  # điểm bám biên: chỗ khó nhất, Juhász sai nhiều
    app.sidebar.slider[0].set_value(7).run()
    assert not app.exception, app.exception
    assert tri_exact(app)
    _, miss, extra = triple(metrics(app)["Juhász matched / missed / extra"])
    assert miss + extra > 0


@pytest.mark.parametrize("scen", ["urban", "l1", "l2"])
def test_other_scenarios(app, scen):
    app.sidebar.radio[0].set_value(SCEN[scen]).run()
    assert not app.exception, app.exception
    assert tri_exact(app)


def test_pure_sql_matches_engine_juhasz_rule(app):
    pytest.importorskip("duckdb")
    app.sidebar.radio[0].set_value(SCEN["global"]).run()
    ref = metrics(app)["Juhász matched / missed / extra"]
    try:
        app.sidebar.radio[0].set_value(SCEN["sql"]).run()
    except Exception as e:  # noqa: BLE001 — extension h3 / spatial cần mạng ở lần đầu
        pytest.skip(f"DuckDB không dùng được: {e}")
    if app.error:
        pytest.skip(f"DuckDB không tải được extension: {app.error[0].value}")
    assert not app.exception, app.exception
    assert metrics(app)["Juhász matched / missed / extra"] == ref  # SQL (polygon_wkt_to_cells) = quy tắc tâm ô của engine
    assert tri_exact(app)
