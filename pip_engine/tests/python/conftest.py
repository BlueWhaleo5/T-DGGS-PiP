import sys
from pathlib import Path

import numpy as np
import pytest

# pipeline.py và app.py nằm trong python/ (script, không thuộc gói pip_engine)
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))


@pytest.fixture(scope="session")
def shapes():
    """Ba đa giác shapely: có lỗ, multipolygon, và một đa giác chồng lên cái đầu."""
    from shapely.geometry import MultiPolygon, Polygon

    rng = np.random.default_rng(3)
    ang = np.sort(rng.uniform(0, 2 * np.pi, 300))
    r = 2.0 + 0.4 * rng.uniform(-1, 1, 300)
    outer = np.c_[106 + r * np.cos(ang), 16 + r * np.sin(ang)]
    hole = np.c_[106 + 0.5 * np.cos(np.linspace(0, 2 * np.pi, 40, endpoint=False)),
                 16 + 0.5 * np.sin(np.linspace(0, 2 * np.pi, 40, endpoint=False))]
    a = Polygon(outer, [hole])
    b = MultiPolygon([Polygon([(100, 10), (102, 10), (102, 12), (100, 12)]),
                      Polygon([(103, 10), (104, 10), (103.5, 11.5)])])
    c = Polygon([(105, 15), (109, 15), (109, 19), (105, 19)])
    return [a, b, c]


@pytest.fixture(scope="session")
def points():
    rng = np.random.default_rng(5)
    n = 300_000
    return rng.uniform(99, 110, n), rng.uniform(9, 20, n)
