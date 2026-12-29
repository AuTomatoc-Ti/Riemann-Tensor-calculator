"""Compare the entire connection with the frozen pre-change notebook math."""
from itertools import product

import pytest
import sympy as sp

from riemann_tensor import compute_curvature
from ._notebook_baseline import SOURCE_REVISION, calculate_christoffel_symbols

pytestmark = pytest.mark.regression


@pytest.mark.parametrize("example", ["cartesian", "polar", "sphere"])
def test_original_notebook_entire_christoffel_tensor(example):
    x, y = sp.symbols("x y", real=True)
    r, A = sp.symbols("r A", positive=True)
    theta, phi = sp.symbols("theta phi", real=True)
    cases = {
        "cartesian": (sp.eye(2), (x, y)),
        "polar": (sp.diag(1, r**2), (r, phi)),
        "sphere": (sp.diag(A**2, A**2*sp.sin(theta)**2), (theta, phi)),
    }
    metric, coords = cases[example]
    assert SOURCE_REVISION == "9c883d2e0c30daaf4a3d2275053070d51acacc1c"
    expected = calculate_christoffel_symbols(metric, metric.inv(), coords)
    actual = compute_curvature(metric, coords)["christoffel"]
    assert actual.shape == (2, 2, 2)
    for a, b, c in product(range(2), repeat=3):
        difference = sp.trigsimp(sp.simplify(sp.expand_trig(actual[a, b, c] - expected[a][b, c])))
        assert difference == 0, (example, (a, b, c), actual[a, b, c], expected[a][b, c])
