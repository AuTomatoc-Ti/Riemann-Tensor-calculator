"""Analytic geometry checks, adapted from the pre-package curvature tests."""
from itertools import product

import pytest
import sympy as sp

from riemann_tensor import clean, compute_curvature, lower_riemann


def assert_symbolic_equal(actual, expected):
    """Compare mathematical values, not expression tree/trigonometric spelling."""
    difference = sp.trigsimp(sp.simplify(sp.expand_trig(sp.sympify(actual) - expected)))
    assert difference == 0, (actual, expected, difference)


def assert_zero_tensor(tensor):
    for index in product(*(range(size) for size in tensor.shape)):
        assert_symbolic_equal(tensor[index], 0)


def assert_matrix_equal(actual, expected):
    assert actual.shape == expected.shape
    for index in product(*(range(size) for size in actual.shape)):
        assert_symbolic_equal(actual[index], expected[index])


def test_cartesian_plane():
    x, y = sp.symbols("x y", real=True)
    out = compute_curvature(sp.eye(2), (x, y))
    assert set(out) == {"coords", "metric", "inverse_metric", "christoffel", "riemann", "ricci", "scalar", "einstein"}
    assert tuple(out["coords"]) == (x, y)
    assert_matrix_equal(out["metric"], sp.eye(2))
    assert_matrix_equal(out["inverse_metric"], sp.eye(2))
    assert isinstance(out["christoffel"], sp.NDimArray)
    assert isinstance(out["riemann"], sp.NDimArray)
    assert out["christoffel"].shape == (2, 2, 2)
    assert out["riemann"].shape == (2, 2, 2, 2)
    assert isinstance(out["scalar"], sp.Expr)
    assert_zero_tensor(out["christoffel"])
    assert_zero_tensor(out["riemann"])
    assert_matrix_equal(out["ricci"], sp.zeros(2))
    assert_symbolic_equal(out["scalar"], 0)


def test_polar_plane_nonzero_connection_but_flat():
    r = sp.Symbol("r", positive=True)
    phi = sp.Symbol("phi", real=True)
    out = compute_curvature(sp.diag(1, r**2), (r, phi))
    expected = {(0, 1, 1): -r, (1, 0, 1): 1/r, (1, 1, 0): 1/r}
    for index in product(range(2), repeat=3):
        assert_symbolic_equal(out["christoffel"][index], expected.get(index, 0))
    assert_zero_tensor(out["riemann"])
    assert_matrix_equal(out["ricci"], sp.zeros(2))
    assert_symbolic_equal(out["scalar"], 0)


def test_sphere_sign_and_scale():
    theta, phi = sp.symbols("theta phi", real=True)
    A = sp.Symbol("A", positive=True)
    out = compute_curvature(sp.diag(A**2, A**2*sp.sin(theta)**2), (theta, phi))
    assert_symbolic_equal(out["riemann"][0, 1, 0, 1], sp.sin(theta)**2)
    assert_symbolic_equal(out["riemann"][1, 0, 1, 0], 1)
    assert_matrix_equal(out["ricci"], sp.diag(1, sp.sin(theta)**2))
    assert_symbolic_equal(out["scalar"], 2/A**2)
    assert_matrix_equal(out["einstein"], sp.zeros(2))


def test_hyperbolic_plane_negative_curvature():
    x = sp.Symbol("x", real=True)
    y = sp.Symbol("y", positive=True)
    out = compute_curvature(sp.diag(1/y**2, 1/y**2), (x, y))
    assert_symbolic_equal(out["scalar"], -2)
    assert_matrix_equal(out["ricci"], -out["metric"])


def test_nondiagonal_coordinate_dependent_flat_metric():
    u, v = sp.symbols("u v", real=True)
    g = sp.Matrix([[1 + 4*u**2, 2*u], [2*u, 1]])
    out = compute_curvature(g, (u, v))
    assert_matrix_equal(out["metric"]*out["inverse_metric"], sp.eye(2))
    assert_symbolic_equal(out["christoffel"][1, 0, 0], 2)
    assert_zero_tensor(out["riemann"])


def test_nondiagonal_curved_metric():
    u, v = sp.symbols("u v", real=True)
    A = sp.Symbol("A", positive=True)
    g = A**2 * sp.Matrix([[1, 1], [1, 1 + sp.sin(u + v)**2]])
    out = compute_curvature(g, (u, v))
    assert_symbolic_equal(out["scalar"], 2/A**2)
    assert_matrix_equal(out["ricci"], g/A**2)
    assert_matrix_equal(out["einstein"], sp.zeros(2))


def test_four_dimensional_minkowski():
    coords = sp.symbols("t x y z", real=True)
    out = compute_curvature(sp.diag(-1, 1, 1, 1), coords)
    assert_zero_tensor(out["christoffel"])
    assert_zero_tensor(out["riemann"])
    assert_matrix_equal(out["ricci"], sp.zeros(4))
    assert_symbolic_equal(out["scalar"], 0)
    assert_matrix_equal(out["einstein"], sp.zeros(4))


def test_three_dimensional_product_sphere_times_line():
    theta, phi, z = sp.symbols("theta phi z", real=True)
    A = sp.Symbol("A", positive=True)
    out = compute_curvature(sp.diag(A**2, A**2*sp.sin(theta)**2, 1), (theta, phi, z))
    assert_matrix_equal(out["ricci"], sp.diag(1, sp.sin(theta)**2, 0))
    assert_symbolic_equal(out["scalar"], 2/A**2)
    assert_matrix_equal(out["einstein"], sp.diag(0, 0, -1/A**2))


def test_one_dimension_is_flat():
    x = sp.Symbol("x", real=True)
    out = compute_curvature([[sp.exp(2*x)]], (x,))
    assert_symbolic_equal(out["christoffel"][0, 0, 0], 1)
    assert_zero_tensor(out["riemann"])
    assert_symbolic_equal(out["scalar"], 0)


def test_lowered_tensor_symmetries_and_bianchi():
    theta, phi, z = sp.symbols("theta phi z", real=True)
    g = sp.diag(1, sp.sin(theta)**2, 1)
    out = compute_curvature(g, (theta, phi, z))
    R = lower_riemann(g, out["riemann"])
    assert R.shape == (3, 3, 3, 3)
    for a, b, c, d in product(range(3), repeat=4):
        expected = sum(g[a, e]*out["riemann"][e, b, c, d] for e in range(3))
        assert_symbolic_equal(R[a, b, c, d], expected)
        assert_symbolic_equal(R[a, b, c, d] + R[b, a, c, d], 0)
        assert_symbolic_equal(R[a, b, c, d] + R[a, b, d, c], 0)
        assert_symbolic_equal(R[a, b, c, d] - R[c, d, a, b], 0)
        assert_symbolic_equal(R[a, b, c, d] + R[a, c, d, b] + R[a, d, b, c], 0)


def test_sympy_diffgeom_crosscheck():
    from sympy.diffgeom import (
        Manifold, Patch, CoordSystem, TensorProduct,
        metric_to_Christoffel_2nd, metric_to_Riemann_components,
        metric_to_Ricci_components,
    )
    rho = sp.Symbol("rho", positive=True)
    theta = sp.Symbol("theta", real=True)
    cs = CoordSystem("polar", Patch("patch", Manifold("plane", 2)), (rho, theta))
    r, th = cs.base_scalars()
    dr, dth = cs.base_oneforms()
    dg_metric = sp.exp(2*r)*TensorProduct(dr, dr) + r**2*TensorProduct(dth, dth)
    oracle_gamma = metric_to_Christoffel_2nd(dg_metric)
    oracle_R = metric_to_Riemann_components(dg_metric)
    oracle_ricci = metric_to_Ricci_components(dg_metric)
    out = compute_curvature(sp.diag(sp.exp(2*rho), rho**2), (rho, theta))
    for name, oracle, rank in (("christoffel", oracle_gamma, 3), ("riemann", oracle_R, 4), ("ricci", oracle_ricci, 2)):
        for index in product(range(2), repeat=rank):
            expected = sp.sympify(oracle[index]).xreplace({r: rho, th: theta})
            assert_symbolic_equal(out[name][index], expected)


@pytest.mark.parametrize("case", ["shape", "rectangular", "asymmetric", "singular", "duplicate", "not_symbol", "empty"])
def test_reject_invalid_input(case):
    x, y = sp.symbols("x y")
    metrics_and_coords = {
        "shape": (sp.eye(3), (x, y)),
        "rectangular": (sp.ones(2, 3), (x, y)),
        "asymmetric": (sp.Matrix([[1, 1], [0, 1]]), (x, y)),
        "singular": (sp.Matrix([[1, 1], [1, 1]]), (x, y)),
        "duplicate": (sp.eye(2), (x, x)),
        "not_symbol": (sp.eye(2), (x, sp.sin(y))),
        "empty": (sp.zeros(0), ()),
    }
    with pytest.raises(ValueError):
        compute_curvature(*metrics_and_coords[case])


@pytest.mark.parametrize("expression", [sp.sin(sp.Symbol("x"))**2 + sp.cos(sp.Symbol("x"))**2 - 1, sp.Rational(1, 2) - sp.Rational(2, 4)])
def test_clean_symbolic_zero(expression):
    assert clean(expression) == 0
