"""Coordinate-basis Levi-Civita curvature for a symbolic nondegenerate metric.

Convention: R[a,b,c,d] = R^a_{bcd}; Ric[b,d] = sum_a R[a,b,a,d].
Use on a coordinate chart where the metric is smooth and invertible.
"""
from collections.abc import Sequence

import sympy as sp
from sympy.matrices.exceptions import NonInvertibleMatrixError
from sympy.simplify.fu import fu


def clean(expr):
    return sp.simplify(fu(sp.sympify(expr)))


def validate_metric(metric, coords: Sequence[sp.Symbol]):
    coords = tuple(coords)
    if not coords or not all(isinstance(x, sp.Symbol) for x in coords):
        raise ValueError("coords must be a nonempty sequence of SymPy Symbols")
    if len(set(coords)) != len(coords):
        raise ValueError("coordinate symbols must be distinct")
    g = sp.Matrix(metric)
    n = len(coords)
    if g.shape != (n, n):
        raise ValueError("metric shape must match the number of coordinates")
    if any(clean(g[i, j] - g[j, i]) != 0
           for i in range(n) for j in range(i + 1, n)):
        raise ValueError("metric must be provably symmetric")
    if clean(g.det()) == 0:
        raise ValueError("metric is identically singular")
    try:
        g_inv = g.inv().applyfunc(clean)
    except NonInvertibleMatrixError as exc:
        raise ValueError("metric cannot be inverted") from exc
    return sp.ImmutableMatrix(g), sp.ImmutableMatrix(g_inv), coords


def christoffel_symbols(g, g_inv, coords):
    """Return gamma[a,b,c] = Gamma^a_bc, shape (n,n,n)."""
    n = len(coords)
    dg = [[[sp.diff(g[b, c], x) for c in range(n)]
           for b in range(n)] for x in coords]
    gamma = sp.MutableDenseNDimArray.zeros(n, n, n)
    for a in range(n):
        for b in range(n):
            for c in range(b, n):
                value = clean(sp.Rational(1, 2) * sum(
                    g_inv[a, e] * (dg[b][e][c] + dg[c][e][b] - dg[e][b][c])
                    for e in range(n)
                ))
                gamma[a, b, c] = gamma[a, c, b] = value
    return sp.ImmutableDenseNDimArray(gamma)


def riemann_tensor(gamma, coords):
    """Return R[a,b,c,d] = R^a_bcd, shape (n,n,n,n)."""
    n = len(coords)
    R = sp.MutableDenseNDimArray.zeros(n, n, n, n)
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(c + 1, n):
                    value = clean(
                        sp.diff(gamma[a, b, d], coords[c])
                        - sp.diff(gamma[a, b, c], coords[d])
                        + sum(gamma[a, c, e] * gamma[e, b, d]
                              - gamma[a, d, e] * gamma[e, b, c]
                              for e in range(n))
                    )
                    R[a, b, c, d], R[a, b, d, c] = value, -value
    return sp.ImmutableDenseNDimArray(R)


def ricci_tensor(R):
    n = R.shape[0]
    return sp.ImmutableMatrix(n, n, lambda b, d: clean(
        sum(R[a, b, a, d] for a in range(n))
    ))


def scalar_curvature(g_inv, ricci):
    n = ricci.rows
    return clean(sum(g_inv[b, d] * ricci[b, d]
                     for b in range(n) for d in range(n)))


def lower_riemann(g, R):
    """Return R_abcd; symmetries in the first pair apply to this array."""
    n = g.rows
    result = sp.MutableDenseNDimArray.zeros(n, n, n, n)
    for a in range(n):
        for b in range(n):
            for c in range(n):
                for d in range(n):
                    result[a, b, c, d] = clean(sum(
                        g[a, e] * R[e, b, c, d] for e in range(n)
                    ))
    return sp.ImmutableDenseNDimArray(result)


def compute_curvature(metric, coords):
    """Public entry point; no input(), printing, parsing, or file access."""
    g, g_inv, coords = validate_metric(metric, coords)
    gamma = christoffel_symbols(g, g_inv, coords)
    R = riemann_tensor(gamma, coords)
    ricci = ricci_tensor(R)
    scalar = scalar_curvature(g_inv, ricci)
    einstein = (ricci - sp.Rational(1, 2) * scalar * g).applyfunc(clean)
    return {
        "coords": coords, "metric": g, "inverse_metric": g_inv,
        "christoffel": gamma, "riemann": R, "ricci": ricci,
        "scalar": scalar, "einstein": sp.ImmutableMatrix(einstein),
    }
