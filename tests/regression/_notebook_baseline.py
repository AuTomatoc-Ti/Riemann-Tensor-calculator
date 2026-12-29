"""Frozen pre-change notebook baseline: only the connection, not curvature.

Source: chirstoffel-symbols-nxn.ipynb, code cell defining
``calculate_christoffel_symbols`` (cell index 4 in the supplied original.ipynb).
Immutable source revision: 9c883d2e0c30daaf4a3d2275053070d51acacc1c.
Copied from the supplied PRE-CHANGE notebook, not the revised repository file.
Printing/debug comments and an inactive triple-quoted alternative were removed;
all mathematical operations and their loop ordering are retained verbatim.
Keep this fixture independent of riemann_tensor so changes cannot move the oracle.
"""
import sympy as sp

SOURCE_REVISION = "9c883d2e0c30daaf4a3d2275053070d51acacc1c"
SOURCE_NOTEBOOK = "chirstoffel-symbols-nxn.ipynb"


def calculate_christoffel_symbols(g, g_inv, variables, print_flag=False):
    n = g.shape[0]
    gamma = [sp.Matrix(n, n, [0] * (n * n)) for _ in range(n)]
    for k in range(n):
        for i in range(n):
            for j in range(n):
                term = sp.Matrix(n, n, [0] * (n * n))
                for l in range(n):
                    term[l] = sp.diff(g[i, l], variables[j]) + sp.diff(g[j, l], variables[i]) - sp.diff(g[i, j], variables[l])
                gamma[k][i, j] = sp.Rational(1, 2) * sum(g_inv[k, l] * term[l] for l in range(n))
    return gamma
