"""Symbolic curvature in a coordinate basis."""
from .core import (
    christoffel_symbols,
    clean,
    compute_curvature,
    lower_riemann,
    ricci_tensor,
    riemann_tensor,
    scalar_curvature,
    validate_metric,
)

__version__ = "0.1.0"
CONVENTION = (
    "gamma[a,b,c]=Gamma^a_bc; riemann[a,b,c,d]=R^a_bcd; "
    "R^a_bcd=partial_c Gamma^a_bd-partial_d Gamma^a_bc"
    "+Gamma^a_ce Gamma^e_bd-Gamma^a_de Gamma^e_bc; "
    "Ricci[b,d]=sum_a R[a,b,a,d]; zero-based indices"
)
__all__ = [
    "CONVENTION", "christoffel_symbols", "clean", "compute_curvature",
    "lower_riemann", "ricci_tensor", "riemann_tensor", "scalar_curvature",
    "validate_metric",
]
