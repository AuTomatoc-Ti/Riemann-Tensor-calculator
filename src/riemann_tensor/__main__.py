"""Small CLI with trusted built-in example metrics (no expression eval)."""
import argparse
from itertools import product
import json

import sympy as sp

from . import CONVENTION, clean, compute_curvature


def positive_radius(text):
    try:
        radius = sp.Rational(text)
    except (TypeError, ValueError, ZeroDivisionError) as exc:
        raise argparse.ArgumentTypeError("radius must be a positive finite rational number") from exc
    if not isinstance(radius, sp.Rational) or radius <= 0:
        raise argparse.ArgumentTypeError("radius must be a positive finite rational number")
    return radius


def example_metric(name, radius):
    if name == "cartesian":
        return sp.eye(2), sp.symbols("x y", real=True)
    if name == "polar":
        r = sp.Symbol("r", positive=True)
        phi = sp.Symbol("phi", real=True)
        return sp.diag(1, r**2), (r, phi)
    if name == "sphere":
        theta, phi = sp.symbols("theta phi", real=True)
        return sp.diag(radius**2, radius**2*sp.sin(theta)**2), (theta, phi)
    if name == "minkowski":
        return sp.diag(-1, 1, 1, 1), sp.symbols("t x y z", real=True)
    raise ValueError(f"unknown example: {name}")


def nonzero_components(tensor):
    records = []
    for index in product(*(range(size) for size in tensor.shape)):
        value = clean(tensor[index])
        if value != 0:
            records.append({"indices": list(index), "value": str(value)})
    return records


def to_json(example, result):
    names = ("christoffel", "riemann", "ricci", "einstein")
    return {
        "example": example,
        "coordinates": [str(x) for x in result["coords"]],
        "convention": CONVENTION,
        "shape": {name: [int(size) for size in result[name].shape] for name in names},
        **{name: nonzero_components(result[name]) for name in names},
        "scalar": str(result["scalar"]),
    }


def print_text(result, latex=False):
    symbols = {"christoffel": r"\Gamma", "riemann": "R", "ricci": r"\mathrm{Ric}", "einstein": "G"}
    print(CONVENTION)
    for name, symbol in symbols.items():
        records = nonzero_components(result[name])
        if not records:
            print(f"{name}: all components are zero")
        for record in records:
            index = record["indices"]
            value = result[name][tuple(index)]
            if latex:
                if name in ("christoffel", "riemann"):
                    label = f"{symbol}^{{{index[0]}}}_{{{','.join(map(str, index[1:]))}}}"
                else:
                    label = f"{symbol}_{{{','.join(map(str, index))}}}"
                print(f"{label} = {sp.latex(value)}")
            else:
                print(f"{name}{tuple(index)} = {value}")
    scalar = sp.latex(result["scalar"]) if latex else str(result["scalar"])
    print(f"R = {scalar}")


def main(argv=None):
    parser = argparse.ArgumentParser(description="Compute symbolic curvature for built-in metrics")
    parser.add_argument("--example", choices=("cartesian", "polar", "sphere", "minkowski"), default="sphere")
    parser.add_argument("--radius", type=positive_radius, default=sp.Integer(1), help="positive sphere radius, e.g. 2 or 3/2")
    parser.add_argument("--format", choices=("json", "text", "latex"), default="text")
    args = parser.parse_args(argv)
    metric, coords = example_metric(args.example, args.radius)
    result = compute_curvature(metric, coords)
    if args.format == "json":
        print(json.dumps(to_json(args.example, result), ensure_ascii=False, indent=2))
    else:
        print_text(result, latex=args.format == "latex")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
