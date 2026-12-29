"""Exercise the public module entry point in a real subprocess."""
import json
from pathlib import Path
import subprocess
import sys

import pytest
import sympy as sp

REPO_ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.integration


def run_cli(*args):
    return subprocess.run(
        [sys.executable, "-m", "riemann_tensor", *args],
        cwd=REPO_ROOT, capture_output=True, text=True, timeout=90,
    )


def parse_json(*args):
    result = run_cli(*args, "--format", "json")
    assert result.returncode == 0, result.stderr
    data = json.loads(result.stdout)
    assert {"example", "coordinates", "convention", "shape", "christoffel", "riemann", "ricci", "scalar", "einstein"} <= data.keys()
    assert isinstance(data["convention"], str) and data["convention"].strip()
    assert isinstance(data["coordinates"], list)
    assert all(isinstance(coord, str) for coord in data["coordinates"])
    n = len(data["coordinates"])
    for name, rank in (("christoffel", 3), ("riemann", 4), ("ricci", 2)):
        assert data["shape"][name] == [n]*rank
    for name, rank in (("christoffel", 3), ("riemann", 4), ("ricci", 2), ("einstein", 2)):
        records = data[name]
        assert isinstance(records, list)
        seen = set()
        for record in records:
            assert set(record) == {"indices", "value"}
            indices = record["indices"]
            assert isinstance(indices, list) and len(indices) == rank
            assert all(type(index) is int and 0 <= index < n for index in indices)
            assert tuple(indices) not in seen
            seen.add(tuple(indices))
            assert isinstance(record["value"], str) and record["value"].strip()
            assert sp.simplify(sp.sympify(record["value"])) != 0
    assert isinstance(data["scalar"], str)
    return data


def test_sphere_radius_two_json_contract():
    data = parse_json("--example", "sphere", "--radius", "2")
    assert data["example"] == "sphere"
    assert len(data["coordinates"]) == 2
    assert data["scalar"] == "1/2"
    assert data["christoffel"]
    assert data["riemann"]
    assert data["einstein"] == []
    assert {tuple(record["indices"]) for record in data["ricci"]} == {(0, 0), (1, 1)}
    riemann = {tuple(record["indices"]): record["value"] for record in data["riemann"]}
    assert (0, 1, 0, 1) in riemann
    assert (1, 0, 1, 0) in riemann
    assert sp.simplify(sp.sympify(riemann[(1, 0, 1, 0)]) - 1) == 0


def test_polar_json_nonzero_connection_zero_curvature():
    data = parse_json("--example", "polar")
    assert data["example"] == "polar"
    assert len(data["coordinates"]) == 2
    assert data["riemann"] == []
    assert data["ricci"] == []
    assert data["einstein"] == []
    assert data["scalar"] == "0"
    assert {tuple(record["indices"]) for record in data["christoffel"]} == {(0, 1, 1), (1, 0, 1), (1, 1, 0)}


@pytest.mark.parametrize("example, dimension", [("cartesian", 2), ("minkowski", 4)])
def test_constant_flat_examples_json(example, dimension):
    data = parse_json("--example", example)
    assert data["example"] == example
    assert len(data["coordinates"]) == dimension
    assert data["christoffel"] == []
    assert data["riemann"] == []
    assert data["ricci"] == []
    assert data["einstein"] == []
    assert data["scalar"] == "0"


def test_latex_output():
    result = run_cli("--example", "sphere", "--radius", "2", "--format", "latex")
    assert result.returncode == 0, result.stderr
    assert "R" in result.stdout or "Ric" in result.stdout


@pytest.mark.parametrize("args", [
    ("--example", "sphere", "--radius", "0"),
    ("--example", "sphere", "--radius", "-1"),
    ("--example", "sphere", "--radius", "not-a-number"),
    ("--example", "sphere", "--radius", "nan"),
    ("--example", "sphere", "--radius", "inf"),
    ("--example", "unknown"),
    ("--format", "unknown"),
    ("--unknown-argument",),
])
def test_invalid_arguments_fail(args):
    result = run_cli(*args)
    assert result.returncode != 0
    assert result.stderr.strip()
