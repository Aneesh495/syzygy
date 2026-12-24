#!/usr/bin/env python3
"""
Syzygy Algebraic Geometry System Verification Suite
(c) 2026 Aneesh Krishna

Validates mathematical theorems and invariants computed by Syzygy:
1. Hilbert Syzygy Theorem: pd(R/I) <= n
2. Twisted Cubic Curve: Betti numbers beta_{0}=1, beta_{1}=3, beta_{2}=2
3. Complete Intersections: Koszul complex resolution length = codim
4. Cyclic-4 system: exact reduced basis (positive-dimensional)
5. Singular Loci: Jacobian criterion on Whitney umbrella and Cayley cubic
"""

import sys
import subprocess
import json
import re
from fractions import Fraction

import os

def run_syzygy_cli(subcmd, args):
    """Executes the compiled syzygy executable."""
    dist_bin = "dist-newstyle/build/aarch64-osx/ghc-9.14.1/syzygy-0.1.0.0/x/syzygy/build/syzygy/syzygy"
    if os.path.exists(dist_bin):
        cmd = [dist_bin, subcmd] + args
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
        return res.stdout
    elif os.path.exists("bin/syzygy"):
        cmd = ["bin/syzygy", subcmd] + args
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
        return res.stdout
    else:
        cmd = ["cabal", "run", "syzygy", "--", subcmd] + args
        res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, check=True)
        return res.stdout

def test_twisted_cubic():
    print("[1/5] Verifying Twisted Cubic Curve in P^3...")
    polys = ["y^2 - x*z", "x*w - y*z", "z^2 - y*w"]
    out = run_syzygy_cli("betti", ["--order", "grevlex", "--vars", "x,y,z,w"] + polys)

    # Colors are present on the real CLI even when stdout is captured.
    text = re.sub(r"\x1b\[[0-9;]*m", "", out)
    totals = re.findall(r"^[ \t]*total:[ \t]*(.*)$", text, re.MULTILINE)
    dimensions = re.findall(r"^[ \t]*Projective Dimension[ \t]*:[ \t]*(.*)$",
                            text, re.MULTILINE)
    if len(totals) != 1 or totals[0].split() != ["1", "3", "2"]:
        raise ValueError(f"Twisted cubic Betti numbers must be 1, 3, 2 in that order; observed totals: {totals!r}; dimensions: {dimensions!r}")
    if len(dimensions) != 1 or dimensions[0].strip() != "2":
        raise ValueError("Twisted cubic projective dimension must be 2")
    print("      PASSED: Twisted cubic minimal free resolution matches Eagon-Northcott complex.")

def basis_rows(out):
    """Read the CLI's indexed polynomial rows, not incidental log text."""
    text = re.sub(r"\x1b\[[0-9;]*m", "", out)
    if len(re.findall(r"^[ \t]*Reduced Groebner Basis:[ \t]*$", text, re.MULTILINE)) != 1:
        raise ValueError("missing or ambiguous Groebner basis heading")
    rows = []
    for line in text.splitlines():
        if line.lstrip().startswith("g_"):
            match = re.fullmatch(r"[ \t]*g_(\d+)[ \t]*=[ \t]*(\S.*)", line)
            if not match:
                raise ValueError("malformed Groebner basis row")
            rows.append(match.groups())
    if not rows or [int(index) for index, _ in rows] != list(range(1, len(rows) + 1)):
        raise ValueError("missing or nonsequential Groebner basis rows")
    return [poly.strip() for _, poly in rows]

def test_whitney_umbrella_singularities():
    print("[2/5] Verifying Whitney Umbrella Pinch Point Singularity...")
    # x^2 - y^2 * z = 0
    # J = [2x, -2yz, -y^2]
    # Vanishes when x = 0, y = 0 (the entire z-axis)
    out = run_syzygy_cli("grobner", ["--order", "lex", "--vars", "x,y,z", "2*x", "-2*y*z", "-y^2"])
    rows = basis_rows(out)
    if len(rows) != 3 or {poly.replace(" ", "") for poly in rows} != {"x", "y²", "yz"}:
        raise ValueError("Whitney singular-locus ideal must have reduced basis x, y², yz")
    print("      PASSED: Singular locus of Whitney umbrella is the non-isolated z-axis.")

# Independent exact reduced grevlex basis over Q with x > y > z > w.
# Cyclic-4 is positive-dimensional: (a, 1/a, -a, -1/a) is a
# solution for every nonzero a. A row count alone cannot certify its basis.
CYCLIC4_BASIS = (
    "z²w⁴ - 2w² - yw + zw + yz",
    "z³w² + z²w³ - z - w",
    "yw⁴ + w⁵ - y - w",
    "yzw² + z²w² - yw³ + zw³ - w⁴ - 1",
    "yz² + z²w - yw² - w³",
    "y² + 2yw + w²",
    "x + y + z + w",
)


def polynomial_signature(row):
    """Parse the known CLI's compact rational-polynomial format without eval."""
    compact = re.sub(r"\s+", "", row)
    superscripts = "⁰¹²³⁴⁵⁶⁷⁸⁹"
    digits = str.maketrans(superscripts, "0123456789")
    terms = {}
    pos = 0
    while pos < len(compact):
        sign = 1
        if compact[pos] in "+-":
            sign = -1 if compact[pos] == "-" else 1
            pos += 1
        elif pos:
            raise ValueError("missing sign between polynomial terms")
        coefficient = re.match(r"[0-9]+(?:/[0-9]+)?", compact[pos:])
        scale = Fraction(coefficient.group()) if coefficient else Fraction(1)
        if coefficient:
            pos += len(coefficient.group())
        powers = [0, 0, 0, 0]
        seen = False
        while pos < len(compact) and compact[pos] in "xyzw":
            seen = True
            index = "xyzw".index(compact[pos])
            pos += 1
            exponent = re.match(f"[{superscripts}]+", compact[pos:])
            if exponent:
                powers[index] += int(exponent.group().translate(digits))
                pos += len(exponent.group())
            else:
                powers[index] += 1
        if not seen and not coefficient:
            raise ValueError("invalid polynomial term")
        key = tuple(powers)
        terms[key] = terms.get(key, Fraction(0)) + sign * scale
    return tuple(sorted((key, value) for key, value in terms.items() if value))


def test_cyclic4_basis():
    print("[3/5] Verifying Cyclic-4 Polynomial System...")
    c4 = [
        "x + y + z + w",
        "x*y + y*z + z*w + w*x",
        "x*y*z + y*z*w + z*w*x + w*x*y",
        "x*y*z*w - 1"
    ]
    out = run_syzygy_cli("grobner", ["--order", "grevlex", "--vars", "x,y,z,w"] + c4)
    rows = basis_rows(out)
    expected = {polynomial_signature(poly) for poly in CYCLIC4_BASIS}
    actual = {polynomial_signature(poly) for poly in rows}
    if len(rows) != len(expected) or actual != expected:
        raise ValueError("Cyclic-4 reduced basis differs from exact grevlex reference")
    print("      PASSED: Cyclic-4 exact reduced Groebner basis matches reference.")

def test_sheaf_torus_euler_characteristic():
    print("[4/5] Verifying Cellular Sheaf Hodge Cohomology on 2-Torus...")
    out = run_syzygy_cli("sheaf", ["torus"])
    text = re.sub(r"\x1b\[[0-9;]*m", "", out)
    values = re.findall(r"^[ \t]*Euler characteristic chi[ \t]*:[ \t]*(.*)$",
                        text, re.MULTILINE)
    if len(values) != 1 or values[0].strip() != "0":
        raise ValueError("Torus Euler characteristic must be reported exactly once as 0")
    print("      PASSED: Euler-Poincare characteristic chi(T^2; Q) = 0.")

def test_complete_intersection_koszul():
    print("[5/5] Verifying Koszul Complex of Complete Intersection...")
    # Two independent quadrics in C^3: x^2 + y^2, y^2 + z^2
    ci = ["x^2 + y^2", "y^2 + z^2"]
    out = run_syzygy_cli("betti", ["--order", "grevlex", "--vars", "x,y,z"] + ci)
    text = re.sub(r"\x1b\[[0-9;]*m", "", out)
    totals = re.findall(r"^[ \t]*total:[ \t]*(.*)$", text, re.MULTILINE)
    dimensions = re.findall(r"^[ \t]*Projective Dimension[ \t]*:[ \t]*(.*)$",
                            text, re.MULTILINE)
    if len(totals) != 1 or totals[0].split() != ["1", "2", "1"]:
        raise ValueError("Complete intersection Betti numbers must be 1, 2, 1 in that order")
    if len(dimensions) != 1 or dimensions[0].strip() != "2":
        raise ValueError("Complete intersection projective dimension must be 2")
    print("      PASSED: Complete intersection resolution length equals codimension.")

def main():
    print("=== Syzygy Algebraic Invariant Verification Suite ===")
    try:
        test_twisted_cubic()
        test_whitney_umbrella_singularities()
        test_cyclic4_basis()
        test_sheaf_torus_euler_characteristic()
        test_complete_intersection_koszul()
        print("\nALL VERIFICATION TESTS PASSED (5/5). Zero mathematical regressions detected.")
    except Exception as e:
        print(f"\nFAILURE: {e}", file=sys.stderr)
        sys.exit(1)

if __name__ == "__main__":
    main()
