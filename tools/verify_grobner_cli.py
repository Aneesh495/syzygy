#!/usr/bin/env python3
"""Independent exact rational checks of the installed Groebner CLI."""
from fractions import Fraction
from pathlib import Path
import re
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "python"))
from verify_systems import basis_rows, polynomial_signature


def signature(*terms):
    return tuple(sorted((powers, Fraction(value)) for powers, value in terms if value))


def family(a, b):
    # The reduced grevlex basis for <x^2-a*y, x*y-b>, a != 0.
    return [
        signature(((2, 0, 0, 0), 1), ((0, 1, 0, 0), -a)),
        signature(((1, 1, 0, 0), 1), ((0, 0, 0, 0), -b)),
        signature(((0, 2, 0, 0), 1), ((1, 0, 0, 0), -b/a)),
    ]


def verify_output(output, algorithm, expected):
    text = re.sub(r"\x1b\[[0-9;]*m", "", output)
    indicators = re.findall(r"^Algorithm: (\S+)$", text, re.MULTILINE)
    if indicators != [algorithm]:
        raise ValueError(f"expected explicit {algorithm} dispatch, got {indicators}")
    actual = [polynomial_signature(row) for row in basis_rows(output)]
    if actual != expected:
        raise ValueError(f"reduced basis differs: {actual!r} != {expected!r}")


def run(executable, algorithm, polys, subcommand="grobner", order="grevlex", explicit=True):
    options = ["--order", order, "--vars", "x,y"]
    if explicit:
        options.extend(["--algorithm", algorithm])
    result = subprocess.run([executable, subcommand, *options, *polys],
                            capture_output=True, text=True, timeout=15)
    if result.returncode != 0 or result.stderr:
        raise ValueError(f"actual {algorithm} CLI failed: {result.stdout} {result.stderr}")
    return result.stdout


def main():
    executable = str(Path(sys.argv[1]).resolve())
    checked = 0
    for a in [Fraction(-3, 2), Fraction(-1, 2), Fraction(1, 2), Fraction(3, 2)]:
        for b in [Fraction(-2, 3), Fraction(0), Fraction(2, 3)]:
            polys = [f"x^2-({a})*y", f"x*y-({b})"]
            expected = family(a, b)
            for algorithm in ("f4", "buchberger"):
                for presentation in [polys, list(reversed(polys)), [polys[1], "0", polys[0], polys[1]]]:
                    verify_output(run(executable, algorithm, presentation), algorithm, expected)
                    checked += 1

    affine = [signature(((1, 0, 0, 0), 1), ((0, 0, 0, 0), -1)),
              signature(((0, 1, 0, 0), 1), ((0, 0, 0, 0), -2))]
    for order in ("lex", "deglex", "grevlex"):
        verify_output(run(executable, "buchberger", ["y-2", "x-1"], "gb", order, False),
                      "buchberger", affine)
        verify_output(run(executable, "f4", ["y-2", "x-1"], "gb", order),
                      "f4", affine)
        checked += 2

    invalid = [
        ["--algorithm"], ["--algorithm", "invalid", "x"],
        ["--algorithm", "f4", "--algorithm", "buchberger", "x"],
        ["--algorithm=invalid", "x"], ["--algorithm", "--order", "lex", "x"],
    ]
    for options in invalid:
        result = subprocess.run([executable, "grobner", *options], text=True,
                                capture_output=True, timeout=15)
        if result.returncode == 0 or "algorithm" not in result.stderr.lower() or "g_1" in result.stdout:
            raise ValueError(f"incorrect algorithm-option rejection: {options!r}, {result!r}")

    # Same row count and algorithm label, but a wrong coefficient is rejected.
    try:
        verify_output("Algorithm: f4\nReduced Groebner Basis:\n  g_1 = x - 2\n  g_2 = y - 2\n",
                      "f4", affine)
    except ValueError:
        pass
    else:
        raise ValueError("independent verifier accepted an incorrect coefficient")
    print(f"GROEBNER-CLI {checked} exact rational installed-process cases, "
          f"{len(invalid)} invalid options and one forged output rejected")


if __name__ == "__main__":
    main()
