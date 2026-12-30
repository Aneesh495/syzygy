#!/usr/bin/env python3
"""Independent exact arithmetic checks of the installed Syzygy Smith CLI."""
import itertools
import json
import math
import random
import subprocess
import sys


def determinant(matrix):
    if not matrix:
        return 1
    return sum(
        (-1) ** j * value * determinant([row[:j] + row[j + 1:] for row in matrix[1:]])
        for j, value in enumerate(matrix[0])
    )


def literal_factors(matrix, rows, cols):
    prev = 1
    factors = []
    for k in range(1, min(rows, cols) + 1):
        divisor = 0
        for rs in itertools.combinations(range(rows), k):
            for cs in itertools.combinations(range(cols), k):
                divisor = math.gcd(divisor, determinant([[matrix[i][j] for j in cs] for i in rs]))
        if not divisor:
            break
        factors.append(divisor // prev)
        prev = divisor
    return factors


def multiply(left, right, columns):
    return [[sum(row[k] * right[k][j] for k in range(len(right))) for j in range(columns)]
            for row in left]


def check(executable, rows, cols, a):
    args = [executable, "smith", str(rows), str(cols)] + [str(value) for row in a for value in row]
    completed = subprocess.run(args, text=True, capture_output=True, timeout=15, check=True)
    fields = dict(line.split("=", 1) for line in completed.stdout.splitlines())
    assert set(fields) == {"verified", "factors", "free-rank", "torsion", "D", "U", "V"}, fields
    assert fields["verified"] == "true" and not completed.stderr, fields
    factors = literal_factors(a, rows, cols)
    d, u, v = [json.loads(fields[key]) for key in ("D", "U", "V")]
    assert len(d) == rows and all(len(row) == cols for row in d)
    assert len(u) == rows and all(len(row) == rows for row in u)
    assert len(v) == cols and all(len(row) == cols for row in v)
    expected = [[factors[i] if i == j and i < len(factors) else 0 for j in range(cols)] for i in range(rows)]
    assert d == expected and abs(determinant(u)) == abs(determinant(v)) == 1
    assert multiply(multiply(u, a, cols), v, cols) == d
    assert json.loads(fields["factors"]) == factors
    assert int(fields["free-rank"]) == rows - len(factors)
    assert json.loads(fields["torsion"]) == [x for x in factors if x > 1]


def main():
    executable = sys.argv[1]
    cases = [(2, 2, [[2, 0], [0, 3]]), (2, 3, [[2, 3, 0], [0, 0, 0]]),
             (0, 3, []), (3, 0, [[], [], []]), (0, 0, []), (1, 1, [[-12]]),
             (2, 2, [[0, 0], [0, 0]]), (3, 3, [[1, -3, 1], [0, 2, 4], [0, 0, 6]])]
    rng = random.Random(212)
    for rows, cols in [(1, 3), (3, 1), (2, 2), (2, 3), (3, 2), (3, 3), (4, 4)]:
        for _ in range(8):
            cases.append((rows, cols, [[rng.randint(-8, 8) for _ in range(cols)] for _ in range(rows)]))
    for rows, cols, a in cases:
        check(executable, rows, cols, a)
    invalid = [[], ["2"], ["-1", "1"], ["9", "1"], ["2", "2", "1"], ["1", "1", "x"],
               ["1", "1", "1.2"], ["1", "1", "1000000000000"], ["0", "1", "0"], ["1", "1", "1", "2"]]
    for args in invalid:
        result = subprocess.run([executable, "smith", *args], text=True, capture_output=True, timeout=15)
        assert result.returncode != 0 and not result.stdout and result.stderr, args
    print(f"SMITH-CLI {len(cases)} independent exact certificates and {len(invalid)} invalid requests passed")


if __name__ == "__main__":
    main()
