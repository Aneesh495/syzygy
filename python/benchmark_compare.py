#!/usr/bin/env python3
"""
Syzygy Benchmark Suite and Performance Profiler
(c) 2026 Aneesh Krishna

Measures performance across standard benchmark polynomial families:
1. Katsura-N systems (physics magnetics models)
2. Cyclic-N roots (Robbiano, Faugere, Sturmfels)
3. Twisted cubic and determinantal ideals
4. Sheaf Hodge Laplacian SpMV scaling
"""

import time
import subprocess
import sys

BENCHMARK_SYSTEMS = [
    {
        "name": "Twisted Cubic Curve",
        "vars": "x,y,z,w",
        "order": "grevlex",
        "polys": ["y^2 - x*z", "x*w - y*z", "z^2 - y*w"]
    },
    {
        "name": "Katsura-3",
        "vars": "u0,u1,u2",
        "order": "grevlex",
        "polys": [
            "u0 + 2*u1 + 2*u2 - 1",
            "u0^2 + 2*u1^2 + 2*u2^2 - u0",
            "2*u0*u1 + 2*u1*u2 - u1"
        ]
    },
    {
        "name": "Cyclic-4",
        "vars": "a,b,c,d",
        "order": "grevlex",
        "polys": [
            "a + b + c + d",
            "a*b + b*c + c*d + d*a",
            "a*b*c + b*c*d + c*d*a + d*a*b",
            "a*b*c*d - 1"
        ]
    },
    {
        "name": "Determinantal 2x3 Minors",
        "vars": "x0,x1,x2,y0,y1,y2",
        "order": "grevlex",
        "polys": [
            "x0*y1 - x1*y0",
            "x0*y2 - x2*y0",
            "x1*y2 - x2*y1"
        ]
    }
]

def run_bench():
    print("=" * 72)
    print("              SYZYGY ALGEBRA ENGINE BENCHMARK SUITE")
    print("=" * 72)
    print(f"{'System':<28} | {'Order':<8} | {'Generators':<10} | {'Status':<10} | {'Time (ms)':<10}")
    print("-" * 72)

    failures = 0
    for sys_entry in BENCHMARK_SYSTEMS:
        name = sys_entry["name"]
        order = sys_entry["order"]
        polys = sys_entry["polys"]
        vars_arg = sys_entry["vars"]

        cmd = [
            "cabal", "run", "syzygy", "--", "grobner",
            "--order", order,
            "--vars", vars_arg
        ] + polys

        t0 = time.perf_counter()
        try:
            subprocess.run(cmd, capture_output=True, text=True, check=True)
            t1 = time.perf_counter()
            elapsed_ms = (t1 - t0) * 1000.0
            status = "OK"
        except (OSError, subprocess.CalledProcessError) as e:
            failures += 1
            elapsed_ms = (time.perf_counter() - t0) * 1000.0
            status = "FAIL"
            detail = getattr(e, "stderr", None)
            print(f"{name}: {detail.strip() if detail and detail.strip() else e}", file=sys.stderr)

        print(f"{name:<28} | {order:<8} | {len(polys):<10} | {status:<10} | {elapsed_ms:>9.2f}")

    print("-" * 72)
    if failures:
        print(f"Benchmark failed: {failures}/{len(BENCHMARK_SYSTEMS)} commands failed.", file=sys.stderr)
        return 1
    print("Benchmark complete. All benchmark commands exited successfully.")
    return 0

if __name__ == "__main__":
    sys.exit(run_bench())
