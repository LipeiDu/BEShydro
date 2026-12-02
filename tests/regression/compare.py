#!/usr/bin/env python3
"""Compare two regression result trees produced by run.sh.

    python3 tests/regression/compare.py <reference-dir> <new-dir> [--rtol 1e-10]

Every numeric .dat file in the reference tree must exist in the new tree and agree to
within rtol (relative to the column's max magnitude). Files only present in one tree are
reported. Exit status is non-zero on any mismatch.
"""
import argparse
import math
import os
import sys


def read_numbers(path):
    rows = []
    with open(path) as f:
        for line in f:
            parts = line.split()
            if not parts:
                continue
            try:
                rows.append([float(x) for x in parts])
            except ValueError:
                return None  # not a purely numeric file
    return rows


def compare_file(a, b, rtol):
    ra, rb = read_numbers(a), read_numbers(b)
    if ra is None or rb is None:
        return "non-numeric" if ra != rb else None
    if len(ra) != len(rb):
        return f"row count {len(ra)} vs {len(rb)}"
    ncol = max((len(r) for r in ra), default=0)
    scale = [0.0] * ncol
    for r in ra:
        for j, x in enumerate(r):
            if math.isfinite(x):
                scale[j] = max(scale[j], abs(x))
    worst = 0.0
    for i, (x, y) in enumerate(zip(ra, rb)):
        if len(x) != len(y):
            return f"row {i}: column count differs"
        for j, (u, v) in enumerate(zip(x, y)):
            if math.isnan(u) and math.isnan(v):
                continue
            d = abs(u - v) / max(scale[j], 1e-300)
            worst = max(worst, d)
    return f"max rel diff {worst:.3e}" if worst > rtol else None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ref")
    ap.add_argument("new")
    ap.add_argument("--rtol", type=float, default=1e-10)
    args = ap.parse_args()

    bad = 0
    checked = 0
    for root, _, files in os.walk(args.ref):
        for fn in sorted(files):
            if not fn.endswith(".dat"):
                continue
            rel = os.path.relpath(os.path.join(root, fn), args.ref)
            other = os.path.join(args.new, rel)
            if not os.path.exists(other):
                print(f"MISSING  {rel}")
                bad += 1
                continue
            msg = compare_file(os.path.join(args.ref, rel), other, args.rtol)
            checked += 1
            if msg:
                print(f"DIFF     {rel}: {msg}")
                bad += 1
    for root, _, files in os.walk(args.new):
        for fn in files:
            rel = os.path.relpath(os.path.join(root, fn), args.new)
            if fn.endswith(".dat") and not os.path.exists(os.path.join(args.ref, rel)):
                print(f"NEW      {rel}")
    print(f"{checked} files compared, {bad} problems")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
