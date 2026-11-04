#!/usr/bin/env python3
"""Check 2HDM+a points against the theory constraints of arXiv:2212.14788, eqs. (16)-(18).

Input: CSV / Parquet with physical-basis columns
    tanb, cba, mh, mH, mA, mHc, ma, sintheta, lam3, lamP1, lamP2, lama
or Lagrangian columns lam1..lam5, lamP1, lamP2, lama; or the benchmarks JSON.
Output: the same rows with the derived couplings, one boolean per condition,
`unitarity_ok`, `bfb_ok` and `valid`.

Usage:
  python3 python/check_constraints.py points/benchmarks.json
  python3 python/check_constraints.py scan.parquet -o scan_checked.parquet
  python3 python/check_constraints.py --random 1000000      # timing / demo
"""
import argparse
import json
import os
import sys
import time

import numpy as np
import polars as pl

from thdma.constraints_pl import evaluate  # noqa: E402


def load(path):
    if path.endswith(".json"):
        cfg = json.load(open(path))
        rows = [{"name": n, **cfg.get("defaults", {}), **p} for n, p in cfg["points"].items()]
        return pl.DataFrame(rows)
    if path.endswith(".parquet"):
        return pl.read_parquet(path)
    return pl.read_csv(path)


def random_points(n, seed=1):
    rng = np.random.default_rng(seed)
    mA = rng.uniform(200, 1500, n)
    return pl.DataFrame({
        "tanb": rng.uniform(0.5, 10, n), "cba": rng.uniform(-0.1, 0.1, n), "mh": np.full(n, 125.1),
        "mH": mA, "mA": mA, "mHc": mA, "ma": rng.uniform(50, 1000, n),
        "sintheta": rng.uniform(0, 0.9, n), "lam5": rng.uniform(-10, 2, n),
        "lamP1": rng.uniform(0, 8, n), "lamP2": rng.uniform(0, 8, n), "lama": rng.uniform(0, 8, n),
    })


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("input", nargs="?")
    ap.add_argument("-o", "--output", help="write .csv or .parquet")
    ap.add_argument("--random", type=int, help="generate N random physical-basis points instead")
    args = ap.parse_args()
    if not args.input and not args.random:
        ap.error("give an input file or --random N")

    df = random_points(args.random) if args.random else load(args.input)
    t0 = time.perf_counter()
    out = evaluate(df)
    dt = time.perf_counter() - t0

    n, nv = out.height, out["valid"].sum()
    print(f"{n} points, {nv} valid ({100 * nv / n:.1f}%), {dt * 1e3:.1f} ms")
    flags = [c for c in out.columns if c.startswith(("uni_", "bfb_"))]
    with pl.Config(tbl_rows=-1):
        print(out.select([(~pl.col(c)).sum().alias(c) for c in flags]).transpose(
            include_header=True, header_name="condition", column_names=["n_fail"]))
    if n <= 50:
        cols = [c for c in ("name", "lam1", "lam2", "lam3", "lam4", "lam5", "cubic_max_root",
                            "unitarity_ok", "bfb_ok", "valid") if c in out.columns]
        with pl.Config(tbl_cols=-1, tbl_width_chars=200, float_precision=3):
            print(out.select(cols))
    if args.output:
        (out.write_parquet if args.output.endswith(".parquet") else out.write_csv)(args.output)
        print(f"wrote {args.output}")


if __name__ == "__main__":
    main()
