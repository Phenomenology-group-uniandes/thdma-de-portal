#!/usr/bin/env python3
"""Relic density and <sigma v> (micrOMEGAs) for points of a finished type-I chain.

Takes the HiggsBounds-allowed points (stage >= 4) of a scan.parquet, draws a random
subsample of unique points, reruns SPheno (THDMaI) and the micrOMEGAs driver
main_test, and writes one CSV line per point with the chain columns plus
omega_h2 and sigmav0. The chi chibar -> phi phi channel is NOT included and the
widths are SPheno's (no a -> phi phi).

Usage:
  THDMA_MODEL=THDMaI python cli/dm_postprocess.py results/type1/dense_full/scan.parquet \
      --n 4000 --jobs 16 --out results/dm_post/dense_full.csv
"""
import argparse
import csv
import os
import re
import subprocess
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

os.environ.setdefault("THDMA_MODEL", "THDMaI")
from thdma.physbasis import PhysicalPoint, to_lagrangian          # noqa: E402
from thdma.spheno import SPhenoRunner, minpar_from_lagrangian, SPhenoFailure  # noqa: E402

PHYS = ["tanb", "cba", "mh", "mH", "mA", "mHc", "ma", "sintheta",
        "lam5", "lamP1", "lamP2", "lama", "mchi", "ychi"]
MO_DRIVER = os.path.expanduser("~/HEP/micromegas_7.1.1/THDMaI/main_test")


def run_point(row: dict) -> dict:
    out = dict(row, omega_h2=np.nan, sigmav0=np.nan, status="ok")
    wdir = tempfile.mkdtemp(prefix="dmpost_")
    try:
        L = to_lagrangian(PhysicalPoint(**{k: float(row[k]) for k in PHYS}))
        try:
            SPhenoRunner(keep_spc=True).run(minpar_from_lagrangian(L), workdir=wdir)
        except SPhenoFailure:
            out["status"] = "spheno_fail"
            return out
        try:
            res = subprocess.run([MO_DRIVER], cwd=wdir, capture_output=True, text=True, timeout=1800)
        except subprocess.TimeoutExpired:
            out["status"] = "mo_timeout"
            return out
        m = re.search(r"Omega_h2=(\S+)", res.stdout)
        s = re.search(r"sigmav_today=(\S+)", res.stdout)
        if m:
            out["omega_h2"] = float(m.group(1))
        if s:
            out["sigmav0"] = float(s.group(1))
        if not m:
            out["status"] = "mo_fail"
        return out
    finally:
        subprocess.run(["rm", "-rf", "--", wdir])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("parquet")
    ap.add_argument("--n", type=int, default=4000)
    ap.add_argument("--jobs", type=int, default=16)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    d = pd.read_parquet(a.parquet)
    d = d[d.stage >= 4].drop_duplicates(subset=PHYS)
    d = d.sample(n=min(a.n, len(d)), random_state=a.seed)
    rows = d.to_dict("records")
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

    # warm-up: compile the annihilation processes once before going parallel
    first = run_point(rows[0])
    cols = list(first.keys())
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerow(first)
        with ProcessPoolExecutor(a.jobs) as ex:
            futs = [ex.submit(run_point, r) for r in rows[1:]]
            for i, fu in enumerate(as_completed(futs), 2):
                w.writerow(fu.result())
                f.flush()
                if i % 200 == 0:
                    print(f"{i}/{len(rows)}", flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
