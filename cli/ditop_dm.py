#!/usr/bin/env python3
"""Di-top scenario: relic density for chain points with m_a in the t tbar threshold window.

Takes HiggsBounds-allowed type-I chain points with m_a in [--ma-lo, --ma-hi], and for
each one scans m_chi x y_chi with SPheno + micrOMEGAs (no DE channel). Stores, per run,
Omega h^2, <sigma v>_0 and what the DE post-processing needs: masses, total widths,
BR(-> t tbar), BR(-> chi chibar) of Ah2/Ah3 and their a0 admixtures.

Usage:
  SPHENO_DIR=~/HEP/SPheno-4.0.8 THDMA_MODEL=THDMaI python cli/ditop_dm.py \
      results/type1/dense_full/scan.parquet --npts 150 --jobs 24 --out results/ditop/runs.csv
"""
import argparse
import csv
import itertools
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
from thdma.observables import extract                              # noqa: E402

PHYS = ["tanb", "cba", "mh", "mH", "mA", "mHc", "ma", "sintheta",
        "lam5", "lamP1", "lamP2", "lama", "mchi", "ychi"]
MO_DRIVER = os.path.expanduser("~/HEP/micromegas_7.1.1/THDMaI/main_test")
PDG_CHI = 52


def br_to(decay, pair):
    if decay is None:
        return 0.0
    return sum(br for br, ds in decay[1] if sorted(abs(x) for x in ds) == pair)


def run_one(args):
    row, pid = args
    out = {k: row[k] for k in PHYS}
    out.update(pid=pid, log10xi_chain=row.get("log10xi", np.nan),
               omega_h2=np.nan, sigmav0=np.nan, status="ok")
    wdir = tempfile.mkdtemp(prefix="ditop_")
    try:
        L = to_lagrangian(PhysicalPoint(**{k: float(row[k]) for k in PHYS}))
        try:
            blocks = SPhenoRunner(keep_spc=True).run(minpar_from_lagrangian(L), workdir=wdir)
        except SPhenoFailure:
            out["status"] = "spheno_fail"
            return out
        obs = extract(blocks)
        dec = blocks["decays"]
        for tag, pdg, za in (("a2", 36, obs.za_a2), ("a3", 46, obs.za_a3)):
            d = dec.get(pdg)
            out[f"m_{tag}"] = obs.m_Ah2 if tag == "a2" else obs.m_Ah3
            out[f"w_{tag}"] = d[0] if d else np.nan
            out[f"brtt_{tag}"] = br_to(d, [6, 6])
            out[f"brchi_{tag}"] = br_to(d, [PDG_CHI, PDG_CHI])
            out[f"za_{tag}"] = za
        try:
            res = subprocess.run([MO_DRIVER], cwd=wdir, capture_output=True, text=True, timeout=1800)
        except subprocess.TimeoutExpired:
            out["status"] = "mo_timeout"
            return out
        m = re.search(r"Omega_h2=(\S+)", res.stdout)
        s = re.search(r"sigmav_today=(\S+)", res.stdout)
        out["omega_h2"] = float(m.group(1)) if m else np.nan
        out["sigmav0"] = float(s.group(1)) if s else np.nan
        if not m:
            out["status"] = "mo_fail"
        return out
    finally:
        subprocess.run(["rm", "-rf", "--", wdir])


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("parquet")
    ap.add_argument("--ma-lo", type=float, default=340.0)
    ap.add_argument("--ma-hi", type=float, default=380.0)
    ap.add_argument("--npts", type=int, default=150)
    ap.add_argument("--mchi", default="140,150,160,165,170,175,180,185,190,200,220")
    ap.add_argument("--y", default="0.1,0.3,1.0")
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--seed", type=int, default=2)
    ap.add_argument("--random", type=int, default=0,
                    help="if > 0: this many random (m_chi, y) per point instead of the grid")
    ap.add_argument("--ratio", default="0.42,1.2", help="m_chi/m_a range for --random")
    ap.add_argument("--mchi-range", default="",
                    help="if set (lo,hi in GeV): m_chi uniform in this range, independent of m_a (overrides --ratio)")
    ap.add_argument("--yrange", default="0.01,3.5", help="y range (log-uniform) for --random")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    d = pd.read_parquet(a.parquet)
    d = d[(d.stage >= 4) & (d.ma >= a.ma_lo) & (d.ma <= a.ma_hi)]
    d = d.drop_duplicates(subset=PHYS[:12]).sample(frac=1, random_state=a.seed).head(a.npts)
    base = d.to_dict("records")
    mchis = [float(x) for x in a.mchi.split(",")]
    ys = [float(x) for x in a.y.split(",")]
    tasks = []
    rng = np.random.default_rng(a.seed)
    rlo, rhi = (float(x) for x in a.ratio.split(","))
    ylo, yhi = (float(x) for x in a.yrange.split(","))
    for pid, r in enumerate(base):
        if a.random > 0:
            mc = (rng.uniform(*(float(x) for x in a.mchi_range.split(",")), a.random) if a.mchi_range
                  else rng.uniform(rlo, rhi, a.random) * r["ma"])
            pairs = zip(mc,
                        10**rng.uniform(np.log10(ylo), np.log10(yhi), a.random))
        else:
            pairs = itertools.product(mchis, ys)
        for mc, y in pairs:
            tasks.append((dict(r, mchi=float(mc), ychi=float(y)), pid))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)
    print(f"{len(base)} points, {len(tasks)} runs", flush=True)

    first = run_one(tasks[0])            # warm-up (compiles micrOMEGAs processes once)
    cols = list(first.keys())
    with open(a.out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerow(first)
        with ProcessPoolExecutor(a.jobs) as ex:
            futs = [ex.submit(run_one, t) for t in tasks[1:]]
            for i, fu in enumerate(as_completed(futs), 2):
                w.writerow(fu.result())
                f.flush()
                if i % 500 == 0:
                    print(f"{i}/{len(tasks)}", flush=True)
    print("DONE", flush=True)


if __name__ == "__main__":
    main()
