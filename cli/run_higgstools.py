#!/usr/bin/env python3
"""HiggsBounds + HiggsSignals on the scan points, with the dark-energy channel added.

For every scan point that reached SPheno (stage 3):
  1. re-run SPheno (the scan Parquet does not keep widths/couplings);
  2. for each xi in the config, add P_k -> phi phi to both CP-odd states (36, 46),
     with Gamma = xi |Z^A_{k,a0}|^2 m_k^3 / (128 pi), rescaling their other BRs;
  3. read the SLHA with HiggsTools, treating chi chi (DM, PDG 52) and phi phi
     (DE, PDG 9000007) as invisible: both end up in Decay::directInv, which feeds
     the combined `inv` channel (also through cascades such as H -> Z a, a -> inv);
  4. evaluate HiggsBounds (allowed, most sensitive limit per particle) and
     HiggsSignals (chi2 and chi2 - chi2_SM).

Output: one row per (point, xi), keyed by `pid` (row index in the scan Parquet).

Usage:
  .venv/bin/python cli/run_higgstools.py [results/scan.parquet] [--config config/scan.yaml]
                                         [--nproc N] [--max-points N] [--out FILE]
"""
import argparse
import os
import sys
from multiprocessing import Pool

import numpy as np
import polars as pl
import yaml
from tqdm import tqdm

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

from thdma import flavour                                          # noqa: E402
from thdma import higgstools as ht                                 # noqa: E402
from thdma.likelihood import PHYS_FIELDS                           # noqa: E402
from thdma.physbasis import PhysicalPoint, to_lagrangian           # noqa: E402
from thdma.spheno import SPhenoRunner, SPhenoFailure, minpar_from_lagrangian  # noqa: E402

_W = {}


def _init(cfg, flav_cfg):
    _W["cfg"] = ht.config(cfg)
    _W["flav"] = flav_cfg
    _W["runner"] = SPhenoRunner()


def process(row):
    cfg = _W["cfg"]
    phys = PhysicalPoint(**{f: float(row[f]) for f in PHYS_FIELDS})
    try:
        blocks = _W["runner"].run(minpar_from_lagrangian(to_lagrangian(phys)))
    except SPhenoFailure:
        return []
    rf = flavour.ratios(blocks)            # independent of xi
    fl = {"R_bsg": rf["bsg"], "R_bsmumu": rf["bsmumu"], "R_dms": rf["dms"],
          "chi2_flav": flavour.chi2(rf, _W["flav"])}
    rows = []
    for label, xi in cfg["xi"].items():
        rec = {"pid": int(row["pid"]), "xi_label": label, "xi": float(xi), **fl}
        text, widths = ht.add_phiphi(blocks["_spc_text"], blocks, float(xi))
        rec.update({f"gphiphi_{p}": g for p, g in widths.items()})
        try:
            rec.update(ht.evaluate(text, cfg))
        except Exception as e:          # keep going; record the failure
            rec["error"] = f"{type(e).__name__}: {e}"[:200]
        rows.append(rec)
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("parquet", nargs="?", default=os.path.join(REPO, "results", "scan.parquet"))
    ap.add_argument("--config", default=os.path.join(REPO, "config", "scan.yaml"))
    ap.add_argument("--nproc", type=int, default=None)
    ap.add_argument("--max-points", type=int, default=None, help="random subset, for tests")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--out")
    ap.add_argument("--mchi", type=float, default=None,
                    help="override the DM mass of every point (m_chi does not change theory, S,T,U or flavour)")
    ap.add_argument("--subset", default=None,
                    help="earlier run_higgstools.py output: keep only its points allowed by flavour at xi = 0")
    a = ap.parse_args()

    full = yaml.safe_load(open(a.config))
    cfg = full["higgstools"]
    flav_cfg = full.get("flavour")
    out = a.out or os.path.join(REPO, cfg.get("out", "results/higgstools.parquet"))
    df = (pl.read_parquet(a.parquet).with_row_index("pid")
            .filter(pl.col("stage") >= 3))
    if a.subset:
        fl_max = (flav_cfg or {}).get("chi2_max", 7.815)
        keep = (pl.read_parquet(a.subset).filter((pl.col("xi") == 0) & (pl.col("chi2_flav") <= fl_max))
                  .select(pl.col("pid").cast(df["pid"].dtype)))
        df = df.join(keep, on="pid")
    if a.mchi is not None:
        df = df.with_columns(pl.lit(a.mchi).alias("mchi"))
    if a.max_points and a.max_points < df.height:
        df = df.sample(a.max_points, seed=a.seed)
    rows_in = df.select(["pid", *PHYS_FIELDS]).to_dicts()
    print(f"{len(rows_in)} points x {len(cfg['xi'])} xi values -> {out}", file=sys.stderr)

    res = []
    with Pool(a.nproc, initializer=_init, initargs=(cfg, flav_cfg)) as pool:
        for r in tqdm(pool.imap_unordered(process, rows_in, chunksize=8), total=len(rows_in)):
            res.extend(r)
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    res = pl.DataFrame(res, infer_schema_length=None)
    res.write_parquet(out)
    if "error" in res.columns:
        print("errors:", res.filter(pl.col("error").is_not_null()).height, file=sys.stderr)
    print(res.group_by("xi_label").agg(pl.len(), pl.col("hb_allowed").mean().alias("frac_HB"),
                                       (pl.col("hs_dchi2") <= cfg["hs_dchi2_max"]).mean().alias("frac_HS"))
          .sort("xi_label"), file=sys.stderr)


if __name__ == "__main__":
    main()
