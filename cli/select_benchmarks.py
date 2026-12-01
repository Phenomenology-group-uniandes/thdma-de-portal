#!/usr/bin/env python3
"""Pick new benchmark points from a separable pipeline run.

A candidate must pass every stage: theory, S,T,U (95% CL), flavour, HiggsBounds
and HiggsSignals, both without dark energy and at the largest xi of the
post-processing grid (so it stays allowed whatever the DE channel does).

For each benchmark of the current points file we keep its dark-energy inputs
(C5, Lambda5, cs2, kappa, Za) and its role (target m_a), and replace the
2HDM+a parameters by an allowed point with |m_a - target| < --window and
sin(theta) >= --min-sintheta (so that a is produced at the LHC), choosing the
most comfortably allowed one: minimum of
    dchi2_HS / hs_max + chi2_flav / flav_max + r_HB      (at xi = 0).
Benchmarks that share the same target m_a share the same 2HDM+a point.

Usage:
  .venv/bin/python cli/select_benchmarks.py results/separable_test \
        [--points points/benchmarks.json] [--out points/benchmarks.json]
"""
import argparse
import json
import os

import numpy as np
import polars as pl
import yaml

from thdma.likelihood import PHYS_FIELDS
from thdma.stu import GFITTER_2018 as stu

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CHI2_STU = 7.815

# role of each benchmark: target mass of the singlet-like CP-odd state
TARGETS = {
    "P1": 365.0,   # near the t tbar threshold (di-top excess region)
    "P2": 365.0,
    "P3": 365.0,
    "P4": 750.0,   # heavy (the scan stops at m_a = 800 GeV)
    "P5": 250.0,   # light, above the chi chi threshold
}
NEW_NAMES = {
    "P1": "P1_quintessence_ma{ma}",
    "P2": "P2_kessence_cs2_0p1_ma{ma}",
    "P3": "P3_kessence_cs2_0p01_kappa0p5_Za0p8_ma{ma}",
    "P4": "P4_heavy_ma{ma}_cs2_0p1",
    "P5": "P5_light_ma{ma}_cs2_0p05",
}
DE_KEYS = ["C5", "Lambda5", "cs2", "kappa", "Za"]


def allowed_points(run, cfg):
    scan = pl.read_parquet(os.path.join(run, "scan.parquet")).with_row_index("pid") \
             .filter(pl.col("stage") >= 3)
    chi2 = np.array([stu.chi2(s, t, u) for s, t, u in scan.select(["S", "T", "U"]).iter_rows()])
    scan = scan.with_columns(pl.Series("chi2_stu", chi2)).filter(pl.col("chi2_stu") <= CHI2_STU)
    ht = pl.read_parquet(os.path.join(run, "higgstools.parquet"))
    fl_max = cfg.get("flavour", {}).get("chi2_max", 7.815)
    hs_max = cfg["higgstools"].get("hs_dchi2_max", 6.18)
    ok = (pl.col("hb_allowed") & (pl.col("hs_dchi2") <= hs_max) & (pl.col("chi2_flav") <= fl_max))
    xmax = ht["xi"].max()
    good0 = ht.filter((pl.col("xi") == 0) & ok).select("pid", pl.col("hs_dchi2").alias("hs0"),
                                                       pl.col("hb_obs_max").alias("hb0"), "chi2_flav")
    goodx = ht.filter((pl.col("xi") == xmax) & ok).select("pid", pl.col("hs_dchi2").alias("hsx"),
                                                          pl.col("hb_obs_max").alias("hbx"))
    return scan.join(good0, on="pid").join(goodx, on="pid"), xmax


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run", help="results/<mode>_<size> of a separable pipeline run")
    ap.add_argument("--points", default=os.path.join(REPO, "points", "benchmarks.json"))
    ap.add_argument("--out", default=None, help="default: overwrite --points")
    ap.add_argument("--config", default=None, help="default: <run>/config_used.yaml")
    ap.add_argument("--window", type=float, default=15.0, help="|m_a - target| window [GeV]")
    ap.add_argument("--min-sintheta", type=float, default=0.2)
    a = ap.parse_args()

    cfg = yaml.safe_load(open(a.config or os.path.join(a.run, "config_used.yaml")))
    d, xmax = allowed_points(a.run, cfg)
    fl_max = cfg.get("flavour", {}).get("chi2_max", 7.815)
    hs_max = cfg["higgstools"].get("hs_dchi2_max", 6.18)
    d = d.with_columns((pl.col("hs0") / hs_max + pl.col("chi2_flav") / fl_max
                        + pl.col("hb0")).alias("score"))
    print(f"{d.height} points pass every stage at xi = 0 and xi = {xmax:g}")
    if d.height == 0:
        raise SystemExit("no allowed points: run a larger scan")

    old = json.load(open(a.points))
    defaults = old["defaults"]
    chosen = {}
    new_points = {}
    for key, target in TARGETS.items():
        name_old = next(n for n in old["points"] if n.startswith(key + "_"))
        p_old = {**defaults, **old["points"][name_old]}
        if target not in chosen:
            win = d.filter(((pl.col("ma") - target).abs() < a.window)
                           & (pl.col("sintheta") >= a.min_sintheta))
            if win.height == 0:
                raise SystemExit(f"no allowed point with |m_a - {target}| < {a.window} and "
                                 f"sin(theta) >= {a.min_sintheta}; widen the window or scan more")
            chosen[target] = win.sort("score").row(0, named=True)
            print(f"  m_a = {target:g}: {win.height} candidates in the window")
        c = chosen[target]
        pt = {f: round(float(c[f]), 6) for f in PHYS_FIELDS}
        pt.update({k: p_old[k] for k in DE_KEYS})
        name = NEW_NAMES[key].format(ma=int(round(c["ma"])))
        new_points[name] = pt
        print(f"{name:45s} pid={c['pid']:7d} ma={c['ma']:.1f} mA={c['mA']:.1f} mH={c['mH']:.1f} "
              f"mHc={c['mHc']:.1f} tanb={c['tanb']:.2f} cba={c['cba']:+.3f} sth={c['sintheta']:.2f} "
              f"chi2_flav={c['chi2_flav']:.2f} dchi2_HS={c['hs0']:.2f} r_HB={c['hb0']:.2f} "
              f"(xi_max: dchi2_HS={c['hsx']:.2f} r_HB={c['hbx']:.2f})")

    out = {
        "_comment": ("Type-II 2HDM+a + DE portal. Masses in GeV. 2HDM+a parameters are the canonically "
                     "normalised (effective) ones; DE parameters: C5, Lambda5 [GeV], cs2, kappa, Za. "
                     f"2HDM+a parameters selected by cli/select_benchmarks.py from {os.path.relpath(a.run, REPO)}: "
                     "each point passes theory, S,T,U, flavour, HiggsBounds and HiggsSignals at xi = 0 and "
                     f"xi = {xmax:g} GeV^-2, has sin(theta) >= {a.min_sintheta} and is the most comfortably "
                     "allowed point near its target m_a. DE inputs and roles kept from the previous benchmarks."),
        "defaults": {k: defaults[k] for k in DE_KEYS},
        "points": new_points,
    }
    path = a.out or a.points
    json.dump(out, open(path, "w"), indent=2)
    open(path, "a").write("\n")
    print("wrote", os.path.relpath(path, REPO))


if __name__ == "__main__":
    main()
