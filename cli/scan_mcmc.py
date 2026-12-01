#!/usr/bin/env python3
"""Run the 2HDM+a parameter-space MCMC from a YAML config.

Usage:
  .venv/bin/python cli/scan_mcmc.py [config/scan.yaml] [--nsteps N] [--nwalkers N]
                                    [--nproc N] [--out FILE]
"""
import argparse
import os

import yaml

from thdma.likelihood import Model
from thdma.spheno import SPhenoRunner
from thdma.stu import STUData
from thdma.mcmc import run_scan

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def build_model(cfg):
    stu = STUData(**{k: _astuple(v) for k, v in cfg.get("stu", {}).items()}) if cfg.get("stu") else None
    lk = cfg.get("likelihood", {})
    kw = dict(spec=cfg["parameters"], runner=SPhenoRunner(),
              mh_window=tuple(lk["mh_window"]) if lk.get("mh_window") else None,
              use_unitarity=lk.get("use_unitarity", True),
              use_bfb=lk.get("use_bfb", True),
              use_vacuum_global=lk.get("use_vacuum_global", False),
              require_a_lighter=lk.get("require_a_lighter", False))
    if stu is not None:
        kw["stu"] = stu
    return Model(**kw)


def _astuple(v):
    return tuple(tuple(r) for r in v) if isinstance(v, list) and v and isinstance(v[0], list) else tuple(v)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config", nargs="?", default=os.path.join(REPO, "config", "scan.yaml"))
    ap.add_argument("--nsteps", type=int)
    ap.add_argument("--nwalkers", type=int)
    ap.add_argument("--nproc", type=int)
    ap.add_argument("--seed", type=int)
    ap.add_argument("--out")
    args = ap.parse_args()

    cfg = yaml.safe_load(open(args.config))
    model = build_model(cfg)
    mc = cfg.get("mcmc", {})
    out = args.out or mc.get("out", "results/scan.parquet")
    if not os.path.isabs(out):
        out = os.path.join(REPO, out)
    run_scan(
        model,
        nwalkers=args.nwalkers or mc.get("nwalkers", 64),
        nsteps=args.nsteps or mc.get("nsteps", 400),
        nproc=args.nproc if args.nproc is not None else mc.get("nproc"),
        seed=args.seed if args.seed is not None else mc.get("seed", 0),
        out=out,
        init_max_tries=mc.get("init_max_tries", 200),
        moves=mc.get("moves", "stretch"),
    )


if __name__ == "__main__":
    main()
