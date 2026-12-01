#!/usr/bin/env python3
"""Run the 2HDM+a parameter-space MCMC from a YAML config.

Usage:
  .venv/bin/python cli/scan_mcmc.py [config/scan.yaml] [--nsteps N] [--nwalkers N]
                                    [--nproc N] [--out FILE]
"""
import argparse
import os
import sys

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
    if lk.get("higgstools"):
        kw["higgstools"] = cfg.get("higgstools", {})
        kw["higgsbounds_mode"] = lk.get("higgsbounds_mode", "sigmoid")
        kw["higgsbounds_width"] = lk.get("higgsbounds_width", 0.1)
        kw["higgssignals_chi2"] = lk.get("higgssignals_chi2", True)
    kw["flavour"] = cfg.get("flavour")
    kw["flavour_chi2"] = lk.get("flavour_chi2", True)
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
    ap.add_argument("--no-higgstools", action="store_true",
                    help="theory + S,T,U only (ignore likelihood.higgstools)")
    ap.add_argument("--hs", dest="hs", action="store_true", default=None,
                    help="HiggsSignals chi2 in the likelihood (overrides config)")
    ap.add_argument("--no-hs", dest="hs", action="store_false",
                    help="HiggsSignals only stored, not in the likelihood (overrides config)")
    ap.add_argument("--hb", dest="hb_mode", choices=["hard", "sigmoid", "none"], default=None,
                    help="HiggsBounds in the likelihood: hard cut, smooth sigmoid, or stored only "
                         "(overrides config)")
    ap.add_argument("--flavour", dest="flav", action="store_true", default=None,
                    help="flavour chi2 in the likelihood (overrides config)")
    ap.add_argument("--no-flavour", dest="flav", action="store_false",
                    help="flavour only stored, not in the likelihood (overrides config)")
    args = ap.parse_args()

    cfg = yaml.safe_load(open(args.config))
    if args.no_higgstools:
        cfg.setdefault("likelihood", {})["higgstools"] = False
    if args.hb_mode is not None:
        cfg.setdefault("likelihood", {})["higgsbounds_mode"] = args.hb_mode
    if args.flav is not None:
        cfg.setdefault("likelihood", {})["flavour_chi2"] = args.flav
    if args.hs is not None:
        cfg.setdefault("likelihood", {})["higgssignals_chi2"] = args.hs
    model = build_model(cfg)
    if model.higgstools is not None:
        print(f"HiggsTools on: HB={model.higgsbounds_mode}, HS chi2={model.higgssignals_chi2}, "
              f"xi {'free' if 'log10xi' in model.free else 'fixed'}", file=sys.stderr)
    print(f"flavour chi2 in likelihood: {model.flavour_chi2}", file=sys.stderr)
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
