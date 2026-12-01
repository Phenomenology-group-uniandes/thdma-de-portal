#!/usr/bin/env python3
"""Run the whole analysis in order: scan -> post-processing -> figures.

Modes
  separable  the chains only see theory + S,T,U (+ m_h window); flavour, HiggsBounds
             and HiggsSignals are computed and stored for every point but do not shape
             the chains, so each cut can be applied (and shown) separately afterwards.
             Then the same points are post-processed on the xi grid of
             config -> higgstools.xi (deformation study).
  dense      everything in the likelihood (flavour chi2, HiggsBounds sigmoid,
             HiggsSignals chi2): the chains concentrate in the allowed region.
             No post-processing step.

Steps (all by default, in this order)
  scan   cli/scan_mcmc.py
  post   cli/run_higgstools.py on the xi grid (separable only)
  figs   <figs_dir>/<run>/stages, deformation (separable only), xi

Outputs
  <results_dir>/<type>/<run>/   scan.parquet, higgstools.parquet, one log per step, manifest.json
  <figs_dir>/<type>/<run>/      stages/, deformation/, xi/
  with <type> = type1 | type2 (config -> pipeline.model, or --model) and <run> = <mode>_<size>,
  so a test never overwrites a full run and the two Yukawa types never mix.

Usage
  .venv/bin/python cli/run_pipeline.py --mode separable --size test
  .venv/bin/python cli/run_pipeline.py --mode separable --size full
  .venv/bin/python cli/run_pipeline.py --mode dense --size full
  .venv/bin/python cli/run_pipeline.py --mode separable --size test --only figs
  .venv/bin/python cli/run_pipeline.py --mode separable --size full --from post
"""
import argparse
import datetime as dt
import json
import os
import platform
import subprocess
import sys
import time

import yaml

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
PY = sys.executable
STEPS = ["scan", "post", "figs"]
MODELS = {"THDMaII": "type2", "THDMaI": "type1"}

SCAN_FLAGS = {
    # chains see theory + S,T,U only; everything else is stored
    "separable": ["--hb", "none", "--no-hs", "--no-flavour"],
    # everything in the likelihood
    "dense": ["--hb", "sigmoid", "--hs", "--flavour"],
}


def sh(cmd, log, env):
    """Run one step, streaming stdout+stderr to its log; raise on failure."""
    with open(log, "w") as f:
        f.write("$ " + " ".join(cmd) + "\n\n")
        f.flush()
        p = subprocess.run(cmd, cwd=REPO, env=env, stdout=f, stderr=subprocess.STDOUT)
    if p.returncode != 0:
        tail = open(log).read()[-1500:]
        raise SystemExit(f"step failed (exit {p.returncode}), see {log}\n...{tail}")


def git(*args, cwd=REPO):
    try:
        return subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True,
                              check=True).stdout.strip()
    except Exception:
        return None


def versions(cfg):
    ht = cfg.get("higgstools", {})
    out = {
        "repo_commit": git("rev-parse", "HEAD"),
        "repo_dirty": bool(git("status", "--porcelain")),
        "python": platform.python_version(),
        "spheno_dir": os.path.expanduser(cfg["pipeline"]["spheno_dir"]),
        "model": cfg["pipeline"].get("model", "THDMaII"),
    }
    try:
        import importlib.metadata as md
        out["HiggsTools"] = md.version("HiggsTools")
    except Exception:
        out["HiggsTools"] = None
    for key in ("hbdataset", "hsdataset"):
        path = os.path.expanduser(ht.get(key, ""))
        out[key] = {"path": path, "tag": git("describe", "--tags", cwd=path) if os.path.isdir(path) else None}
    return out


def nrows(path):
    try:
        import polars as pl
        return pl.scan_parquet(path).select(pl.len()).collect().item()
    except Exception:
        return None


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--mode", choices=list(SCAN_FLAGS), required=True)
    ap.add_argument("--size", default="test", help="a key of config -> pipeline.sizes")
    ap.add_argument("--config", default=os.path.join(REPO, "config", "scan.yaml"))
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--only", choices=STEPS, help="run just this step")
    g.add_argument("--from", dest="start", choices=STEPS, help="start at this step")
    ap.add_argument("--model", choices=list(MODELS), help="override config -> pipeline.model")
    ap.add_argument("--nproc", type=int, help="override config -> pipeline.nproc")
    ap.add_argument("--format", default="both", choices=["pdf", "png", "both"])
    a = ap.parse_args()

    cfg = yaml.safe_load(open(a.config))
    pc = cfg["pipeline"]
    if a.model:
        pc["model"] = a.model
    model = pc.setdefault("model", "THDMaII")
    if a.size not in pc["sizes"]:
        ap.error(f"size {a.size!r} not in config -> pipeline.sizes: {list(pc['sizes'])}")
    size = pc["sizes"][a.size]
    nproc = str(a.nproc or pc["nproc"])
    run = f"{a.mode}_{a.size}"
    rdir = os.path.join(REPO, pc["results_dir"], MODELS[model], run)
    fdir = os.path.join(REPO, pc["figs_dir"], MODELS[model], run)
    os.makedirs(rdir, exist_ok=True)

    steps = [a.only] if a.only else STEPS[STEPS.index(a.start or "scan"):]
    if a.mode == "dense":
        steps = [s for s in steps if s != "post"]

    env = dict(os.environ, SPHENO_DIR=os.path.expanduser(pc["spheno_dir"]),
               THDMA_MODEL=model, PYTHONUNBUFFERED="1")
    scan = os.path.join(rdir, "scan.parquet")
    post = os.path.join(rdir, "higgstools.parquet")
    man_path = os.path.join(rdir, "manifest.json")
    manifest = json.load(open(man_path)) if os.path.exists(man_path) else {}
    manifest.update({"run": run, "model": model, "mode": a.mode, "size": a.size,
                     "nwalkers": size["nwalkers"], "nsteps": size["nsteps"], "nproc": int(nproc),
                     "versions": versions(cfg)})
    manifest.setdefault("steps", {})
    yaml.safe_dump(cfg, open(os.path.join(rdir, "config_used.yaml"), "w"), sort_keys=False)

    print(f"run {run} ({model}): steps {steps}  ->  {os.path.relpath(rdir, REPO)}", flush=True)
    for step in steps:
        t0 = time.time()
        stamp = dt.datetime.now().strftime("%H:%M:%S")
        print(f"[{stamp}] {step} ...", flush=True)
        log = os.path.join(rdir, f"{step}.log")
        if step == "scan":
            sh([PY, "cli/scan_mcmc.py", a.config, "--nwalkers", str(size["nwalkers"]),
                "--nsteps", str(size["nsteps"]), "--nproc", nproc, "--out", scan,
                *SCAN_FLAGS[a.mode]], log, env)
            info = {"rows": nrows(scan)}
        elif step == "post":
            if not os.path.exists(scan):
                raise SystemExit(f"no scan at {scan}; run the scan step first")
            sh([PY, "cli/run_higgstools.py", scan, "--config", a.config, "--nproc", nproc,
                "--out", post], log, env)
            info = {"rows": nrows(post), "xi": cfg["higgstools"]["xi"]}
        else:  # figs
            if not os.path.exists(scan):
                raise SystemExit(f"no scan at {scan}; run the scan step first")
            fmt = ["--format", a.format]
            if a.mode == "separable":
                if not os.path.exists(post):
                    raise SystemExit(f"no post-processing at {post}; run the post step first")
                sh([PY, "cli/plot_region.py", scan, "--stages", "--higgstools", post,
                    "--xi-label", "noDE", "--out", os.path.join(fdir, "stages"), *fmt],
                   os.path.join(rdir, "figs_stages.log"), env)
                sh([PY, "cli/plot_xi.py", "deformation", scan, post,
                    "--out", os.path.join(fdir, "deformation"), *fmt],
                   os.path.join(rdir, "figs_deformation.log"), env)
            else:
                # dense: stages straight from the blobs stored by the scan
                sh([PY, "cli/plot_region.py", scan, "--stages",
                    "--out", os.path.join(fdir, "stages"), *fmt],
                   os.path.join(rdir, "figs_stages.log"), env)
            sh([PY, "cli/plot_xi.py", "xi", scan, "--out", os.path.join(fdir, "xi"), *fmt],
               os.path.join(rdir, "figs_xi.log"), env)
            info = {"dir": os.path.relpath(fdir, REPO)}
        info.update({"seconds": round(time.time() - t0, 1), "finished": dt.datetime.now().isoformat(timespec="seconds")})
        manifest["steps"][step] = info
        json.dump(manifest, open(man_path, "w"), indent=2)
        print(f"           done in {info['seconds']:.0f} s  {info.get('rows', '')}", flush=True)
    print(f"run {run} finished. manifest: {os.path.relpath(man_path, REPO)}", flush=True)


if __name__ == "__main__":
    main()
