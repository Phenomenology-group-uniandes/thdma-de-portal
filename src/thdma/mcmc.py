"""emcee driver for the 2HDM+a scan: parallel, with Parquet output.

Walkers are initialised by rejection on points that fully evaluate (reach a
finite log-posterior), so the ensemble does not start stuck at -inf. Each
log-posterior call runs SPheno in its own temp dir, so a multiprocessing Pool
scales across cores.
"""
import os

import emcee
import numpy as np
import polars as pl
from tqdm import tqdm


def init_walkers(model, nwalkers, rng, max_tries=200):
    """Draw nwalkers starting points with finite log-posterior (rejection)."""
    pos, tries = [], 0
    pbar = tqdm(total=nwalkers, desc="init walkers")
    while len(pos) < nwalkers and tries < nwalkers * max_tries:
        theta = rng.uniform(model.lo, model.hi)
        tries += 1
        logp = model.log_posterior(theta)[0]
        if np.isfinite(logp):
            pos.append(theta)
            pbar.update(1)
    pbar.close()
    if len(pos) < nwalkers:
        raise RuntimeError(f"only {len(pos)}/{nwalkers} viable start points in {tries} tries; "
                           "widen ranges or relax constraints")
    return np.array(pos)


def run_scan(model, nwalkers=64, nsteps=400, nproc=None, seed=0,
             out="results/scan.parquet", progress=True, flush_every=20,
             init_max_tries=200):
    """Run the MCMC and stream all evaluated points to a Parquet file.

    Every proposed point that reaches a finite log-posterior is recorded (not
    just the thinned chain), which is what we want for mapping the allowed region.
    """
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    rng = np.random.default_rng(seed)
    p0 = init_walkers(model, nwalkers, rng, max_tries=init_max_tries)
    names = model.blob_names()

    from multiprocessing import Pool
    pool = Pool(nproc) if (nproc is None or nproc > 1) else None
    try:
        sampler = emcee.EnsembleSampler(
            nwalkers, model.ndim, model.log_posterior,
            pool=pool, blobs_dtype=[(n, float) for n in names])
        rows, step = [], 0
        for state in tqdm(sampler.sample(p0, iterations=nsteps, store=False),
                          total=nsteps, disable=not progress, desc="mcmc"):
            step += 1
            logprob = np.atleast_1d(state.log_prob)
            for w, blob in enumerate(state.blobs):
                rec = {n: float(blob[n]) for n in names}
                rec.update(model.fixed)   # keep the file self-describing
                rec["log_post"] = float(logprob[w])
                rec["step"] = step
                rows.append(rec)
            if step % flush_every == 0:
                _write(rows, out)
        _write(rows, out)
        n_eval = sum(r["stage"] == 3 for r in rows)
        print(f"{len(rows)} proposals, {n_eval} evaluated (reached SPheno+STU); wrote {out}")
        return sampler
    finally:
        if pool is not None:
            pool.close()
            pool.join()


def _write(rows, out):
    if rows:
        pl.DataFrame(rows).write_parquet(out)
