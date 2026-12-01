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


class _ProposalRecorder:
    """Vectorised log-prob for emcee that evaluates proposals on a pool and
    records every one of them (including theory/SPheno rejections).

    emcee only exposes the *chain state* through state.blobs, where a rejected
    proposal shows up as a copy of the previous point. Running with
    vectorize=True hands us the raw proposals in the main process instead.
    """

    def __init__(self, model, pool):
        self.model, self.pool = model, pool
        self.names = model.blob_names()
        self.step = 1        # step the next proposals belong to
        self.started = False # first call is emcee evaluating the initial walkers
        self.rows = []
        self._pending = []   # indices into rows of the current step's proposals

    def __call__(self, coords):
        f = self.model.log_posterior
        results = self.pool.map(f, coords) if self.pool else [f(c) for c in coords]
        initial = not self.started
        self.started = True
        for r in results:
            rec = dict(zip(self.names, map(float, r[1:])))
            rec.update(self.model.fixed)   # keep the file self-describing
            rec["log_post"] = float(r[0])
            rec["step"] = 0 if initial else self.step
            rec["accepted"] = initial   # initial walkers are the chain start
            if not initial:
                self._pending.append(len(self.rows))
            self.rows.append(rec)
        return results

    def close_step(self, chain_coords):
        """Mark which of this step's proposals the walkers moved to."""
        chain = {tuple(c) for c in np.asarray(chain_coords)}
        free = self.model.free
        for i in self._pending:
            rec = self.rows[i]
            if tuple(rec[n] for n in free) in chain:
                rec["accepted"] = True
        self._pending = []
        self.step += 1


def make_moves(kind):
    """emcee proposal moves. 'stretch' is emcee's default; 'mixed' adds
    differential-evolution moves, which follow narrow, curved allowed regions
    (e.g. the cos(beta-alpha)-tan(beta) funnel) better than the stretch move."""
    if kind in (None, "stretch"):
        return None
    if kind == "mixed":
        return [(emcee.moves.StretchMove(), 0.5),
                (emcee.moves.DEMove(), 0.4),
                (emcee.moves.DESnookerMove(), 0.1)]
    raise ValueError(f"unknown moves {kind!r}; use 'stretch' or 'mixed'")


def run_scan(model, nwalkers=64, nsteps=400, nproc=None, seed=0,
             out="results/scan.parquet", progress=True, flush_every=20,
             init_max_tries=200, moves="stretch"):
    """Run the MCMC and stream every proposal to a Parquet file.

    Each row is one log-posterior evaluation, with `stage` (0 outside box,
    1 theory-rejected, 2 SPheno-failed, 3 evaluated), `step` (0 = initial
    walkers) and `accepted` (True if a walker moved there). The chain itself is
    the accepted rows; rejected ones map what each cut excludes.
    """
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    rng = np.random.default_rng(seed)
    p0 = init_walkers(model, nwalkers, rng, max_tries=init_max_tries)
    names = model.blob_names()

    from multiprocessing import Pool
    pool = Pool(nproc) if (nproc is None or nproc > 1) else None
    try:
        rec = _ProposalRecorder(model, pool)
        sampler = emcee.EnsembleSampler(
            nwalkers, model.ndim, rec, vectorize=True, moves=make_moves(moves),
            blobs_dtype=[(n, float) for n in names])
        for state in tqdm(sampler.sample(p0, iterations=nsteps, store=False),
                          total=nsteps, disable=not progress, desc="mcmc"):
            rec.close_step(state.coords)
            if rec.step % flush_every == 0:
                _write(rec.rows, out)
        _write(rec.rows, out)
        rows = rec.rows
        n_eval = sum(r["stage"] >= 3 for r in rows)
        n_hb = sum(r["stage"] == 4 for r in rows)
        n_acc = sum(r["accepted"] and r["step"] > 0 for r in rows)
        n_prop = sum(r["step"] > 0 for r in rows)
        print(f"{n_prop} proposals ({n_acc} accepted, {100*n_acc/max(n_prop,1):.1f}%), "
              f"{n_eval} reached SPheno+STU"
              + (f", {n_hb} passed HiggsBounds" if model.higgstools is not None else "")
              + f"; wrote {out}")
        return sampler
    finally:
        if pool is not None:
            pool.close()
            pool.join()


def _write(rows, out):
    if rows:
        pl.DataFrame(rows).write_parquet(out)
