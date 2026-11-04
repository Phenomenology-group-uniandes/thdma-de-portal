"""Log-posterior for the 2HDM+a parameter scan, layered cheap -> expensive.

Flow for one point (vector of the free parameters, in physical units):
  1. range prior              (reject outside the box)
  2. physical -> Lagrangian   (masses in, lambdas solved analytically)
  3. theory cut               (unitarity + BFB + global minimum)  -> no SPheno if it fails
  4. SPheno                   (reject tachyon / non-convergence)
  5. S,T,U Gaussian           (+ optional Higgs-mass window and user hooks)

Free parameters are a subset of the PhysicalPoint fields; the rest are fixed.
Each entry of `spec` is a float (fixed) or a (min, max) pair (sampled).
"""
from dataclasses import dataclass, field

import numpy as np

from .physbasis import PhysicalPoint, to_lagrangian
from .constraints import unitarity, bounded_below, global_minimum
from .spheno import SPhenoRunner, minpar_from_lagrangian, SPhenoFailure
from .observables import extract
from .stu import STUData, GFITTER_2018

PHYS_FIELDS = ["tanb", "cba", "mh", "mH", "mA", "mHc", "ma", "sintheta",
               "lam5", "lamP1", "lamP2", "lama", "mchi", "ychi"]

# sensible fixed defaults if a field is omitted from the spec
DEFAULTS = {"cba": 0.0, "mh": 125.1, "mchi": 100.0, "ychi": 0.0}


@dataclass
class Model:
    spec: dict                                  # {field: float | (min, max)}
    runner: SPhenoRunner = None
    stu: STUData = field(default_factory=lambda: GFITTER_2018)
    mh_window: tuple | None = None              # (central, sigma) Gaussian on loop m_h; None = off
    use_unitarity: bool = True                  # eq. (16) perturbative unitarity
    use_bfb: bool = True                        # eq. (18) bounded from below
    use_vacuum_global: bool = False             # panic-vacuum (global minimum); strict, off by default
    require_a_lighter: bool = False             # reject if m_Ah2 > m_Ah3 (labelling only; off by default)
    hooks: tuple = ()                           # extra callables obs -> loglike (e.g. HiggsTools)

    def __post_init__(self):
        self.free = [f for f in PHYS_FIELDS if isinstance(self.spec.get(f), (list, tuple))]
        self.lo = np.array([self.spec[f][0] for f in self.free])
        self.hi = np.array([self.spec[f][1] for f in self.free])
        self.fixed = {f: (self.spec[f] if f in self.spec and not isinstance(self.spec[f], (list, tuple))
                          else DEFAULTS.get(f, 0.0))
                      for f in PHYS_FIELDS if f not in self.free}
        if self.runner is None:
            self.runner = SPhenoRunner()

    @property
    def ndim(self):
        return len(self.free)

    def physical(self, theta) -> PhysicalPoint:
        d = dict(self.fixed)
        d.update(zip(self.free, theta))
        return PhysicalPoint(**{f: float(d[f]) for f in PHYS_FIELDS})

    def log_prior(self, theta) -> float:
        if np.any(theta < self.lo) or np.any(theta > self.hi):
            return -np.inf
        return 0.0

    def theory_ok(self, L) -> bool:
        if self.use_unitarity and not unitarity(L)[0]:
            return False
        if self.use_bfb and not bounded_below(L):
            return False
        if self.use_vacuum_global and not global_minimum(L):
            return False
        return True

    def blob_names(self):
        return (self.free_meta() + ["lam1", "lam2", "lam3", "lam4",
                "S", "T", "U", "mh_out", "m_Ah2", "m_Ah3", "za_a2", "za_a3", "stage"])

    def free_meta(self):
        return list(self.free)

    def log_posterior(self, theta):
        """Returns (logP, blob). `stage` in the blob marks how far the point got:
        0 outside box, 1 theory-rejected, 2 SPheno-failed, 3 evaluated."""
        theta = np.asarray(theta, float)
        nan = float("nan")
        base = list(theta)
        if not np.isfinite(self.log_prior(theta)):
            return (-np.inf, *base, *([nan] * 4), *([nan] * 8), 0)

        L = to_lagrangian(self.physical(theta))
        lams = [L.lam1, L.lam2, L.lam3, L.lam4]
        if not self.theory_ok(L):
            return (-np.inf, *base, *lams, *([nan] * 8), 1)

        try:
            blocks = self.runner.run(minpar_from_lagrangian(L))
        except SPhenoFailure:
            return (-np.inf, *base, *lams, *([nan] * 8), 2)
        obs = extract(blocks)

        if self.require_a_lighter and not (obs.m_Ah2 <= obs.m_Ah3):
            return (-np.inf, *base, *lams, obs.S, obs.T, obs.U, obs.mh,
                    obs.m_Ah2, obs.m_Ah3, obs.za_a2, obs.za_a3, 2)
        if not np.isfinite(obs.S) or not np.isfinite(obs.T):
            return (-np.inf, *base, *lams, obs.S, obs.T, obs.U, obs.mh,
                    obs.m_Ah2, obs.m_Ah3, obs.za_a2, obs.za_a3, 2)

        logp = self.stu.loglike(obs.S, obs.T, obs.U)
        if self.mh_window is not None:
            c, s = self.mh_window
            logp += -0.5 * ((obs.mh - c) / s) ** 2
        for hook in self.hooks:
            logp += hook(obs, blocks)

        tail = (*base, *lams, obs.S, obs.T, obs.U, obs.mh,
                obs.m_Ah2, obs.m_Ah3, obs.za_a2, obs.za_a3, 3)
        return (float(logp) if np.isfinite(logp) else -np.inf, *tail)

    def __call__(self, theta):
        return self.log_posterior(theta)
