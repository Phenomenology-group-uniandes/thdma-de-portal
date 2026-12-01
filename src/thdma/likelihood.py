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
from . import flavour

PHYS_FIELDS = ["tanb", "cba", "mh", "mH", "mA", "mHc", "ma", "sintheta",
               "lam5", "lamP1", "lamP2", "lama", "mchi", "ychi"]

# non-2HDM+a parameters that can be scanned too (they do not enter SPheno)
#   log10xi: log10(xi / GeV^-2), xi = C5^2/(Za Lambda5^2) (1+cs2)^2/(kappa^2 cs^3);
#            only used when the HiggsTools stage is on (Gamma(P_k -> phi phi))
EXTRA_FIELDS = ["log10xi"]

# sensible fixed defaults if a field is omitted from the spec
DEFAULTS = {"cba": 0.0, "mh": 125.1, "mchi": 100.0, "ychi": 0.0, "log10xi": None}

HT_BLOBS = ["hb_allowed", "hb_obs_max", "hs_dchi2", "brinv_36", "brinv_46"]
FLAV_BLOBS = ["R_bsg", "R_bsmumu", "R_dms", "chi2_flav"]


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
    hooks: tuple = ()                           # extra callables obs -> loglike
    higgstools: dict | None = None              # HiggsTools config (thdma.higgstools); None = off
    higgsbounds_mode: str = "sigmoid"           # with higgstools: "hard" (-inf if r > 1),
                                                #   "sigmoid" (log L = -log(1 + e^{(r-1)/w})), "none"
    higgsbounds_width: float = 0.1              # w of the sigmoid in r = obsRatio
    higgssignals_chi2: bool = True              # with higgstools: add -1/2 (chi2_HS - chi2_SM) to logP
    flavour: dict | None = None                 # flavour reference values (thdma.flavour); None = defaults
    flavour_chi2: bool = True                   # add -1/2 chi2_flav to logP (always computed and stored)

    def __post_init__(self):
        fields = PHYS_FIELDS + EXTRA_FIELDS
        self.free = [f for f in fields if isinstance(self.spec.get(f), (list, tuple))]
        self.lo = np.array([self.spec[f][0] for f in self.free])
        self.hi = np.array([self.spec[f][1] for f in self.free])
        self.fixed = {f: (self.spec[f] if f in self.spec and not isinstance(self.spec[f], (list, tuple))
                          else DEFAULTS.get(f, 0.0))
                      for f in fields if f not in self.free}
        if self.fixed.get("log10xi", 0) is None:
            del self.fixed["log10xi"]          # no DE channel unless given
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

    def xi(self, theta) -> float:
        """xi [GeV^-2] for this point (0 if log10xi is neither scanned nor fixed)."""
        if "log10xi" in self.free:
            return 10.0 ** float(theta[self.free.index("log10xi")])
        if "log10xi" in self.fixed:
            return 10.0 ** float(self.fixed["log10xi"])
        return 0.0

    def blob_names(self):
        return (self.free_meta() + ["lam1", "lam2", "lam3", "lam4",
                "S", "T", "U", "mh_out", "m_Ah2", "m_Ah3", "za_a2", "za_a3"]
                + FLAV_BLOBS + HT_BLOBS + ["stage"])

    def free_meta(self):
        return list(self.free)

    def log_posterior(self, theta):
        """Returns (logP, blob). `stage` in the blob marks how far the point got:
        0 outside box, 1 theory-rejected, 2 SPheno-failed, 3 evaluated (S,T,U);
        with HiggsTools on: 3 = HiggsBounds-excluded (r > 1), 4 = passes HiggsBounds.
        Flavour and HB/HS values are always stored; `flavour_chi2`,
        `higgsbounds_mode` and `higgssignals_chi2` decide whether they enter logP.
        Theory and SPheno failures stay hard cuts (an inconsistent point is not
        'slightly excluded')."""
        theta = np.asarray(theta, float)
        nan = float("nan")
        base = list(theta)
        no_ht = [nan] * len(HT_BLOBS)
        no_fl = [nan] * len(FLAV_BLOBS)
        if not np.isfinite(self.log_prior(theta)):
            return (-np.inf, *base, *([nan] * 4), *([nan] * 8), *no_fl, *no_ht, 0)

        L = to_lagrangian(self.physical(theta))
        lams = [L.lam1, L.lam2, L.lam3, L.lam4]
        if not self.theory_ok(L):
            return (-np.inf, *base, *lams, *([nan] * 8), *no_fl, *no_ht, 1)

        try:
            blocks = self.runner.run(minpar_from_lagrangian(L))
        except SPhenoFailure:
            return (-np.inf, *base, *lams, *([nan] * 8), *no_fl, *no_ht, 2)
        obs = extract(blocks)
        spec = (obs.S, obs.T, obs.U, obs.mh, obs.m_Ah2, obs.m_Ah3, obs.za_a2, obs.za_a3)

        if self.require_a_lighter and not (obs.m_Ah2 <= obs.m_Ah3):
            return (-np.inf, *base, *lams, *spec, *no_fl, *no_ht, 2)
        if not np.isfinite(obs.S) or not np.isfinite(obs.T):
            return (-np.inf, *base, *lams, *spec, *no_fl, *no_ht, 2)

        rf = flavour.ratios(blocks)
        c2f = flavour.chi2(rf, self.flavour)
        flv = [rf["bsg"], rf["bsmumu"], rf["dms"], c2f]

        logp = self.stu.loglike(obs.S, obs.T, obs.U)
        if self.flavour_chi2 and np.isfinite(c2f):
            logp += -0.5 * c2f
        if self.mh_window is not None:
            c, s = self.mh_window
            logp += -0.5 * ((obs.mh - c) / s) ** 2
        for hook in self.hooks:
            logp += hook(obs, blocks)

        if self.higgstools is None:
            return (float(logp) if np.isfinite(logp) else -np.inf, *base, *lams, *spec, *flv, *no_ht, 3)

        # HiggsBounds (hard cut or smooth sigmoid in r = obsRatio) + HiggsSignals chi2
        from . import higgstools as ht
        text, _ = ht.add_phiphi(blocks["_spc_text"], blocks, self.xi(theta))
        try:
            r = ht.evaluate(text, self.higgstools, detail=False)
        except Exception:
            return (-np.inf, *base, *lams, *spec, *flv, *no_ht, 2)
        htv = [float(r["hb_allowed"]), r["hb_obs_max"], r["hs_dchi2"], r["brinv_36"], r["brinv_46"]]
        stage = 4 if r["hb_allowed"] else 3
        if self.higgsbounds_mode == "hard" and not r["hb_allowed"]:
            return (-np.inf, *base, *lams, *spec, *flv, *htv, stage)
        if self.higgsbounds_mode == "sigmoid":
            # log of 1/(1+e^{(r-1)/w}); written stably for large r
            x = (r["hb_obs_max"] - 1.0) / self.higgsbounds_width
            logp += -(x + np.log1p(np.exp(-x))) if x > 0 else -np.log1p(np.exp(x))
        if self.higgssignals_chi2:
            logp += -0.5 * r["hs_dchi2"]
        return (float(logp) if np.isfinite(logp) else -np.inf, *base, *lams, *spec, *flv, *htv, stage)

    def __call__(self, theta):
        return self.log_posterior(theta)
