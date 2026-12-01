"""Flavour constraints from SPheno's FlavorKit output (Block FlavorKitQFV).

In the type-II 2HDM the charged Higgs enters b -> s gamma at one loop together
with the W, giving the well-known bound m_H+- >~ 600 GeV; at low tan(beta)
B_s -> mu mu and Delta M_s also constrain. HiggsBounds/HiggsSignals contain
no flavour observables, so this is an independent stage.
The ratios come from the SPheno binary of the model in use, so the same code
serves type I (THDMaI), where the H+- couplings scale as 1/tan(beta) and the
bounds are much weaker, and type II (THDMaII).

We use the ratios R = BR / BR_SM computed by SPheno (keys ending in 1), not the
absolute values, so that most of the uncertainty of SPheno's lower-order
calculation cancels. The chi2 is

    chi2 = sum_i ((R_i - R_i^ref) / sigma_i)^2,   sigma_i^2 = sigma_ref,i^2 + (f_NP (R_i - 1))^2

where sigma_ref combines the experimental and SM uncertainties of exp/SM, and
f_NP is a relative theory uncertainty on the new-physics part of SPheno's
result (default 10 %).

Reference values (exp/SM, relative errors in quadrature, no correlations):
  B -> X_s gamma (E_gamma > 1.6 GeV): exp HFLAV 2023 (arXiv:2411.18639),
      SM Misiak-Rehman-Steinhauser (arXiv:2002.01548)        -> 1.026 +- 0.076
  B_s -> mu mu: exp world average and SM from Czaja-Misiak (arXiv:2407.03810)
                                                              -> 0.918 +- 0.080
  Delta M_s: exp HFLAV 2023 (PDG 2024), SM Albrecht-Bernlochner-Lenz-Rusov
      (arXiv:2402.04224)                                      -> 0.974 +- 0.034
Override them in config/scan.yaml -> flavour.
For orientation: the published type-II bound from B -> X_s gamma is
m_H+- > 800 GeV at 95% CL (arXiv:2002.01548, with the older HFLAV average).
"""
import math

# SPheno FlavorKitQFV keys of the ratios to the SM
KEYS = {"bsg": 201, "bsmumu": 4007, "dms": 1901}

DEFAULTS = {
    "f_np": 0.10,
    "observables": {
        # name: [R_ref = exp/SM, sigma_ref]   (sources in the module docstring)
        "bsg":    [1.026, 0.076],   # BR(B -> X_s gamma), E_gamma > 1.6 GeV
        "bsmumu": [0.918, 0.080],   # BR(B_s -> mu mu)
        "dms":    [0.974, 0.034],   # Delta M_s
    },
}


def config(cfg=None):
    out = {**DEFAULTS, **(cfg or {})}
    out["observables"] = {**DEFAULTS["observables"], **((cfg or {}).get("observables") or {})}
    return out


def ratios(blocks):
    """{name: R = BR/BR_SM} from SPheno's FlavorKitQFV block (NaN if absent)."""
    qfv = blocks.get("FLAVORKITQFV", {})
    return {name: float(qfv.get((key,), float("nan"))) for name, key in KEYS.items()}


def chi2(r, cfg=None):
    """Total flavour chi2 (NaN if any ratio is missing)."""
    cfg = config(cfg)
    tot = 0.0
    for name, (ref, sig) in cfg["observables"].items():
        x = r.get(name, float("nan"))
        if not math.isfinite(x):
            return float("nan")
        s2 = sig**2 + (cfg["f_np"] * (x - 1.0))**2
        tot += (x - ref)**2 / s2
    return tot
