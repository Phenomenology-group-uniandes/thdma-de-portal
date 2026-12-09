"""Di-top scenario: how the DE channel deforms the relic-density + di-top region.

Reads results/ditop/runs.csv (cli/ditop_dm.py). For each xi [GeV^-2] adds, analytically,
  sigma v(chi chibar -> a*,A* -> phi phi) = y^2 xi s^2/(128 pi) |sum_k Z_k^2/(s - m_k^2 + i m_k Gamma_k)|^2
at s = 4 m_chi^2 (s-wave), combined as Omega = Omega_MO * s_eff/(s_eff + sv_phiphi),
s_eff = 4.4e-26 cm^3/s * 0.12/Omega_MO, and dilutes BR(Ah2 -> t tbar) by Gamma(Ah2 -> phi phi).
Di-top proxy: BR(Ah2 -> t tbar) > 0.5.
"""
import numpy as np
import pandas as pd

GEV2CM, SREF = 1.167e-17, 4.4e-26
d = pd.read_csv("results/ditop/runs.csv")
s = 4 * d.mchi**2


def deform(xi):
    D = 0
    for k in ("a2", "a3"):
        z, m = d["za_" + k], d["m_" + k]
        G = d["w_" + k] + xi * z**2 * m**3 / (128 * np.pi)
        D = D + z**2 / (s - m**2 + 1j * m * G)
    sv = d.ychi**2 * xi * s**2 / (128 * np.pi) * np.abs(D)**2 * GEV2CM
    seff = SREF * 0.12 / d.omega_h2
    om = d.omega_h2 * seff / (seff + sv)
    gphi = xi * d.za_a2**2 * d.m_a2**3 / (128 * np.pi)
    return om, d.brtt_a2 * d.w_a2 / (d.w_a2 + gphi)


for lx in [None, -8, -7, -6, -5, -4]:
    om, brtt = deform(0.0 if lx is None else 10.0**lx)
    ok = om <= 0.12
    print(lx, "relic ok", round(ok.mean(), 3), "relic+ditop", round((ok & (brtt > 0.5)).mean(), 3))
