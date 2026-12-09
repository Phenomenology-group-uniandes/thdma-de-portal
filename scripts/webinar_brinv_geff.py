"""BR(a -> invisible) versus c_s^2 in physical (dressed) parameters.
m_a is the physical mass; kappa, Z_a and C5 enter only through
g_eff^2 = C5^2 / (Z_a kappa^2 Lambda5^2), so
Gamma(a -> phi phi) = g_eff^2 m_a^3 (1+c_s^2)^2 / (128 pi c_s^3).
g_eff = 1e-4 GeV^-1 is the kappa = Z_a = 1 benchmark of the paper.
Output: docs/figs/webinar/brinv_cs2_geff.{pdf,png}
"""
import numpy as np
import matplotlib.pyplot as plt

MA, MT, MX, GT, GX = 365.0, 172.5, 100.0, 0.25, 0.25
kin = lambda m: np.sqrt(1 - 4 * m**2 / MA**2)
G_TT = 3 * GT**2 * MA / (8 * np.pi) * kin(MT)
G_XX = GX**2 * MA / (8 * np.pi) * kin(MX)

cs2 = np.logspace(-4, 0, 400)
plt.rcParams.update({"font.size": 12})
fig, ax = plt.subplots(figsize=(6.6, 4.4), constrained_layout=True)
for g, lab in [(0.5e-4, r"0.5\times10^{-4}"), (1e-4, r"10^{-4}"), (2e-4, r"2\times10^{-4}"), (4e-4, r"4\times10^{-4}")]:
    ff = g**2 * MA**3 * (1 + cs2)**2 / (128 * np.pi * cs2**1.5)
    ax.plot(cs2, (G_XX + ff) / (G_TT + G_XX + ff), lw=2, label=rf"$g_{{\rm eff}}={lab}$ GeV$^{{-1}}$")
ax.set_xscale("log")
ax.set_ylim(0, 1.0)
ax.set_xlabel(r"Dark Energy Sound Speed $c_s^2$")
ax.set_ylabel("BR(invisible)")
ax.set_title(r"$m_a=365$ GeV (physical), $m_\chi=100$ GeV, $g_t=g_\chi=0.25$", fontsize=11)
ax.legend(loc="lower left", fontsize=10)
fig.savefig("docs/figs/webinar/brinv_cs2_geff.pdf")
fig.savefig("docs/figs/webinar/brinv_cs2_geff.png", dpi=200)
