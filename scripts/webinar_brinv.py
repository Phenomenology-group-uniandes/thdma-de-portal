"""BR(a -> invisible) = BR(chi chibar) + BR(phi phi) versus c_s^2, with the corrected prefactor
Gamma(a -> phi phi) = C5^2 m_a^3 Z_a^{-5/2} (1+c_s^2)^2 / (128 pi kappa^2 Lambda5^2 c_s^3).
Same benchmark and curves as the right panel of the paper's branching-ratio figure.
Output: docs/figs/webinar/brinv_cs2_corr.{pdf,png}
"""
import numpy as np
import matplotlib.pyplot as plt

C5L, MA, MT, MX, GT, GX = 1e-4, 365.0, 172.5, 100.0, 0.25, 0.25


def widths(cs2, za, kappa):
    kin = lambda m: np.sqrt(np.clip(1 - 4 * za * m**2 / MA**2, 0, None))
    g_tt = 3 * GT**2 * MA / (8 * np.pi) * za**-1.5 * kin(MT)
    g_xx = GX**2 * MA / (8 * np.pi) * za**-1.5 * kin(MX)
    g_ff = C5L**2 * MA**3 / (128 * np.pi * kappa**2) * za**-2.5 * (1 + cs2)**2 / cs2**1.5
    return g_tt, g_xx, g_ff


cs2 = np.logspace(-4, 0, 400)
plt.rcParams.update({"font.size": 12})
fig, ax = plt.subplots(figsize=(6.6, 4.4), constrained_layout=True)
for kappa, za in [(0.5, 0.5), (0.5, 1.0), (1.0, 0.5), (1.0, 1.0)]:
    tt, xx, ff = widths(cs2, za, kappa)
    ax.plot(cs2, (xx + ff) / (tt + xx + ff), lw=2, label=rf"$\kappa={kappa}, Z_a={za}$")
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_ylim(0.2, 1.0)
ax.set_xlabel(r"Dark Energy Sound Speed $c_s^2$")
ax.set_ylabel("BR(invisible)")
ax.set_title(r"$C_5/\Lambda_5=0.0001$, $m_a=365$ GeV, $m_\chi=100$ GeV, $g_t=g_\chi=0.25$", fontsize=11)
ax.legend(loc="upper right")
fig.savefig("docs/figs/webinar/brinv_cs2_corr.pdf")
fig.savefig("docs/figs/webinar/brinv_cs2_corr.png", dpi=200)
