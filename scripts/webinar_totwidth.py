"""Total width Gamma_tot/m_phys in the (c_s^2, Z_a) plane with the corrected prefactor
Gamma(a -> phi phi) = C5^2 m_a^3 Z_a^{-5/2} (1+c_s^2)^2 / (128 pi kappa^2 Lambda5^2 c_s^3).

Benchmark of the paper's lower-left panel: C5/Lambda5 = 1e-4 GeV^-1, kappa = 1, m_a = 365 GeV,
m_chi = 100 GeV, g_t = g_chi = 0.25. Also prints the c_s^2 values on the line Z_a = 1.
Output: docs/figs/webinar/totwidth_ma365_k1_corr.{pdf,png}
"""
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, LinearSegmentedColormap
from scipy.optimize import brentq

C5L, KAPPA, MA, MT, MX, GT, GX = 1e-4, 1.0, 365.0, 172.5, 100.0, 0.25, 0.25


def width_over_m(cs2, za):
    kin = lambda m: np.sqrt(np.clip(1 - 4 * za * m**2 / MA**2, 0, None))
    g_tt = 3 * GT**2 * MA / (8 * np.pi) * za**-1.5 * kin(MT)
    g_xx = GX**2 * MA / (8 * np.pi) * za**-1.5 * kin(MX)
    g_ff = C5L**2 * MA**3 / (128 * np.pi * KAPPA**2) * za**-2.5 * (1 + cs2)**2 / cs2**1.5
    return (g_tt + g_xx + g_ff) / (MA / np.sqrt(za))


for t in (0.01, 0.05, 0.1):
    print(f"Z_a=1: Gamma/m = {t}: c_s^2 = {brentq(lambda c: width_over_m(c, 1.0) - t, 1e-7, 1):.2g}")

cs2 = np.logspace(np.log10(6e-4), 0, 400)
za = np.logspace(np.log10(0.25), 0, 300)
C, Z = np.meshgrid(cs2, za)
W = width_over_m(C, Z)

levels = [0, 0.01, 0.02, 0.04, 0.07, 0.1, 0.2, 1.0]
# discrete palette of the paper's figure (same bins)
from matplotlib.colors import ListedColormap
cmap = ListedColormap(["#d8bfd8", "#9370db", "#6495ed", "#66cdaa", "#eee8aa", "#deb887", "#c0c0c0"])
norm = BoundaryNorm(levels, cmap.N)
INK, INK2 = "#1f1f1f", "#5f5f5f"
plt.rcParams.update({"font.size": 12, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2})
fig, ax = plt.subplots(figsize=(7.2, 4.4), constrained_layout=True)
pc = ax.pcolormesh(C, Z, W, cmap=cmap, norm=norm, shading="auto")
cs = ax.contour(C, Z, W, levels=[0.01, 0.1], colors="red", linewidths=2)
ax.text(0.15, 0.62, r"$\Gamma/m=0.01$", color="red", fontsize=11, ha="center",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
ax.text(2.6e-3, 0.33, r"$\Gamma/m=0.1$", color="red", fontsize=11, ha="left",
        bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
ax.set_xscale("log"); ax.set_yscale("log")
ax.set_xlabel(r"dark-energy sound speed $c_s^2$")
ax.set_ylabel(r"$Z_a$")
ax.set_title(r"$m_a=365$ GeV, $\kappa=1$, $C_5/\Lambda_5=10^{-4}$ GeV$^{-1}$, $m_\chi=100$ GeV, $g_t=g_\chi=0.25$",
             fontsize=10, color=INK)
cb = fig.colorbar(pc, ax=ax, ticks=levels)
cb.set_label(r"$\Gamma_{\rm tot}/m_{a,\rm phys}$")
fig.savefig("docs/figs/webinar/totwidth_ma365_k1_corr.pdf")
fig.savefig("docs/figs/webinar/totwidth_ma365_k1_corr.png", dpi=200)
