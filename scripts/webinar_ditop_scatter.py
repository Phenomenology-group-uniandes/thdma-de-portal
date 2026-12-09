"""Di-top mass window (m_a = 340-380 GeV, no condition on BR(a -> t tbar)) as point densities:
every run in the (m_chi/m_a, y_chi) plane, without DE and with xi = 1e-6 GeV^-2
(analytic phi phi channel).

Classes: overabundant (Omega h^2 > 0.12), sub-component (Omega h^2 < 0.10),
all of DM (0.10 <= Omega h^2 <= 0.12).
Output: docs/figs/webinar/ditop_scatter.{pdf,png}
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

GEV2CM, SREF = 1.167e-17, 4.4e-26
import sys
d = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else "results/ditop/runs_random.csv")
s = 4 * d.mchi**2


def deform(xi):
    D = 0
    for k in ("a2", "a3"):
        z, m = d["za_" + k], d["m_" + k]
        D = D + z**2 / (s - m**2 + 1j * m * (d["w_" + k] + xi * z**2 * m**3 / (128 * np.pi)))
    sv = d.ychi**2 * xi * s**2 / (128 * np.pi) * np.abs(D)**2 * GEV2CM
    seff = SREF * 0.12 / d.omega_h2
    gphi = xi * d.za_a2**2 * d.m_a2**3 / (128 * np.pi)
    return d.omega_h2 * seff / (seff + sv), d.brtt_a2 * d.w_a2 / (d.w_a2 + gphi)


C_FULL, C_SUB, C_OVER = "#257de0", "#f47230", "#d4d4d4"
INK, INK2 = "#1f1f1f", "#5f5f5f"
x = d.mchi / d.m_a2
yj = d.ychi

plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2})
fig, axes = plt.subplots(1, 2, figsize=(10, 4.2), constrained_layout=True, sharey=True)
for ax, xi, title in [(axes[0], 0.0, "No dark energy"),
                      (axes[1], 1e-6, r"With dark energy, $\xi=10^{-6}$ GeV$^{-2}$")]:
    om, brtt = deform(xi)
    over = om > 0.12
    full = ~over & (om >= 0.10)
    sub = om < 0.10
    ax.scatter(x[over], yj[over], s=5, c=C_OVER, lw=0, label=r"$\Omega h^2>0.12$", zorder=1)
    ax.scatter(x[sub], yj[sub], s=12, c=C_SUB, lw=0, label=r"sub-component ($\Omega h^2<0.10$)", zorder=3)
    ax.scatter(x[full], yj[full], s=30, c=C_FULL, marker="D", edgecolors="white", lw=0.6,
               label=r"all of DM", zorder=4)
    ax.axvline(0.5, color=INK2, lw=1, ls="--", zorder=0)
    ax.set_yscale("log")
    ax.set_xlabel(r"$m_\chi/m_a$")
    ax.set_title(title, fontsize=11, color=INK)
    ax.grid(color="#ececec", lw=0.8)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
axes[0].set_ylabel(r"$y_\chi$")
axes[0].text(0.51, 0.026, r"$m_a=2m_\chi$", color=INK2, fontsize=9.5)
axes[1].legend(loc="lower right", frameon=True, framealpha=0.9, edgecolor="none", fontsize=9, labelcolor=INK)
fig.savefig("docs/figs/webinar/ditop_scatter.pdf")
fig.savefig("docs/figs/webinar/ditop_scatter.png", dpi=200)
