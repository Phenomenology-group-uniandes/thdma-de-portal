"""(m_a, m_chi) plane: relic density without DE and with each point's own chain xi.

Grey: Omega h^2 > 0.12 (discarded). Coloured: Omega h^2 <= 0.12, colour = y_chi (log).
DE channel chi chibar -> a*, A* -> phi phi added analytically (s-wave, no thermal average).
Usage: python scripts/webinar_dm_plane.py [csv ...]  (default: runs_plane.csv + runs_plane2.csv)
Output: docs/figs/webinar/dm_plane.{pdf,png}
"""
import sys

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm, LinearSegmentedColormap

GEV2CM, SREF = 1.167e-17, 4.4e-26
files = sys.argv[1:] or ["results/ditop/runs_plane.csv", "results/ditop/runs_plane2.csv"]
d = pd.concat([pd.read_csv(f) for f in files], ignore_index=True)
d = d[d.status == "ok"].reset_index(drop=True)
s = 4 * d.mchi**2


def omega(xi):
    D = 0
    for k in ("a2", "a3"):
        z, m = d["za_" + k], d["m_" + k]
        D = D + z**2 / (s - m**2 + 1j * m * (d["w_" + k] + xi * z**2 * m**3 / (128 * np.pi)))
    sv = d.ychi**2 * xi * s**2 / (128 * np.pi) * np.abs(D)**2 * GEV2CM
    seff = SREF * 0.12 / d.omega_h2
    return d.omega_h2 * seff / (seff + sv)


INK, INK2, GREY = "#1f1f1f", "#5f5f5f", "#d6d6d6"
# two-pole scale: small y (orange) -> neutral -> large y (blue)
cmap = LinearSegmentedColormap.from_list("y2", ["#b5521b", "#f47230", "#e8e2dc", "#257de0", "#0e3d7e"])
norm = LogNorm(vmin=d.ychi.min(), vmax=d.ychi.max())
plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2})
fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.4), constrained_layout=True, sharey=True)
xi_chain = 10.0**d.log10xi_chain
for ax, om, title in [(axes[0], omega(0.0), "No dark energy"),
                      (axes[1], omega(xi_chain), r"With dark energy ($\xi$ of each chain point)")]:
    bad = om > 0.12
    ax.scatter(d.ma[bad], d.mchi[bad], s=4, c=GREY, lw=0, zorder=1, label=r"$\Omega h^2>0.12$")
    order = d.index[~bad][np.argsort(-d.ychi[~bad].values)]     # small y drawn on top
    sc = ax.scatter(d.ma[order], d.mchi[order], s=9, c=d.ychi[order], cmap=cmap, norm=norm,
                    lw=0, zorder=2)
    xx = np.linspace(d.ma.min(), d.ma.max(), 10)
    ax.plot(xx, xx / 2, color=INK2, lw=1.2, ls="--", zorder=3)
    ax.axvspan(340, 380, facecolor="none", edgecolor="#9a9a9a", hatch="///", lw=0, zorder=0)
    ax.set_xlabel(r"$m_a$ [GeV]")
    ax.set_title(title, fontsize=11, color=INK)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
axes[0].set_ylabel(r"$m_\chi$ [GeV]")
axes[0].text(0.97, 0.06, r"$m_a=2m_\chi$", transform=axes[0].transAxes, ha="right", color=INK2, fontsize=9.5)
axes[0].text(360, axes[0].get_ylim()[1] * 0.97, "di-top", ha="center", va="top", color=INK2, fontsize=9.5,
             bbox=dict(facecolor="white", edgecolor="none", pad=1.5))
cb = fig.colorbar(sc, ax=axes, shrink=0.9, pad=0.01)
cb.set_label(r"$y_\chi$ (points with $\Omega h^2\leq0.12$)")
fig.savefig("docs/figs/webinar/dm_plane.pdf")
fig.savefig("docs/figs/webinar/dm_plane.png", dpi=200)
