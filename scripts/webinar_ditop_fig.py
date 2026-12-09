"""Webinar figure: di-top scenario, relic density and di-top viability without and with DE.

Left: fraction of di-top points (m_a in 340-380 GeV) vs m_chi, no DE, y = 0.3.
Right: same fractions vs xi, summed over m_chi in 180-220 GeV and y in {0.1, 0.3, 1}.
"Relic OK": Omega h^2 <= 0.12. "Di-top kept": BR(a -> t tbar) > 0.5.
Output: docs/figs/webinar/ditop_de.{pdf,png}
"""
import numpy as np
import matplotlib.pyplot as plt

import importlib.util
spec = importlib.util.spec_from_file_location("ana", "scripts/ditop_de_analysis.py")
ana = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ana)
d, deform = ana.d, ana.deform

C_REL, C_BOTH, INK, INK2 = "#257de0", "#f47230", "#1f1f1f", "#5f5f5f"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2})
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10, 4.0), constrained_layout=True)

# left: vs m_chi, no DE, y = 0.3
om, brtt = deform(0.0)
m = d.ychi == 0.3
g = (om[m] <= 0.12).groupby(d.mchi[m]).mean()
h = ((om[m] <= 0.12) & (brtt[m] > 0.5)).groupby(d.mchi[m]).mean()
a1.plot(g.index, g.values, "-o", color=C_REL, lw=2, ms=6, label=r"relic OK ($\Omega h^2\leq0.12$)")
a1.plot(h.index, h.values, "-D", color=C_BOTH, lw=2, ms=6, label=r"relic OK and di-top kept")
a1.axvline(172.5, color=INK2, lw=1, ls="--")
a1.text(174, 0.04, r"$m_\chi=m_t$", color=INK2, fontsize=10)
a1.set_xlabel(r"$m_\chi$ [GeV]")
a1.set_ylabel("fraction of di-top points")
a1.set_title(r"No dark energy ($y_\chi=0.3$)", fontsize=11, color=INK)

# right: vs xi, m_chi in 180-220
sel = d.mchi >= 180
xs = np.arange(-9, -3.4, 0.25)
f_rel, f_both = [], []
for lx in xs:
    om, brtt = deform(10.0**lx)
    f_rel.append((om[sel] <= 0.12).mean())
    f_both.append(((om[sel] <= 0.12) & (brtt[sel] > 0.5)).mean())
a2.plot(10.0**xs, f_rel, "-", color=C_REL, lw=2, label=r"relic OK ($\Omega h^2\leq0.12$)")
a2.plot(10.0**xs, f_both, "-", color=C_BOTH, lw=2, label=r"relic OK and di-top kept")
a2.set_xscale("log")
a2.set_xlabel(r"$\xi$ [GeV$^{-2}$]")
a2.set_title(r"With dark energy ($m_\chi=180$–$220$ GeV)", fontsize=11, color=INK)
a2.legend(loc="upper left", bbox_to_anchor=(0.0, 0.64), frameon=False, fontsize=9.5, labelcolor=INK)

for ax in (a1, a2):
    ax.set_ylim(0, 1.02)
    ax.grid(color="#ececec", lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
fig.savefig("docs/figs/webinar/ditop_de.pdf")
fig.savefig("docs/figs/webinar/ditop_de.png", dpi=200)
