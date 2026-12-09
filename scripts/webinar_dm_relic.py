"""Relic density on the type-I chain points (m_chi = 100 GeV, y = 0.3), no DE channel.

Requires Omega h^2 <= 0.12. Points with 0.10 <= Omega h^2 <= 0.12 explain all of
the dark matter; points below 0.10 are a sub-component; points above 0.12 are
overabundant (grey). Output: docs/figs/webinar/dm_relic.{pdf,png}
"""
import matplotlib.pyplot as plt
import pandas as pd

IN = "results/dm_post/dense_full_mchi100.csv"
OUT = "docs/figs/webinar/dm_relic"
FULL_LO, OBS = 0.10, 0.12
C_FULL, C_SUB, C_OVER = "#257de0", "#f47230", "#c9c9c9"
INK, INK2 = "#1f1f1f", "#5f5f5f"

d = pd.read_csv(IN)
over = d[d.omega_h2 > OBS]
full = d[(d.omega_h2 >= FULL_LO) & (d.omega_h2 <= OBS)]
sub = d[d.omega_h2 < FULL_LO]

plt.rcParams.update({"font.size": 11, "axes.edgecolor": INK2, "axes.labelcolor": INK,
                     "xtick.color": INK2, "ytick.color": INK2})
fig, axes = plt.subplots(1, 2, figsize=(10, 4.0), constrained_layout=True)
for ax, (y, ylab) in zip(axes, [("sintheta", r"$\sin\theta$"), ("mA", r"$m_A$ [GeV]")]):
    ax.scatter(over.ma, over[y], s=6, c=C_OVER, lw=0, label=r"$\Omega h^2>0.12$ (overabundant)", zorder=1)
    ax.scatter(sub.ma, sub[y], s=26, c=C_SUB, edgecolors="white", lw=0.8,
               label=r"$\Omega h^2<0.10$ (sub-component)", zorder=2)
    ax.scatter(full.ma, full[y], s=34, c=C_FULL, edgecolors="white", lw=0.8, marker="D",
               label=r"$0.10\leq\Omega h^2\leq0.12$ (all of DM)", zorder=3)
    ax.axvline(200, color=INK2, lw=1, ls="--", zorder=0)
    ax.set_xlabel(r"$m_a$ [GeV]")
    ax.set_ylabel(ylab)
    ax.grid(color="#ececec", lw=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
axes[0].text(232, axes[0].get_ylim()[1] * 0.95, r"$m_a=2m_\chi$", color=INK2, fontsize=10, va="top")
axes[1].legend(loc="upper right", frameon=False, fontsize=9.5, labelcolor=INK)
fig.suptitle(r"Type I, $m_\chi=100$ GeV, $y_\chi=0.3$, no dark-energy channel "
             f"({len(full)} all-DM, {len(sub)} sub-component, {len(over)} overabundant)",
             fontsize=11, color=INK)
fig.savefig(OUT + ".pdf")
fig.savefig(OUT + ".png", dpi=200)
print(len(full), len(sub), len(over))
