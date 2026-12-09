"""Schematic invisible widths of the mediator a: DE (no threshold, ~m^3) vs DM (opens at 2 m_chi)."""
import numpy as np
import matplotlib.pyplot as plt

m = np.linspace(20, 1000, 2000)
mchi, y = 100.0, 0.3
beta = np.sqrt(np.clip(1 - 4 * mchi**2 / m**2, 0, None))
g_dm = y**2 * m * beta / (8 * np.pi)

fig, ax = plt.subplots(figsize=(6.0, 3.6))
ax.plot(m, g_dm / m, color="#6c5ce7", lw=2, label=r"$\chi\bar\chi$ ($m_\chi=100$ GeV, $y_\chi=0.3$)")
for xi, c in [(1e-4, "#00866b"), (1e-6, "#00b894"), (1e-8, "#7fdcc6")]:
    ax.plot(m, xi * m**3 / (128 * np.pi) / m, color=c, lw=2,
            label=rf"$\phi\phi$, $\xi=10^{{{int(np.log10(xi))}}}$ GeV$^{{-2}}$")
ax.axvline(2 * mchi, color="0.5", ls="--", lw=1)
ax.text(2 * mchi * 1.03, 2e-9, r"$2m_\chi$", color="0.35")
ax.axvspan(20, 2 * mchi, color="#00b894", alpha=0.07)
ax.text(30, 3e-2, "only DE is invisible", fontsize=9, color="#00866b")
ax.set_yscale("log"); ax.set_ylim(1e-10, 1); ax.set_xlim(20, 1000)
ax.set_xlabel(r"$m_a$ [GeV]"); ax.set_ylabel(r"$\Gamma_{\rm inv}/m_a$  (mixing factored out)")
ax.legend(fontsize=8, loc="lower right", frameon=False)
for s in ("top", "right"): ax.spines[s].set_visible(False)
fig.tight_layout()
fig.savefig("docs/figs/webinar/threshold.pdf")
