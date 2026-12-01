#!/usr/bin/env python3
"""How the dark-energy coupling xi deforms the allowed parameter space.

Two modes:

  deformation  same scan points evaluated at several fixed xi (cli/run_higgstools.py):
               - fraction of S,T,U-allowed points passing HiggsBounds / +HiggsSignals vs xi
               - maps of points "rescued" (excluded at xi=0, allowed at xi_max) and
                 "killed" (allowed at xi=0, excluded at xi_max) in the key planes
  xi           MCMC with log10xi free and HB/HS stored per point (scan_mcmc.py
               --no-hb-cut --no-hs): planes with log10(xi) on an axis, coloured by
               which cut each point passes

Usage:
  .venv/bin/python cli/plot_xi.py deformation results/scan.parquet results/higgstools_xigrid.parquet \
        --out docs/figs/deformation
  .venv/bin/python cli/plot_xi.py xi results/scan_xi.parquet --out docs/figs/xi
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from cmcrameri import cm as cmc

from thdma.stu import GFITTER_2018 as stu

CHI2_95 = 7.815
# categorical slots 1-2 of the reference palette (CVD-separated) + a recessive neutral
BLUE, ORANGE, GRAY, INK = "#257de0", "#f47230", "#c8c8c8", "#333333"

plt.rcParams.update({
    "font.size": 13, "axes.labelsize": 15, "xtick.labelsize": 12, "ytick.labelsize": 12,
    "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
    "grid.linestyle": ":", "grid.linewidth": 0.7, "grid.alpha": 0.6, "figure.dpi": 140,
    "legend.frameon": False,
})

LBL = {"mH": r"$M_H$ [GeV]", "mA": r"$M_A$ [GeV]", "mHc": r"$M_{H^\pm}$ [GeV]",
       "ma": r"$M_a$ [GeV]", "tanb": r"$\tan\beta$", "sintheta": r"$\sin\theta$",
       "cba": r"$\cos(\beta-\alpha)$", "log10xi": r"$\log_{10}(\xi\,/\,\mathrm{GeV}^{-2})$",
       "brinv_36": r"BR$(A_2\to\mathrm{inv})$", "brinv_46": r"BR$(A_3\to\mathrm{inv})$"}
PLANES = [("ma", "sintheta"), ("mA", "ma"), ("cba", "tanb"), ("ma", "tanb")]


def stu_allowed(scan_path):
    df = pl.read_parquet(scan_path).with_row_index("pid").filter(pl.col("stage") >= 3)
    chi2 = np.array([stu.chi2(s, t, u) for s, t, u in df.select(["S", "T", "U"]).iter_rows()])
    return df.with_columns(pl.Series("chi2_stu", chi2)).filter(pl.col("chi2_stu") <= CHI2_95)


def save(fig, out, name, fmts):
    os.makedirs(out, exist_ok=True)
    fig.tight_layout()
    for f in fmts:
        fig.savefig(os.path.join(out, f"{name}.{f}"), bbox_inches="tight")
    plt.close(fig)
    print("wrote:", name)


# ---------------------------------------------------------------- deformation
def deformation(scan, ht_path, out, fmts, hs_max, flav_max=7.815):
    base = stu_allowed(scan)
    ht = pl.read_parquet(ht_path)
    base_label = "S,T,U"
    if "chi2_flav" in ht.columns:
        # flavour does not depend on xi: same base for every xi, consistent with the stages
        fl_ok = ht.filter((pl.col("xi") == 0) & (pl.col("chi2_flav") <= flav_max)).select("pid")
        base = base.join(fl_ok, on="pid")
        base_label = "S,T,U + flavour"
    ht = ht.join(base.select("pid"), on="pid")
    ht = ht.with_columns((pl.col("hb_allowed") & (pl.col("hs_dchi2") <= hs_max)).alias("hs_ok"))
    n = base.height

    # 1. fraction allowed vs xi
    g = (ht.group_by("xi").agg(pl.col("hb_allowed").sum().alias("hb"), pl.col("hs_ok").sum().alias("hs"))
           .sort("xi"))
    ref = g.filter(pl.col("xi") == 0)
    pos = g.filter(pl.col("xi") > 0)
    fig, ax = plt.subplots(figsize=(6.4, 4.4))
    for col, color, name in [("hb", BLUE, "HiggsBounds"), ("hs", ORANGE, "+ HiggsSignals")]:
        y = 100 * pos[col].to_numpy() / n
        ax.plot(pos["xi"], y, "-o", color=color, lw=2, ms=6, label=name)
        if ref.height:
            y0 = 100 * ref[col][0] / n
            ax.axhline(y0, color=color, lw=1, ls="--", alpha=0.8)
            ax.annotate(f"{name}, no DE", (pos["xi"][0], y0), xytext=(4, 4),
                        textcoords="offset points", fontsize=10, color=INK)
    ax.set_xscale("log")
    ax.set_xlabel(r"$\xi$ [GeV$^{-2}$]")
    ax.set_ylabel(f"% of {base_label}-allowed points")
    ax.set_title(f"Allowed fraction vs $\\xi$  (N = {n} points)", fontsize=12)
    ax.grid(True)
    ax.legend(loc="best")
    save(fig, out, "allowed_fraction_vs_xi", fmts)

    # 2. rescued / killed maps: xi_max vs xi = 0
    xmax = pos["xi"].max()
    w = (ht.filter(pl.col("xi").is_in([0.0, xmax]))
           .with_columns(pl.when(pl.col("xi") == 0).then(pl.lit("x0")).otherwise(pl.lit("x1")).alias("k"))
           .pivot(on="k", index="pid", values=["hb_allowed", "hs_ok"]))
    d = base.join(w, on="pid")
    for crit, label in [("hb_allowed", "HiggsBounds"), ("hs_ok", "HiggsBounds + HiggsSignals")]:
        a0, a1 = pl.col(f"{crit}_x0"), pl.col(f"{crit}_x1")
        both = d.filter(a0 & a1)
        resc = d.filter(~a0 & a1)
        kill = d.filter(a0 & ~a1)
        tag = "hb" if crit == "hb_allowed" else "hs"
        for xc, yc in PLANES:
            fig, ax = plt.subplots(figsize=(6.2, 4.6))
            ax.scatter(both[xc], both[yc], s=4, c=GRAY, linewidths=0, rasterized=True,
                       label=f"allowed with and without DE ({both.height})")
            ax.scatter(resc[xc], resc[yc], s=9, c=BLUE, linewidths=0, rasterized=True,
                       label=f"rescued by DE ({resc.height})")
            ax.scatter(kill[xc], kill[yc], s=9, c=ORANGE, linewidths=0, rasterized=True,
                       label=f"excluded by DE ({kill.height})")
            ax.set_xlabel(LBL[xc])
            ax.set_ylabel(LBL[yc])
            mant, expo = f"{xmax:.1e}".split("e")
            xs = (f"10^{{{int(expo)}}}" if float(mant) == 1.0
                  else f"{float(mant):g}\\times 10^{{{int(expo)}}}")
            ax.set_title(f"{label}: $\\xi = {xs}$ GeV$^{{-2}}$ vs no DE", fontsize=12)
            ax.grid(True)
            ax.set_axisbelow(True)
            ax.legend(loc="best", fontsize=9, markerscale=2)
            save(fig, out, f"{tag}_rescued_{xc}_{yc}", fmts)


# ---------------------------------------------------------------- xi planes
def xi_planes(scan, out, fmts, hs_max):
    d = stu_allowed(scan)
    if "log10xi" not in d.columns or "hb_allowed" not in d.columns:
        raise SystemExit("needs a scan with log10xi free and HiggsTools blobs (scan_mcmc.py --no-hb-cut --no-hs)")
    hb = pl.col("hb_allowed") == 1.0
    cats = [(d.filter(~hb), GRAY, "excluded by HiggsBounds"),
            (d.filter(hb & (pl.col("hs_dchi2") > hs_max)), BLUE, "passes HB, excluded by HS"),
            (d.filter(hb & (pl.col("hs_dchi2") <= hs_max)), ORANGE, "passes HB and HS")]
    for xc in ["ma", "mA", "sintheta", "tanb", "cba"]:
        fig, ax = plt.subplots(figsize=(6.2, 4.6))
        for sub, color, name in cats:
            ax.scatter(sub[xc], sub["log10xi"], s=4 if color == GRAY else 6, c=color,
                       linewidths=0, rasterized=True, label=f"{name} ({sub.height})")
        ax.set_xlabel(LBL[xc])
        ax.set_ylabel(LBL["log10xi"])
        ax.grid(True)
        ax.set_axisbelow(True)
        ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, fontsize=8.5,
                  markerscale=2, handletextpad=0.2, columnspacing=0.8)
        save(fig, out, f"log10xi_{xc}", fmts)

    # invisible BR of the states labelled BY CONTENT: a = larger a0 admixture (singlet-like),
    # A = the other one (see .vscode/Context.md: labels are by content, not by mass)
    a_is_2 = pl.col("za_a2").abs() >= pl.col("za_a3").abs()
    d = d.with_columns(
        pl.when(a_is_2).then(pl.col("brinv_36")).otherwise(pl.col("brinv_46")).alias("brinv_a"),
        pl.when(a_is_2).then(pl.col("brinv_46")).otherwise(pl.col("brinv_36")).alias("brinv_A"))
    for col, name, mcol in [("brinv_a", r"BR$(a\to\mathrm{inv})$", "ma"),
                            ("brinv_A", r"BR$(A\to\mathrm{inv})$", "mA")]:
        fig, ax = plt.subplots(figsize=(6.2, 4.6))
        sc = ax.scatter(d["log10xi"], d[col], c=d[mcol], s=4, cmap=cmc.batlow,
                        linewidths=0, rasterized=True)
        cb = fig.colorbar(sc, ax=ax, pad=0.02)
        cb.set_label(LBL[mcol])
        ax.set_xlabel(LBL["log10xi"])
        ax.set_ylabel(name + r"  ($\chi\bar\chi+\phi\phi$)")
        ax.grid(True)
        ax.set_axisbelow(True)
        save(fig, out, f"{col}_log10xi", fmts)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("mode", choices=["deformation", "xi"])
    ap.add_argument("scan")
    ap.add_argument("higgstools", nargs="?", help="output of run_higgstools.py (deformation mode)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--format", default="both", choices=["pdf", "png", "both"])
    ap.add_argument("--hs-dchi2-max", type=float, default=6.18)
    ap.add_argument("--flav-chi2-max", type=float, default=7.815)
    a = ap.parse_args()
    fmts = ["pdf", "png"] if a.format == "both" else [a.format]
    if a.mode == "deformation":
        if not a.higgstools:
            ap.error("deformation needs the run_higgstools.py output")
        deformation(a.scan, a.higgstools, a.out, fmts, a.hs_dchi2_max, a.flav_chi2_max)
    else:
        xi_planes(a.scan, a.out, fmts, a.hs_dchi2_max)


if __name__ == "__main__":
    main()
