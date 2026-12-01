#!/usr/bin/env python3
"""Where dark energy reopens the parameter space, for a few dark-matter masses.

m_chi does not change theory, S,T,U or flavour, only the a, A -> chi chi widths, so the
same scan points are re-evaluated with HiggsTools at each m_chi
(cli/run_higgstools.py --mchi M --subset <higgstools.parquet>).
For every m_chi the figures compare the HiggsBounds + HiggsSignals allowed fraction of
the S,T,U + flavour-allowed points without DE and at the largest xi, in bins of m_a.
The DE effect should sit below the chi chi threshold m_a < 2 m_chi.

Usage:
  .venv/bin/python cli/plot_mchi.py results/type1/separable_full/scan.parquet \\
        50=results/type1/separable_full/higgstools_mchi50.parquet \\
        100=results/type1/separable_full/higgstools.parquet \\
        200=results/type1/separable_full/higgstools_mchi200.parquet \\
        --out docs/figs/type1/separable_full/mchi
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl

from plot_xi import stu_allowed, save, LBL, INK

# categorical slots 1-3 of the reference palette (validated all-pairs for CVD)
COLORS = ["#257de0", "#f47230", "#00b894"]


def fractions(base, ht_path, edges, hs_max, flav_max):
    ht = pl.read_parquet(ht_path).with_columns(pl.col("pid").cast(base["pid"].dtype))
    fl = ht.filter((pl.col("xi") == 0) & (pl.col("chi2_flav") <= flav_max)).select("pid")
    b = base.join(fl, on="pid").select("pid", "ma")
    xmax = ht["xi"].max()
    ok = pl.col("hb_allowed") & (pl.col("hs_dchi2") <= hs_max)
    out = {}
    for key, xi in [("x0", 0.0), ("x1", xmax)]:
        d = b.join(ht.filter(pl.col("xi") == xi).select("pid", ok.alias("ok")), on="pid")
        idx = np.digitize(d["ma"].to_numpy(), edges) - 1
        okv = d["ok"].to_numpy()
        n = np.bincount(idx, minlength=len(edges) - 1)[: len(edges) - 1]
        k = np.bincount(idx, weights=okv, minlength=len(edges) - 1)[: len(edges) - 1]
        out[key] = 100 * k / np.maximum(n, 1)
    out["n"] = n
    return out, xmax


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("scan")
    ap.add_argument("runs", nargs="+", help="MCHI=higgstools.parquet, at most 3")
    ap.add_argument("--out", required=True)
    ap.add_argument("--format", default="both", choices=["pdf", "png", "both"])
    ap.add_argument("--hs-dchi2-max", type=float, default=6.18)
    ap.add_argument("--flav-chi2-max", type=float, default=7.815)
    ap.add_argument("--bin", type=float, default=25.0, help="m_a bin width [GeV]")
    a = ap.parse_args()
    fmts = ["pdf", "png"] if a.format == "both" else [a.format]
    runs = sorted(((float(r.split("=")[0]), r.split("=")[1]) for r in a.runs), key=lambda t: t[0])
    if len(runs) > len(COLORS):
        ap.error(f"at most {len(COLORS)} m_chi values")

    base = stu_allowed(a.scan)
    edges = np.arange(100.0, 800.0 + a.bin, a.bin)
    centres = 0.5 * (edges[1:] + edges[:-1])
    res = [(m, *fractions(base, p, edges, a.hs_dchi2_max, a.flav_chi2_max)) for m, p in runs]
    xmax = res[0][2]
    mant, expo = f"{xmax:.1e}".split("e")
    xs = f"10^{{{int(expo)}}}" if float(mant) == 1.0 else f"{float(mant):g}\\times 10^{{{int(expo)}}}"

    # 1. allowed fraction vs m_a: dashed = no DE, solid = xi_max
    fig, ax = plt.subplots(figsize=(7.0, 4.6))
    for (m, f, _), c in zip(res, COLORS):
        ax.plot(centres, f["x0"], ls="--", lw=1.5, color=c, alpha=0.9)
        ax.plot(centres, f["x1"], ls="-", lw=2, color=c, label=f"$m_\\chi = {m:g}$ GeV")
        if 2 * m > edges[0]:
            ax.axvline(2 * m, color=c, lw=1, ls=":")
    ax.plot([], [], ls="--", color=INK, lw=1.5, label="no DE")
    ax.plot([], [], ls="-", color=INK, lw=2, label=f"$\\xi = {xs}$ GeV$^{{-2}}$")
    ax.set_xlabel(LBL["ma"])
    ax.set_ylabel("% of S,T,U + flavour-allowed points\npassing HiggsBounds + HiggsSignals")
    ax.set_ylim(0, 100)
    ax.set_title("Dotted lines: $m_a = 2m_\\chi$ (DM threshold)", fontsize=11)
    ax.grid(True)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", fontsize=9.5, ncol=2)
    save(fig, a.out, "allowed_fraction_vs_ma", fmts)

    # 2. gain from DE (percentage points) vs m_a
    fig, ax = plt.subplots(figsize=(7.0, 4.4))
    for (m, f, _), c in zip(res, COLORS):
        ax.plot(centres, f["x1"] - f["x0"], "-o", ms=4, lw=2, color=c, label=f"$m_\\chi = {m:g}$ GeV")
        if 2 * m > edges[0]:
            ax.axvline(2 * m, color=c, lw=1, ls=":")
    ax.axhline(0, color=INK, lw=0.8)
    ax.set_xlabel(LBL["ma"])
    ax.set_ylabel("allowed fraction gained by DE\n[percentage points]")
    ax.set_title(f"$\\xi = {xs}$ GeV$^{{-2}}$ vs no DE;  dotted: $m_a = 2m_\\chi$", fontsize=11)
    ax.grid(True)
    ax.set_axisbelow(True)
    ax.legend(loc="upper right", fontsize=10)
    save(fig, a.out, "de_gain_vs_ma", fmts)

    for m, f, _ in res:
        below = centres < 2 * m
        if below.any():
            print(f"m_chi = {m:g}: m_a < {2*m:g}: {f['x0'][below].mean():.1f}% -> {f['x1'][below].mean():.1f}% "
                  f"(bin average); above: {f['x0'][~below].mean():.1f}% -> {f['x1'][~below].mean():.1f}%")
        else:
            print(f"m_chi = {m:g}: threshold below the scan; {f['x0'].mean():.1f}% -> {f['x1'].mean():.1f}%")


if __name__ == "__main__":
    main()
