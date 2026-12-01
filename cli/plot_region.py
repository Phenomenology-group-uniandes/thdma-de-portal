#!/usr/bin/env python3
"""Plot the allowed region from a scan Parquet, in the style of arXiv:2212.14788.

One figure per projection: scatter coloured by a third variable, dotted grid,
batlow colormap (Crameri), tan(beta) on a log axis.

Usage:
  .venv/bin/python cli/plot_region.py [results/scan_region.parquet] [--out results/figs]
                                      [--format pdf|png|both]
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import polars as pl
from cmcrameri import cm as cmc
from matplotlib.colors import LogNorm
from matplotlib.ticker import FuncFormatter

from thdma.stu import GFITTER_2018 as stu

CHI2_95 = 7.815          # dof = 3

plt.rcParams.update({
    "font.size": 13,
    "axes.labelsize": 15,
    "xtick.labelsize": 12,
    "ytick.labelsize": 12,
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,
    "grid.linestyle": ":",
    "grid.linewidth": 0.7,
    "grid.alpha": 0.6,
    "figure.dpi": 140,
})


def load(path, min_stage=3):
    """Points with stage >= min_stage (0 outside box, 1 theory-rejected,
    2 SPheno-failed, 3 evaluated). chi2_stu is NaN where S,T,U do not exist."""
    df = pl.read_parquet(path).with_row_index("pid").filter(pl.col("stage") >= min_stage)
    chi2 = np.array([stu.chi2(s, t, u) if s is not None and np.isfinite(s) else np.nan
                     for s, t, u in df.select(["S", "T", "U"]).iter_rows()])
    df = df.with_columns(pl.Series("chi2_stu", chi2))
    for a, b, name in [("mHc", "mH", "dmHc_mH"), ("mHc", "mA", "dmHc_mA"), ("mH", "mHc", "dmH_mHc")]:
        if a in df.columns and b in df.columns:
            df = df.with_columns((pl.col(a) - pl.col(b)).alias(name))
    return df


def figure(df, xc, yc, cc, xl, yl, cl, out, fmts,
           logx=False, logy=False, logc=False, cmap=cmc.batlow, csym=False,
           xlim=None, ylim=None, clim=None, title=None):
    x, y, c = df[xc].to_numpy(), df[yc].to_numpy(), df[cc].to_numpy()
    fig, ax = plt.subplots(figsize=(6.2, 4.6))
    kw = {}
    lo, hi = clim if clim is not None else (np.nanmin(c), np.nanmax(c))
    if logc:
        kw["norm"] = LogNorm(vmin=max(lo, 1e-3), vmax=hi)
    elif csym:
        m = max(abs(lo), abs(hi))
        kw["vmin"], kw["vmax"] = -m, m
    else:
        kw["vmin"], kw["vmax"] = lo, hi
    sc = ax.scatter(x, y, c=c, s=7, cmap=cmap, alpha=0.75, linewidths=0, rasterized=True, **kw)
    cb = fig.colorbar(sc, ax=ax, pad=0.02)
    cb.set_label(cl)
    cb.solids.set_alpha(1.0)
    ax.set_xlabel(xl)
    ax.set_ylabel(yl)
    plain = FuncFormatter(lambda v, _: f"{v:g}")   # 2, 5, 10 instead of 2x10^0
    if logx:
        ax.set_xscale("log")
        ax.xaxis.set_major_formatter(plain)
        ax.xaxis.set_minor_formatter(plain)
    if logy:
        ax.set_yscale("log")
        ax.yaxis.set_major_formatter(plain)
        ax.yaxis.set_minor_formatter(plain)
    if logc:
        cb.ax.yaxis.set_major_formatter(plain)
        cb.ax.yaxis.set_minor_formatter(plain)
    if xlim is not None:
        ax.set_xlim(*xlim)
    if ylim is not None:
        ax.set_ylim(*ylim)
    if title:
        ax.set_title(title, fontsize=12)
    ax.grid(True)
    ax.set_axisbelow(True)
    fig.tight_layout()
    for f in fmts:
        fig.savefig(f"{out}.{f}", bbox_inches="tight")
    plt.close(fig)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("parquet", nargs="?", default="results/scan_region.parquet")
    ap.add_argument("--out", default="results/figs")
    ap.add_argument("--format", default="both", choices=["pdf", "png", "both"])
    ap.add_argument("--stages", action="store_true",
                    help="one subfolder per cumulative cut (box, theory, SPheno, S,T,U) "
                         "with identical axes and colour scales; needs a scan that records "
                         "every proposal")
    ap.add_argument("--higgstools", help="output of cli/run_higgstools.py: adds stages "
                    "5 (HiggsBounds) and 6 (HiggsSignals), one folder per xi value")
    ap.add_argument("--xi-label", default="noDE",
                    help="which xi of the --higgstools file to use for stages 4-5 (default: no DE)")
    ap.add_argument("--flav-chi2-max", type=float, default=7.815,
                    help="flavour chi2 cut for the flavour stage (95%% CL, 3 dof)")
    ap.add_argument("--hs-dchi2-max", type=float, default=6.18,
                    help="chi2_HS - chi2_HS(SM) cut for the HiggsSignals stage")
    a = ap.parse_args()
    fmts = ["pdf", "png"] if a.format == "both" else [a.format]
    os.makedirs(a.out, exist_ok=True)

    if a.stages:
        df = load(a.parquet, min_stage=1)
        layers = [
            ("1_box",     "Scan box (parameter ranges)", df),
            ("2_theory",  "+ unitarity and BFB",         df.filter(pl.col("stage") >= 2)),
            ("3_stu",     "+ S,T,U (95% CL)",            df.filter(pl.col("chi2_stu") <= CHI2_95)),
        ]
        if not a.higgstools and "hb_allowed" in df.columns and (df["stage"] == 4).any():
            # scan with HiggsTools blobs (scan_mcmc.py --no-hb-cut --no-hs): stages from the blob
            stu_ok = layers[-1][2]
            if "chi2_flav" in stu_ok.columns:
                stu_ok = stu_ok.filter(pl.col("chi2_flav") <= a.flav_chi2_max)
                layers.append(("4_flavour", "+ flavour (B physics)", stu_ok))
            hb = stu_ok.filter(pl.col("stage") == 4)
            layers += [("5_hb", "+ HiggsBounds", hb),
                       ("6_hs", "+ HiggsSignals", hb.filter(pl.col("hs_dchi2") <= a.hs_dchi2_max))]
        if a.higgstools:
            ht = pl.read_parquet(a.higgstools)
            stu_ok = layers[-1][2]
            h = ht.filter(pl.col("xi_label") == a.xi_label)
            if h.height == 0:
                raise SystemExit(f"xi label {a.xi_label!r} not in {a.higgstools}: "
                                 f"{sorted(ht['xi_label'].unique())}")
            if "chi2_flav" in h.columns:
                fl = h.filter(pl.col("chi2_flav") <= a.flav_chi2_max).select("pid")
                stu_ok = stu_ok.join(fl, on="pid")
                layers.append(("4_flavour", "+ flavour (B physics)", stu_ok))
            hb = stu_ok.join(h.filter(pl.col("hb_allowed")).select("pid", "hs_dchi2"), on="pid")
            hs = hb.filter(pl.col("hs_dchi2") <= a.hs_dchi2_max)
            tag = "" if h["xi"][0] == 0 else f" ($\\xi$ = {h['xi'][0]:.1e})"
            n = len(layers)
            layers += [(f"{n + 1}_hb", "+ HiggsBounds" + tag, hb),
                       (f"{n + 2}_hs", "+ HiggsSignals" + tag, hs)]
        for name, _, d in layers:
            print(f"{name:24s} {d.height:8d} points")
    else:
        df = load(a.parquet)
        al = df.filter(pl.col("chi2_stu") <= CHI2_95)
        print(f"stage>=3 = {df.height}   allowed 95% = {al.height} ({100*al.height/df.height:.1f}%)")
        layers = [("", None, al)]
    al = next(d for n, _, d in layers if n in ("3_stu", ""))
    ref = layers[0][2]   # widest set: fixes axes and colour ranges in stage mode

    MH, MA, MHC = r"$M_H$ [GeV]", r"$M_A$ [GeV]", r"$M_{H^\pm}$ [GeV]"
    MAL, TB, ST = r"$M_a$ [GeV]", r"$\tan\beta$", r"$\sin\theta$"
    DHC_H = r"$M_{H^\pm}-M_H$ [GeV]"
    DHC_A = r"$M_{H^\pm}-M_A$ [GeV]"
    CBA = r"$\cos(\beta-\alpha)$"
    DH_HC = r"$M_H-M_{H^\pm}$ [GeV]"

    p = lambda n: n
    specs = [
        # mass-mass planes, coloured by tan(beta)   [paper: mH_mA, mA_mHp, mH_mHp]
        dict(xc="mH", yc="mA",  cc="tanb", xl=MH,  yl=MA,  cl=TB, out=p("mH_mA")),
        dict(xc="mA", yc="mHc", cc="tanb", xl=MA,  yl=MHC, cl=TB, out=p("mA_mHp")),
        dict(xc="mH", yc="mHc", cc="tanb", xl=MH,  yl=MHC, cl=TB, out=p("mH_mHp")),
        # mass vs tan(beta), coloured by the custodial splitting  [paper: mA_tB, ...]
        dict(xc="mA",  yc="tanb", cc="dmHc_mA", xl=MA,  yl=TB, cl=DHC_A, out=p("mA_tB"),
             logy=True, cmap=cmc.vik, csym=True),
        dict(xc="mH",  yc="tanb", cc="dmHc_mH", xl=MH,  yl=TB, cl=DHC_H, out=p("mH_tB"),
             logy=True, cmap=cmc.vik, csym=True),
        dict(xc="mHc", yc="tanb", cc="dmHc_mH", xl=MHC, yl=TB, cl=DHC_H, out=p("mHp_tB"),
             logy=True, cmap=cmc.vik, csym=True),
        # the +a sector (our addition: singlet-like pseudoscalar and its mixing)
        dict(xc="ma", yc="sintheta", cc="tanb", xl=MAL, yl=ST,  cl=TB, out=p("ma_sintheta")),
        dict(xc="mA", yc="ma",       cc="sintheta", xl=MA, yl=MAL, cl=ST, out=p("mA_ma")),
        # the three doublet masses at once, in its three rotations
        dict(xc="mH",  yc="mHc", cc="mA",  xl=MH,  yl=MHC, cl=MA,  out=p("mH_mHp_mA")),
        dict(xc="mA",  yc="mHc", cc="mH",  xl=MA,  yl=MHC, cl=MH,  out=p("mA_mHp_mH")),
        dict(xc="mH",  yc="mA",  cc="mHc", xl=MH,  yl=MA,  cl=MHC, out=p("mH_mA_mHp")),
        # the three scalar masses at once: M_H carried by the colour axis
        dict(xc="mA", yc="ma",       cc="mH", xl=MA, yl=MAL, cl=MH, out=p("mA_ma_mH")),
        dict(xc="ma", yc="lam5",     cc="sintheta", xl=MAL, yl=r"$\lambda_5$", cl=ST,
             out=p("ma_lam5")),
        # departure from alignment: the cos(beta-alpha)-tan(beta) funnel and its mass dependence
        dict(xc="cba", yc="tanb", cc="mH",  xl=CBA, yl=TB, cl=MH,  out=p("cba_tB")),
        dict(xc="cba", yc="tanb", cc="dmH_mHc", xl=CBA, yl=TB, cl=DH_HC, out=p("cba_tB_dmH"),
             cmap=cmc.vik, csym=True),
        dict(xc="mH",  yc="cba",  cc="tanb", xl=MH, yl=CBA, cl=TB, out=p("mH_cba"), logc=True),
        dict(xc="cba", yc="lam1", cc="tanb", xl=CBA, yl=r"$\lambda_1$", cl=TB, out=p("cba_lam1"),
             logc=True),
    ]
    # A parameter held fixed in the scan carries no information: drop the panels
    # that plot it on an axis and recolour the ones that used it for colour.
    def constant(col):
        # a column absent from the Parquet was held fixed in that scan
        return col not in al.columns or al[col].n_unique() <= 1

    LABEL = {"cba": CBA, "tanb": TB, "sintheta": ST, "lam5": r"$\lambda_5$", "ma": MAL, "mH": MH, "mA": MA}

    for s in specs:
        if constant(s["xc"]) or constant(s["yc"]):
            print("skipped (fixed):", os.path.basename(s["out"]))
            continue
        if constant(s["cc"]):
            # pick an informative colour variable that is not already on an axis
            fb = next((c for c in ("sintheta", "lam5", "ma", "mH", "mA")
                       if c not in (s["xc"], s["yc"]) and not constant(c)), None)
            if fb is None:
                print("skipped (no useful colour):", os.path.basename(s["out"]))
                continue
            s = {**s, "cc": fb, "cl": LABEL[fb], "csym": False, "cmap": cmc.batlow}
            print(f"  recoloured by {fb}:", os.path.basename(s["out"]))
        if a.stages:
            pad = lambda v: (np.nanmin(v) - 0.03 * np.ptp(v), np.nanmax(v) + 0.03 * np.ptp(v))
            xv, yv, cv = (ref[s[k]].drop_nans().drop_nulls().to_numpy() for k in ("xc", "yc", "cc"))
            fixed = dict(xlim=pad(xv), ylim=pad(yv), clim=(cv.min(), cv.max()))
            if s.get("logy"):
                fixed["ylim"] = (yv.min() / 1.05, yv.max() * 1.05)
            if s.get("logx"):
                fixed["xlim"] = (xv.min() / 1.05, xv.max() * 1.05)
        else:
            fixed = {}
        for name, title, d in layers:
            if d.height == 0:
                continue
            od = os.path.join(a.out, name)
            os.makedirs(od, exist_ok=True)
            figure(d, fmts=fmts, **{**s, "out": os.path.join(od, s["out"])}, **fixed, title=title)
        print("wrote:", s["out"], "." + "/.".join(fmts))


if __name__ == "__main__":
    main()
