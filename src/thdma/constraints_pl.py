"""Vectorised (polars) theory constraints of arXiv:2212.14788.

Eq. (16): perturbative unitarity, including the roots x_i of the cubic eq. (17).
Eq. (18): bounded-from-below conditions.

The constraints act on the quartic couplings of the unbroken-phase potential
(conventions of physbasis.py); with a dark-energy background these are the
canonically normalised (effective) couplings.

Input frames carry either the Lagrangian columns
    lam1, lam2, lam3, lam4, lam5, lamP1, lamP2, lama
or the physical-basis columns
    tanb, cba, mh, mH, mA, mHc, ma, sintheta, lam3, lamP1, lamP2, lama
(the latter are converted with `add_lagrangian`).
"""
import math

import numpy as np
import polars as pl

V_SM = 246.22  # GeV
EIGHT_PI = 8 * math.pi
FOUR_PI = 4 * math.pi

LAG_COLS = ["lam1", "lam2", "lam3", "lam4", "lam5", "lamP1", "lamP2", "lama"]
PHYS_COLS = ["tanb", "cba", "mh", "mH", "mA", "mHc", "ma", "sintheta",
             "lam5", "lamP1", "lamP2", "lama"]


def add_lagrangian(df: pl.DataFrame, v: float = V_SM) -> pl.DataFrame:
    """Physical basis -> lam1..lam4, bP, mP2, m11sq, m22sq, m12sq, M12.

    lam5 is the free knob; M^2 = M_A0^2 + lam5 v^2 (2212.14788 eqs. (2), (11)).
    """
    beta = pl.col("tanb").arctan()
    alpha = beta - pl.col("cba").arccos()
    sb, cb, sa, ca = beta.sin(), beta.cos(), alpha.sin(), alpha.cos()
    st = pl.col("sintheta")
    ct2 = 1 - st**2
    tb = pl.col("tanb")
    l5 = pl.col("lam5")
    v2 = v * v
    mA0sq = pl.col("mA")**2 * ct2 + pl.col("ma")**2 * st**2
    mPPsq = pl.col("mA")**2 * st**2 + pl.col("ma")**2 * ct2
    M2 = mA0sq + l5 * v2
    m12sq = M2 * sb * cb
    a_ = ca**2 * pl.col("mH")**2 + sa**2 * pl.col("mh")**2
    b_ = ca * sa * (pl.col("mH")**2 - pl.col("mh")**2)
    d_ = sa**2 * pl.col("mH")**2 + ca**2 * pl.col("mh")**2
    df = df.with_columns(
        lam1=(a_ - m12sq * tb) / (cb**2 * v2),
        lam2=(d_ - m12sq / tb) / (sb**2 * v2),
        lam4=(M2 + mA0sq - 2 * pl.col("mHc")**2) / v2,
        bP=-(pl.col("mA")**2 - pl.col("ma")**2) * st * ct2.sqrt() / v,
        mP2=mPPsq - pl.col("lamP1") * v2 * cb**2 - pl.col("lamP2") * v2 * sb**2,
        m12sq=m12sq,
        M12=-m12sq,
    )
    df = df.with_columns(lam3=(b_ + m12sq) / (sb * cb * v2) - pl.col("lam4") - l5)
    l345 = pl.col("lam3") + pl.col("lam4") + l5
    return df.with_columns(
        m11sq=m12sq * tb - 0.5 * v2 * (pl.col("lam1") * cb**2 + l345 * sb**2),
        m22sq=m12sq / tb - 0.5 * v2 * (pl.col("lam2") * sb**2 + l345 * cb**2),
    )


def _cubic_max_root(df: pl.DataFrame) -> np.ndarray:
    """max |x_i| over the roots of eq. (17), for all rows at once (batched eigvals)."""
    l1, l2, l3, l4, la, p1, p2 = (df[c].to_numpy() for c in
                                  ("lam1", "lam2", "lam3", "lam4", "lama", "lamP1", "lamP2"))
    # monic cubic x^3 + c2 x^2 + c1 x + c0
    c2 = -3 * (la + l1 + l2)
    c1 = 9 * l1 * la + 9 * l2 * la - 4 * p1**2 - 4 * p2**2 - 4 * l3**2 - 4 * l3 * l4 - l4**2 + 9 * l1 * l2
    c0 = (12 * p2**2 * l1 + 12 * p1**2 * l2 - 16 * p1 * p2 * l3 - 8 * p1 * p2 * l4
          + (-27 * l1 * l2 + 12 * l3**2 + 12 * l3 * l4 + 3 * l4**2) * la)
    n = len(c0)
    comp = np.zeros((n, 3, 3))
    comp[:, 0, :] = np.stack([-c2, -c1, -c0], axis=1)
    comp[:, 1, 0] = 1.0
    comp[:, 2, 1] = 1.0
    return np.abs(np.linalg.eigvals(comp)).max(axis=1)


def evaluate(df: pl.DataFrame) -> pl.DataFrame:
    """Add one boolean column per condition plus `unitarity_ok`, `bfb_ok`, `valid`."""
    if not set(LAG_COLS) <= set(df.columns):
        missing = set(PHYS_COLS) - set(df.columns)
        if missing:
            raise ValueError(f"need Lagrangian columns {LAG_COLS} or physical columns; missing {sorted(missing)}")
        df = add_lagrangian(df)

    l1, l2, l3, l4, l5 = (pl.col(c) for c in ("lam1", "lam2", "lam3", "lam4", "lam5"))
    la, p1, p2 = pl.col("lama"), pl.col("lamP1"), pl.col("lamP2")

    def eig_k(lk, sign):
        return (0.5 * (l1 + l2 + sign * ((l1 - l2)**2 + 4 * lk**2).sqrt())).abs()

    df = df.with_columns(cubic_max_root=pl.Series(_cubic_max_root(df)).fill_nan(None))
    df = df.with_columns(
        # eq. (16)
        uni_cubic=(pl.col("cubic_max_root") < EIGHT_PI).fill_null(False),
        uni_lamP=(p1.abs() < FOUR_PI) & (p2.abs() < FOUR_PI),
        uni_l3_pm_l4=((l3 + l4).abs() < FOUR_PI) & ((l3 - l4).abs() < FOUR_PI),
        uni_eig_k=pl.max_horizontal(eig_k(l4, 1), eig_k(l4, -1), eig_k(l5, 1), eig_k(l5, -1)) < EIGHT_PI,
        uni_l3_2l4_3l5=((l3 + 2 * l4 + 3 * l5).abs() < EIGHT_PI) & ((l3 + 2 * l4 - 3 * l5).abs() < EIGHT_PI),
        uni_l3_pm_l5=((l3 + l5).abs() < EIGHT_PI) & ((l3 - l5).abs() < EIGHT_PI),
    )

    # eq. (18). sqrt of a negative argument gives NaN, and polars orders NaN above every
    # number (NaN > 0 is True), so map NaN -> null and treat null as a failure.
    def pos(e):
        return (e.fill_nan(None) > 0).fill_null(False)

    mn = pl.min_horizontal(pl.lit(0.0), l4 - l5.abs())
    lb12 = (l1 * l2).sqrt() + l3 + mn
    lb1P = (l1 * la / 2).sqrt() + p1
    lb2P = (l2 * la / 2).sqrt() + p2
    last = ((l1 * l2 * la / 2).sqrt() + p1 * l2.sqrt() + p2 * l1.sqrt()
            + (l3 + mn) * (la / 2).sqrt() + math.sqrt(2) * (lb12 * lb1P * lb2P).sqrt())
    df = df.with_columns(
        bfb_positive=pos(l1) & pos(l2) & pos(la),
        bfb_lam12=pos(lb12),
        bfb_lam1P2P=pos(lb1P) & pos(lb2P),
        bfb_global=pos(last),
    )
    # global-minimum (panic-vacuum) condition, when the soft masses are available
    # (physical-basis input): m12^2 (m11^2 - k^2 m22^2)(tanb - k) > 0, k=(l1/l2)^(1/4).
    if {"m11sq", "m22sq", "m12sq"} <= set(df.columns):
        k = pl.when(l1 * l2 > 0).then((l1 / l2).pow(0.25)).otherwise(None)
        disc = pl.col("m12sq") * (pl.col("m11sq") - k**2 * pl.col("m22sq")) * (pl.col("tanb") - k)
        df = df.with_columns(vac_global=(disc > 0).fill_null(False))

    uni = [c for c in df.columns if c.startswith("uni_")]
    bfb = [c for c in df.columns if c.startswith("bfb_")]
    vac = [c for c in df.columns if c.startswith("vac_")]
    df = df.with_columns(
        unitarity_ok=pl.all_horizontal(uni),
        bfb_ok=pl.all_horizontal(bfb),
    )
    if vac:
        df = df.with_columns(vacuum_ok=pl.all_horizontal(vac))
    else:
        df = df.with_columns(vacuum_ok=pl.lit(True))
    return df.with_columns(valid=pl.col("unitarity_ok") & pl.col("bfb_ok") & pl.col("vacuum_ok"))
