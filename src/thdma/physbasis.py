"""Physical basis -> Lagrangian basis for the type-II 2HDM+a.

Conventions (arXiv:2212.14788 eqs. (1), (2), (5), (6)):
    V = m11^2|H1|^2 + m22^2|H2|^2 - m12^2 (H1^+H2 + h.c.)
        + l1/2|H1|^4 + l2/2|H2|^4 + l3|H1|^2|H2|^2 + l4|H1^+H2|^2
        + l5/2[(H1^+H2)^2 + h.c.]
        + 1/2 mP^2 a0^2 + la/4 a0^4 + a0^2 (lP1|H1|^2 + lP2|H2|^2)
        + (i bP a0 H1^+H2 + h.c.)

Free parameters (physical basis). Following the paper, the five quartics
l1..l5 are DERIVED from the masses and angles; the extra 2HDM knob is lam5
(equivalently M^2 = m12^2/(sb cb) = M_A0^2 + lam5 v^2). The +a sector adds the
mostly-singlet CP-odd mass m_a, the mixing sin(theta), and lamP1, lamP2, lama:

    tanb, cba=cos(beta-alpha), mh, mH, mHc, mA (mostly-doublet CP-odd),
    ma (mostly-singlet CP-odd; either ordering allowed), sintheta, lam5, lamP1, lamP2, lama.

The CP-odd mass that enters the 2HDM relations is the unmixed
M_A0^2 = cos^2(theta) mA^2 + sin^2(theta) ma^2;  (A0, a0)^T = R(theta) (A, a)^T.
The SARAH model uses M12 = -m12^2 (see model/THDMaII/THDMaII.m).

All a0 parameters are the canonically normalised ones, i.e. any kinetic
rescaling Z_a from the dimension-8 dark-energy operator is already absorbed.
"""
import math
from dataclasses import dataclass, asdict

V_SM = 246.22  # GeV


@dataclass
class PhysicalPoint:
    tanb: float
    cba: float          # cos(beta - alpha), with sin(beta - alpha) > 0
    mh: float
    mH: float
    mA: float           # mostly-doublet CP-odd state (label by content, not mass)
    mHc: float
    ma: float           # mostly-singlet CP-odd state (may be heavier than mA)
    sintheta: float
    lam5: float         # the extra 2HDM knob (<-> M^2 <-> m12^2)
    lamP1: float
    lamP2: float
    lama: float
    mchi: float
    ychi: float


@dataclass
class LagrangianPoint:
    lam1: float
    lam2: float
    lam3: float
    lam4: float
    lam5: float
    lamP1: float
    lamP2: float
    lama: float
    M12: float          # = -m12^2  (SARAH convention)
    tanb: float
    bP: float
    mP2: float
    mchi: float
    ychi: float
    m11sq: float = 0.0   # soft mass-squared terms (for the global-minimum check)
    m22sq: float = 0.0
    m12sq: float = 0.0


def to_lagrangian(p: PhysicalPoint, v: float = V_SM) -> LagrangianPoint:
    beta = math.atan(p.tanb)
    sb, cb = math.sin(beta), math.cos(beta)
    alpha = beta - math.acos(p.cba)
    sa, ca = math.sin(alpha), math.cos(alpha)
    st = p.sintheta
    ct = math.sqrt(1.0 - st * st)
    v2 = v * v

    # Unmixed CP-odd mass feeding the 2HDM relations, and M^2 from lam5 (the knob).
    mA0sq = p.mA**2 * ct**2 + p.ma**2 * st**2
    M2 = mA0sq + p.lam5 * v2
    m12sq = M2 * sb * cb

    # CP-even block -> lam1, lam2, lam3 (2212.14788 eq. (2))
    a_ = ca**2 * p.mH**2 + sa**2 * p.mh**2
    b_ = ca * sa * (p.mH**2 - p.mh**2)
    d_ = sa**2 * p.mH**2 + ca**2 * p.mh**2
    lam1 = (a_ - m12sq * p.tanb) / (cb**2 * v2)
    lam2 = (d_ - m12sq / p.tanb) / (sb**2 * v2)
    lam4 = (M2 + mA0sq - 2 * p.mHc**2) / v2
    l345 = (b_ + m12sq) / (sb * cb * v2)
    lam3 = l345 - lam4 - p.lam5

    # soft masses from the tadpole (minimisation) conditions
    m11sq = m12sq * p.tanb - 0.5 * v2 * (lam1 * cb**2 + (lam3 + lam4 + p.lam5) * sb**2)
    m22sq = m12sq / p.tanb - 0.5 * v2 * (lam2 * sb**2 + (lam3 + lam4 + p.lam5) * cb**2)

    # a0 sector: off-diagonal -bP v for A0 = -sb sigma1 + cb sigma2
    mPPsq = p.mA**2 * st**2 + p.ma**2 * ct**2
    bP = -(p.mA**2 - p.ma**2) * st * ct / v
    mP2 = mPPsq - p.lamP1 * v2 * cb**2 - p.lamP2 * v2 * sb**2

    return LagrangianPoint(lam1, lam2, lam3, lam4, p.lam5, p.lamP1, p.lamP2, p.lama,
                           -m12sq, p.tanb, bP, mP2, p.mchi, p.ychi,
                           m11sq=m11sq, m22sq=m22sq, m12sq=m12sq)


def as_dict(obj):
    return asdict(obj)
