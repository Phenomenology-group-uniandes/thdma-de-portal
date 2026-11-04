"""Tree-level theory constraints of arXiv:2212.14788, eqs. (17)-(18).

They act on the quartic couplings of the unbroken-phase potential, which are
unaffected by EWSB.  With a dark-energy background they must be evaluated on
the canonically normalised (effective) couplings, which is what LagrangianPoint
holds.
"""
import math
import numpy as np


def unitarity(L):
    l1, l2, l3, l4, l5 = L.lam1, L.lam2, L.lam3, L.lam4, L.lam5
    la, p1, p2 = L.lama, L.lamP1, L.lamP2
    c = [1.0,
         -3 * (la + l1 + l2),
         9 * l1 * la + 9 * l2 * la - 4 * p1**2 - 4 * p2**2 - 4 * l3**2 - 4 * l3 * l4 - l4**2 + 9 * l1 * l2,
         12 * p2**2 * l1 + 12 * p1**2 * l2 - 16 * p1 * p2 * l3 - 8 * p1 * p2 * l4
         + (-27 * l1 * l2 + 12 * l3**2 + 12 * l3 * l4 + 3 * l4**2) * la]
    x = np.roots(c)
    eig = [abs(xi) for xi in x]
    for lk in (l4, l5):
        r = math.sqrt((l1 - l2)**2 + 4 * lk**2)
        eig += [abs(0.5 * (l1 + l2 + r)), abs(0.5 * (l1 + l2 - r))]
    eig += [abs(l3 + 2 * l4 + 3 * l5), abs(l3 + 2 * l4 - 3 * l5), abs(l3 + l5), abs(l3 - l5)]
    ok = (max(eig) < 8 * math.pi and abs(p1) < 4 * math.pi and abs(p2) < 4 * math.pi
          and abs(l3 + l4) < 4 * math.pi and abs(l3 - l4) < 4 * math.pi)
    return ok, max(eig)


def bounded_below(L):
    l1, l2, l3, l4, l5 = L.lam1, L.lam2, L.lam3, L.lam4, L.lam5
    la, p1, p2 = L.lama, L.lamP1, L.lamP2
    if not (l1 > 0 and l2 > 0 and la > 0):
        return False
    l12 = math.sqrt(l1 * l2) + l3 + min(0.0, l4 - abs(l5))
    l1p = math.sqrt(l1 * la / 2) + p1
    l2p = math.sqrt(l2 * la / 2) + p2
    if not (l12 > 0 and l1p > 0 and l2p > 0):
        return False
    last = (math.sqrt(l1 * l2 * la / 2) + p1 * math.sqrt(l2) + p2 * math.sqrt(l1)
            + (l3 + min(0.0, l4 - abs(l5))) * math.sqrt(la / 2)
            + math.sqrt(2) * math.sqrt(l12 * l1p * l2p))
    return last > 0


def global_minimum(L):
    """Panic-vacuum condition: the EW vacuum is the global minimum.
    m12^2 (m11^2 - k^2 m22^2)(tanb - k) > 0,  k = (lam1/lam2)^(1/4).
    Needs the soft masses on LagrangianPoint (physical-basis input).
    """
    if L.lam1 * L.lam2 <= 0:
        return False
    k = (L.lam1 / L.lam2) ** 0.25
    return L.m12sq * (L.m11sq - k**2 * L.m22sq) * (L.tanb - k) > 0

