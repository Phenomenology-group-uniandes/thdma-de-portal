"""Dark-energy portal: analytic widths of the CP-odd states into phi phi.

Operator (gauge basis, before EWSB):  (C5/Lambda5) a0 d_mu phi d^mu phi.
After canonical normalisation of a0 (Z_a from the dim-8 operator) and of the
k-essence fluctuations (Sigma = kappa/cs2), a mass eigenstate P_k with
a0-component Z^A_{k,a0} decays as

    Gamma(P_k -> phi phi) = xi * |Z^A_{k,a0}|^2 * m_k^3 / (128 pi),
    xi = (C5^2 / Z_a) / Lambda5^2 * (1 + cs2)^2 / (kappa^2 cs2^{3/2}).

For cs2 = kappa = Z_a = 1 this is the canonical-quintessence result
C5^2 m^3 / (32 pi Lambda5^2), the same structure as h -> G0 G0 in the SM
(L = (h/v)(dG0)^2, Gamma = m_h^3/(32 pi v^2)).  Note: arXiv paper v2 has 1/(128 pi)
and 1/(512 pi); it misses the factor 2 from the two contractions of the identical
phi fields in the amplitude, |M|^2 = 4 g^2 (p1.p2)^2.  m_k is the physical mass, so Z_a only enters
through C5_phys = C5/sqrt(Z_a); it is otherwise absorbed in the effective
2HDM+a parameters (see the presentation).
"""
import math
from dataclasses import dataclass


@dataclass
class DEPoint:
    C5: float
    Lambda5: float      # GeV
    cs2: float
    kappa: float
    Za: float = 1.0

    def xi(self) -> float:
        cs = math.sqrt(self.cs2)
        return (self.C5**2 / self.Za) / self.Lambda5**2 * (1 + self.cs2)**2 / (self.kappa**2 * cs**3)


def width_phiphi(de: DEPoint, mass: float, za_a0: float) -> float:
    """Partial width of a CP-odd eigenstate with mass `mass` and a0-admixture `za_a0`."""
    return de.xi() * za_a0**2 * mass**3 / (128 * math.pi)


def eft_checks(de: DEPoint, masses):
    """Validity conditions of the collider EFT (paper, Sec. 5.1)."""
    out = {}
    for name, m in masses.items():
        k = m / (2 * math.sqrt(de.cs2))   # momentum of each phi in the rest frame
        out[f"k_over_Lambda5_{name}"] = k / de.Lambda5
    out["Za_positive"] = de.Za > 0
    out["kappa_positive"] = de.kappa > 0
    return out
