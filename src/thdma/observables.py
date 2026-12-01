"""Pull the observables we need out of the parsed SPheno blocks."""
from dataclasses import dataclass

# PDG codes in the THDMaII SPheno output
PDG = {"h": 25, "H": 35, "Ah2": 36, "Ah3": 46, "Hc": 37, "chi": 52}


@dataclass
class Observables:
    S: float
    T: float
    U: float
    mh: float          # loop-corrected 125-like scalar
    mH: float
    mHc: float
    m_Ah2: float       # lighter CP-odd mass eigenstate (by mass, not content; see za_a2)
    m_Ah3: float       # heavier CP-odd mass eigenstate
    za_a2: float       # a0 admixture of Ah2 = Z^A_{2,a0}
    za_a3: float       # a0 admixture of Ah3
    mchi: float


def extract(blocks: dict) -> Observables:
    mass = blocks["MASS"]
    low = blocks.get("SPHENOLOWENERGY", {})
    za = blocks.get("PSEUDOSCALARMIX", {})
    return Observables(
        S=low.get((2,), float("nan")), T=low.get((1,), float("nan")), U=low.get((3,), float("nan")),
        mh=abs(mass.get((PDG["h"],), float("nan"))),
        mH=abs(mass.get((PDG["H"],), float("nan"))),
        mHc=abs(mass.get((PDG["Hc"],), float("nan"))),
        m_Ah2=abs(mass.get((PDG["Ah2"],), float("nan"))),
        m_Ah3=abs(mass.get((PDG["Ah3"],), float("nan"))),
        za_a2=za.get((2, 3), 0.0), za_a3=za.get((3, 3), 0.0),
        mchi=abs(mass.get((PDG["chi"],), float("nan"))),
    )
