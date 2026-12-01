"""HiggsBounds + HiggsSignals for one SPheno point, with the dark-energy channel added.

Shared by the MCMC likelihood (thdma.likelihood) and the post-processing
script (cli/run_higgstools.py).

Invisible = chi chi (DM, PDG 52, already in SPheno's DECAY blocks) + phi phi
(DE, PDG 9000007, added here). Both are passed to HiggsTools as invisible, so
they end up in Decay::directInv and feed the combined `inv` channel, also
through cascades (H -> Z a, a -> inv, ...).

Pitfall: HiggsTools' `invisiblePDGs` REPLACES its default list, so the
neutrinos (12, 14, 16) must be listed explicitly. With the default list the
SPheno output gives invisible = 0 (chi chi and phi phi are read as decays into
two unknown BSM states).

The HiggsTools datasets are slow to load, so they are loaded once per process
(lazily) and cached in module globals; this is fork/Pool friendly.
"""
import math
import os
import tempfile

from . import slha

PDG_PHI = 9000007
CP_ODD = {36: 2, 46: 3}     # PDG -> row of PSEUDOSCALARMIX (Ah ordering); a0 is column 3

DEFAULTS = {
    "hbdataset": "~/HEP/HBDataSet-1.7",
    "hsdataset": "~/HEP/HSDataSet-1.1",
    "neutral_pdgs": [25, 35, 36, 46],
    "charged_pdgs": [37],
    "invisible_pdgs": [12, 14, 16, 52, PDG_PHI],
    "hs_dchi2_max": 6.18,
}

_STATE = {}


def config(cfg=None):
    return {**DEFAULTS, **(cfg or {})}


def _load(cfg):
    key = (cfg["hbdataset"], cfg["hsdataset"])
    if _STATE.get("key") == key:
        return _STATE
    import Higgs.bounds as HB
    import Higgs.predictions as HP
    import Higgs.signals as HS
    _STATE.clear()
    _STATE["key"] = key
    _STATE["bounds"] = HB.Bounds(os.path.expanduser(cfg["hbdataset"]))
    _STATE["signals"] = HS.Signals(os.path.expanduser(cfg["hsdataset"]))
    _STATE["tmp"] = tempfile.mkdtemp(prefix=f"ht_{os.getpid()}_")
    # HiggsSignals reference: an SM-like h
    pred = HP.Predictions()
    h = pred.addParticle(HP.BsmParticle("h", "neutral", "even"))
    h.setMass(125.09)
    HP.effectiveCouplingInput(h, HP.smLikeEffCouplings)
    _STATE["chi2_sm"] = _STATE["signals"](pred)
    return _STATE


def gamma_phiphi(xi, mass, za0):
    """Gamma(P_k -> phi phi) = xi |Z^A_{k,a0}|^2 m_k^3 / (128 pi)."""
    return xi * za0**2 * mass**3 / (128 * math.pi)


def cp_odd_states(blocks):
    """{pdg: (mass, a0 admixture)} for the two CP-odd states."""
    mass, za = blocks["MASS"], blocks.get("PSEUDOSCALARMIX", {})
    return {pdg: (abs(mass[(pdg,)]), za.get((k, 3), 0.0)) for pdg, k in CP_ODD.items()}


def add_phiphi(text, blocks, xi):
    """SLHA text with P_k -> phi phi added to 36 and 46 (other BRs rescaled)."""
    widths = {}
    for pdg, (m, z) in cp_odd_states(blocks).items():
        g = gamma_phiphi(float(xi), m, z)
        widths[pdg] = g
        if g > 0:
            text = slha.add_channel(text, pdg, g, [PDG_PHI, PDG_PHI],
                                    f"BR(Ah -> phi phi), DE portal, xi={xi:g}")
    return text, widths


def evaluate(text, cfg=None, detail=True):
    """Run HiggsBounds + HiggsSignals on an SLHA text (DE channel already added)."""
    import Higgs.tools.Input as hinput
    cfg = config(cfg)
    st = _load(cfg)
    neutral, charged = cfg["neutral_pdgs"], cfg["charged_pdgs"]
    # one file per process: the cached state (and its tmp dir) may have been
    # inherited through fork, so the path must depend on the *current* pid
    path = os.path.join(st["tmp"], f"point_{os.getpid()}.slha")
    with open(path, "w") as f:
        f.write(text)
    dc = hinput.readHB5SLHA(path, neutral, charged, invisiblePDGs=cfg["invisible_pdgs"])
    pred = hinput.predictionsFromDict(dc, [str(p) for p in neutral], [str(p) for p in charged], [])
    hb = st["bounds"](pred)
    chi2 = st["signals"](pred)
    out = {"hb_allowed": bool(hb.allowed), "hs_chi2": float(chi2),
           "hs_dchi2": float(chi2 - st["chi2_sm"])}
    worst = (0.0, "", "")
    for pdg in neutral + charged:
        lim = hb.selectedLimits.get(str(pdg))
        r = float(lim.obsRatio()) if lim is not None else 0.0
        key = lim.limit().citeKey() if (lim is not None and detail) else ""
        if detail:
            out[f"hb_obs_{pdg}"] = r
            out[f"hb_key_{pdg}"] = key
        if r > worst[0]:
            worst = (r, str(pdg), key)
    out["hb_obs_max"], out["hb_pdg_max"], out["hb_key_max"] = worst
    for pdg in neutral:
        out[f"brinv_{pdg}"] = float(dc.get(f"br_{pdg}_directInv", 0.0))
    return out
