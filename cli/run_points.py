#!/usr/bin/env python3
"""Run SPheno (THDMaII) for a set of 2HDM+a + dark-energy points (option A).

For every point:
  1. physical basis -> Lagrangian basis (python/thdma/physbasis.py);
  2. theory checks of arXiv:2212.14788 (unitarity, bounded from below);
  3. write LesHouches.in from the SARAH template and run SPheno;
  4. read the CP-odd masses and the a0 admixture Z^A_{k,a0} from the SPC;
  5. add Gamma(P_k -> phi phi) as an invisible channel, rescale BRs, and append
     the DE inputs and checks as extra SLHA blocks.

Outputs (in --outdir, default points/out/):
  <name>/LesHouches.in             SPheno input
  <name>/SPheno.spc.THDMaII        raw SPheno output
  <name>/SPheno_DE.spc             SPC with the phi phi channel added
  summary.csv                      one line per point

Usage:
  python3 python/run_points.py [points/benchmarks.json] [--spheno PATH] [--outdir DIR]
"""
import argparse
import csv
import json
import os
import subprocess
import sys

from thdma.physbasis import PhysicalPoint, to_lagrangian          # noqa: E402
from thdma.darkenergy import DEPoint, width_phiphi, eft_checks    # noqa: E402
from thdma.constraints import unitarity, bounded_below, global_minimum  # noqa: E402
from thdma import slha                                             # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SPHENO_DIR = os.environ.get("SPHENO_DIR", os.path.expanduser("~/HEP/SPheno-4.0.4"))

PDG_PHI = 9000007          # placeholder PDG code for the DE quantum (invisible)
PDG_CP_ODD = (36, 46)      # Ah[2] (lighter), Ah[3] (heavier)

PHYS_KEYS = ["tanb", "cba", "mh", "mH", "mA", "mHc", "ma", "sintheta",
             "lam5", "lamP1", "lamP2", "lama", "mchi", "ychi"]
DE_KEYS = ["C5", "Lambda5", "cs2", "kappa", "Za"]

# SPhenoInput flags changed with respect to the SARAH template
SPHENO_FLAGS = {
    11: "1",     # branching ratios
    13: "0",     # no 3-body decays of fermions (not needed here)
    16: "0",     # tree-level decays only (fast; set 1 for full one-loop)
    55: "0",     # tree-level masses: spectrum = physical-basis inputs (set 1 for loop masses)
    57: "1",     # low-energy observables (incl. S, T, U)
    75: "0",     # no WHIZARD files
    76: "2",     # HiggsBounds-5 / HiggsTools input files
    78: "0",     # MadGraph-style output (vanishing blocks)
    520: "1",    # effective Higgs couplings blocks
}


def lagrangian_minpar(L):
    return {1: L.lam1, 2: L.lam2, 3: L.lam3, 4: L.lam4, 5: L.lam5,
            6: L.lamP1, 7: L.lamP2, 8: L.lama, 9: L.M12, 10: L.tanb,
            11: L.bP, 12: L.mP2, 13: L.mchi, 14: L.ychi}


def make_leshouches(template, minpar):
    """Replace Block MINPAR and selected SPhenoInput flags in the SARAH template."""
    out, block = [], None
    for line in template.splitlines():
        head = line.strip().upper()
        if head.startswith("BLOCK"):
            block = head.split()[1]
            out.append(line)
            if block == "MINPAR":
                for k, v in minpar.items():
                    out.append(f"{k:>5d}  {v:16.8E}   # input")
            continue
        if block == "MINPAR" and head and not head.startswith("#"):
            continue
        if block == "SPHENOINPUT" and head and not head.startswith("#"):
            tok = line.split()
            key = int(tok[0])
            if key in SPHENO_FLAGS:
                com = line.split("#", 1)[1] if "#" in line else ""
                line = f"{key:>4d} {SPHENO_FLAGS[key]:>10s}   #{com}"
        out.append(line)
    return "\n".join(out) + "\n"


def run_point(name, phys, de, spheno, template, outdir):
    wdir = os.path.join(outdir, name)
    os.makedirs(wdir, exist_ok=True)

    L = to_lagrangian(phys)
    uni_ok, uni_max = unitarity(L)
    bfb_ok = bounded_below(L)
    vac_ok = global_minimum(L)

    with open(os.path.join(wdir, "LesHouches.in"), "w") as f:
        f.write(make_leshouches(template, lagrangian_minpar(L)))
    res = subprocess.run([spheno, "LesHouches.in", "SPheno.spc.THDMaII"], cwd=wdir,
                         capture_output=True, text=True)
    spc_path = os.path.join(wdir, "SPheno.spc.THDMaII")
    if res.returncode != 0 or not os.path.exists(spc_path):
        print(f"[{name}] SPheno failed:\n{res.stdout[-2000:]}\n{res.stderr[-2000:]}", file=sys.stderr)
        return None
    text = open(spc_path).read()
    blocks = slha.read_blocks(text)
    mass = blocks["MASS"]
    za = blocks.get("PSEUDOSCALARMIX", {})

    # CP-odd states: index 2, 3 in Ah ordering <-> PDG 36, 46; a0 is gauge index 3
    gphi, cp_info = {}, {}
    for k, pdg in zip((2, 3), PDG_CP_ODD):
        m = abs(mass[(pdg,)])
        z = za.get((k, 3), 0.0)
        gphi[pdg] = width_phiphi(de, m, z)
        cp_info[pdg] = (m, z)
        text = slha.add_channel(text, pdg, gphi[pdg], [PDG_PHI, PDG_PHI],
                                f"BR(Ah{k} -> phi phi), DE portal (added analytically)")

    eft = eft_checks(de, {f"{pdg}": cp_info[pdg][0] for pdg in PDG_CP_ODD})
    decays = slha.read_decays(text)
    extra = slha.block_text("DEINPUT", {
        1: (de.C5, "C5"),
        2: (de.Lambda5, "Lambda5 [GeV]"),
        3: (de.cs2, "cs^2"),
        4: (de.kappa, "kappa = P_X"),
        5: (de.Za, "Z_a"),
        6: (de.xi(), "xi = C5^2/(Za Lambda5^2) (1+cs2)^2/(kappa^2 cs^3) [GeV^-2]"),
    }, "dark-energy portal inputs")
    extra += slha.block_text("DEWIDTHS", {
        36: (gphi[36], "Gamma(Ah2 -> phi phi) [GeV]"),
        46: (gphi[46], "Gamma(Ah3 -> phi phi) [GeV]"),
        136: (cp_info[36][1], "Z^A_{2,a0}"),
        146: (cp_info[46][1], "Z^A_{3,a0}"),
    }, "DE partial widths and a0 admixtures")
    extra += slha.block_text("THEORYCHECKS", {
        1: (float(uni_ok), "2212.14788 eq.(17) unitarity (1 = ok)"),
        2: (uni_max, "max |eigenvalue| (< 8 pi)"),
        3: (float(bfb_ok), "2212.14788 eq.(18) bounded from below (1 = ok)"),
        6: (float(vac_ok), "global-minimum (panic-vacuum) condition (1 = ok)"),
        4: (eft["k_over_Lambda5_36"], "k/Lambda5 for Ah2, k = m/(2 cs) (< 1)"),
        5: (eft["k_over_Lambda5_46"], "k/Lambda5 for Ah3 (< 1)"),
    }, "theory checks on effective couplings")
    with open(os.path.join(wdir, "SPheno_DE.spc"), "w") as f:
        f.write(text + extra)

    low = blocks.get("SPHENOLOWENERGY", {})
    row = {"name": name}
    row.update({k: getattr(phys, k) for k in PHYS_KEYS})
    row.update({k: getattr(de, k) for k in DE_KEYS})
    row.update({
        "xi": de.xi(),
        "m_Ah2": cp_info[36][0], "m_Ah3": cp_info[46][0],
        "m_h": mass.get((25,), float("nan")), "m_H": mass.get((35,), float("nan")),
        "m_Hc": mass.get((37,), float("nan")),
    })
    # per-state quantities, in mass order (Ah2 lighter, Ah3 heavier) ...
    per = {}
    for k, pdg in zip((2, 3), PDG_CP_ODD):
        gtot, chans = decays[pdg]
        per[pdg] = {
            "m": cp_info[pdg][0], "za0": cp_info[pdg][1],
            "Gtot": gtot, "Gphiphi": gphi[pdg],
            "BRinvDE": gphi[pdg] / gtot if gtot > 0 else float("nan"),
            "BRtt": sum(br for br, d in chans if sorted(d) == [-6, 6]),
            "BRchichi": sum(br for br, d in chans if sorted(d) == [-52, 52]),
        }
        row.update({f"{q}_Ah{k}": v for q, v in per[pdg].items() if q != "m"})
    # ... and by content: "a" = larger a0 admixture (mostly singlet), "A" = the other.
    # Either can be the lighter one; see .vscode/Context.md.
    pdg_a = max(PDG_CP_ODD, key=lambda p: abs(per[p]["za0"]))
    pdg_A = PDG_CP_ODD[1] if pdg_a == PDG_CP_ODD[0] else PDG_CP_ODD[0]
    row["a_is_Ah"] = 2 if pdg_a == PDG_CP_ODD[0] else 3
    row.update({f"{q}_a": v for q, v in per[pdg_a].items()})
    row.update({f"{q}_A": v for q, v in per[pdg_A].items()})
    row.update({
        "S": low.get((2,), float("nan")), "T": low.get((1,), float("nan")),
        "U": low.get((3,), float("nan")),
        "unitarity_ok": uni_ok, "bfb_ok": bfb_ok, "vacuum_ok": vac_ok,
    })
    return row


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("points", nargs="?", default=os.path.join(REPO, "points", "benchmarks.json"))
    ap.add_argument("--spheno", default=os.path.join(SPHENO_DIR, "bin", "SPhenoTHDMaII"))
    ap.add_argument("--template", default=os.path.join(SPHENO_DIR, "THDMaII", "Input_Files",
                                                       "LesHouches.in.THDMaII"))
    ap.add_argument("--outdir", default=os.path.join(REPO, "points", "out"))
    args = ap.parse_args()

    cfg = json.load(open(args.points))
    template = open(args.template).read()
    os.makedirs(args.outdir, exist_ok=True)

    rows = []
    for name, pt in cfg["points"].items():
        par = dict(cfg.get("defaults", {}))
        par.update(pt)
        phys = PhysicalPoint(**{k: float(par[k]) for k in PHYS_KEYS})
        de = DEPoint(**{k: float(par[k]) for k in DE_KEYS})
        row = run_point(name, phys, de, os.path.abspath(args.spheno), template, os.path.abspath(args.outdir))
        if row is None:
            continue
        rows.append(row)
        print(f"[{name}] m_a={row['m_a']:.1f} m_A={row['m_A']:.1f} (a=Ah{row['a_is_Ah']})  "
              f"Gtot(a)={row['Gtot_a']:.3g} GeV  BR(a->phiphi)={row['BRinvDE_a']:.3f}  "
              f"BR(a->tt)={row['BRtt_a']:.3f}  S,T,U={row['S']:.2e},{row['T']:.2e},{row['U']:.2e}  "
              f"unitarity={'ok' if row['unitarity_ok'] else 'FAIL'} bfb={'ok' if row['bfb_ok'] else 'FAIL'}")

    if rows:
        with open(os.path.join(args.outdir, "summary.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        print(f"Wrote {len(rows)} points to {args.outdir}")


if __name__ == "__main__":
    main()
