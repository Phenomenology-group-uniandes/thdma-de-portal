#!/usr/bin/env python3
"""Patch SARAH's SPheno output for a single-generation Dirac fermion (Fchi).

SARAH declares MFchi as a scalar in the main code but as a length-1 array in
CalculateMFchi[EffPot], in the one-loop mass routine and in the output writer,
which gfortran rejects (rank mismatch).  Make every use consistent with a scalar.
Usage: patch_spheno_1x1.py <SPheno model dir> [MODEL (default THDMaII)]
"""
import re
import sys

MODEL = sys.argv[2] if len(sys.argv) > 2 else "THDMaII"
path = f"{sys.argv[1]}/TreeLevelMasses_{MODEL}.f90"
src = open(path).read()


def fix(m):
    body = m.group(0)
    body = body.replace("Real(dp), Intent(out) :: MFchi(1)", "Real(dp), Intent(out) :: MFchi")
    body = body.replace("MFchi = Sqrt( MFchi2 )", "MFchi = Sqrt( MFchi2(1) )")
    return body


new, n = re.subn(r"Subroutine CalculateMFchi(EffPot)?\(.*?End Subroutine CalculateMFchi(EffPot)?",
                 fix, src, flags=re.S)
if n == 0:
    sys.exit("patch_spheno_1x1: CalculateMFchi not found")
open(path, "w").write(new)

d = sys.argv[1]
edits = {
    f"{d}/LoopMasses_{MODEL}.f90": [(r"^MFchi = MFchi_1L\s*$", "MFchi = MFchi_1L(1)"),
                                     (r"^MFchi2 = MFchi2_1L\s*$", "MFchi2 = MFchi2_1L(1)")],
    f"{d}/InputOutput_{MODEL}.f90": [(r"If \(MFchi\(1\)\.Gt\.", "If (MFchi.Gt.")],
}
for f, reps in edits.items():
    txt = open(f).read()
    for pat, rep in reps:
        txt, k = re.subn(pat, rep, txt, flags=re.M)
        n += k
    open(f, "w").write(txt)
print(f"patch_spheno_1x1: {n} edits")
