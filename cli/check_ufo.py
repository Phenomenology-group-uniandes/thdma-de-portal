#!/usr/bin/env python3
"""Check that the SARAH-generated UFO for THDMaII contains the vertices needed
for 2HDM+a collider studies, and print their couplings.

Usage: python3 python/check_ufo.py [UFO_DIR]
"""
import importlib
import os
import sys

UFO = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser(
    "~/HEP/SARAH-4.15.5/Output/THDMaII/EWSB/UFO")

# SARAH writes Python-2 style implicit imports: load the modules from the UFO dir itself
sys.path.insert(0, os.path.abspath(UFO))
particles = importlib.import_module("particles")
vertices = importlib.import_module("vertices")

# (description, set of particle names as written in the UFO, must contain)
# Four-scalar vertices are not checked: MakeUFO[] excludes SSSS (and GGS, GGV) by
# default; use MakeUFO[Exclude -> {}] if they are needed.
REQUIRED = [
    ("a  -> t t~       (di-top signal)",          ["Ah2", "u3", "u3bar"], "ZA22"),
    ("A  -> t t~",                                 ["Ah3", "u3", "u3bar"], "ZA32"),
    ("a  -> b b~",                                 ["Ah2", "d3", "d3bar"], "ZA21"),
    ("a  -> chi chi~   (DM, via a0 admixture)",    ["Ah2", "chi", "chibar"], "ZA23"),
    ("A  -> chi chi~",                             ["Ah3", "chi", "chibar"], "ZA33"),
    ("A  -> a h        (bP, lamP portal)",         ["Ah2", "Ah3", "h1"], "BP"),
    ("h  -> a a",                                  ["Ah2", "Ah2", "h1"], "LamP1"),
    ("H  -> a Z",                                  ["Ah2", "h2", "Z"], None),
    ("A  -> h Z",                                  ["Ah3", "h1", "Z"], None),
    ("H+ -> a W+",                                 ["Ah2", "Hm2", "Wmc"], None),
    ("H- -> b t~",                                 ["Hm2c", "d3", "u3bar"], None),
    ("g t t~ (QCD, gg -> a via top loop)",         ["g", "u3", "u3bar"], None),
]


def key(names):
    return tuple(sorted(names))


index = {}
for v in vertices.all_vertices:
    index.setdefault(key(p.name for p in v.particles), []).append(v)

print(f"UFO: {UFO}\n{len(particles.all_particles)} particles, {len(vertices.all_vertices)} vertices\n")
ok = True
for desc, names, must in REQUIRED:
    vs = index.get(key(names), [])
    if not vs:
        print(f"MISSING  {desc:42s} {names}")
        ok = False
        continue
    vals = sorted({c.value for v in vs for c in v.couplings.values()})
    tag = "ok" if (must is None or any(must in s for s in vals)) else "CHECK"
    if tag != "ok":
        ok = False
    print(f"{tag:8s} {desc:42s} {[c.name for v in vs for c in v.couplings.values()]}")
    for s in vals:
        print(f"           {s}")
print("\nAll required vertices present." if ok else "\nSome vertices missing or unexpected.")
sys.exit(0 if ok else 1)
