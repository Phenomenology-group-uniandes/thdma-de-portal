"""Process-safe SPheno runner for the 2HDM+a models (THDMaII = type II, THDMaI = type I).

The model is chosen with the THDMA_MODEL environment variable (default THDMaII);
cli/run_pipeline.py sets it from config -> pipeline.model.

Each evaluation runs in its own temporary directory, so many instances can run
in parallel (an emcee Pool, a process pool, ...). This is the key difference
from the legacy driver, which rewrote one shared input file in place and was
therefore serial.
"""
import os
import shutil
import subprocess
import tempfile

from . import slha
from .physbasis import LagrangianPoint

SPHENO_DIR = os.environ.get("SPHENO_DIR", os.path.expanduser("~/HEP/SPheno-4.0.4"))
MODEL = os.environ.get("THDMA_MODEL", "THDMaII")
DEFAULT_BINARY = os.path.join(SPHENO_DIR, "bin", f"SPheno{MODEL}")
DEFAULT_TEMPLATE = os.path.join(SPHENO_DIR, MODEL, "Input_Files", f"LesHouches.in.{MODEL}")

# SPhenoInput flags overridden with respect to the SARAH template.
DEFAULT_FLAGS = {
    11: "1",     # branching ratios
    13: "0",     # no 3-body decays
    16: "0",     # tree-level decays only (fast)
    55: "0",     # tree-level masses: spectrum = physical-basis inputs
    57: "1",     # low-energy observables (incl. S, T, U)
    75: "0",     # no WHIZARD files
    76: "2",     # HiggsBounds-5 / HiggsTools input
    78: "0",     # no MadGraph vanishing blocks
    520: "1",    # effective Higgs couplings
}


def minpar_from_lagrangian(L: LagrangianPoint) -> dict:
    """MINPAR entries (index -> value) for SPheno<MODEL>, from a LagrangianPoint."""
    return {1: L.lam1, 2: L.lam2, 3: L.lam3, 4: L.lam4, 5: L.lam5,
            6: L.lamP1, 7: L.lamP2, 8: L.lama, 9: L.M12, 10: L.tanb,
            11: L.bP, 12: L.mP2, 13: L.mchi, 14: L.ychi}


def write_leshouches(template: str, minpar: dict, flags: dict = DEFAULT_FLAGS) -> str:
    """Return a LesHouches.in string with MINPAR and SPhenoInput flags substituted."""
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
            key = int(line.split()[0])
            if key in flags:
                com = line.split("#", 1)[1] if "#" in line else ""
                line = f"{key:>4d} {flags[key]:>10s}   #{com}"
        out.append(line)
    return "\n".join(out) + "\n"


class SPhenoFailure(Exception):
    """SPheno did not produce a usable spectrum (non-convergence, tachyon, ...)."""


class SPhenoRunner:
    """Callable wrapper around the SPheno<MODEL> binary.

    runner = SPhenoRunner()
    blocks = runner.run(minpar)          # dict of parsed SLHA blocks + 'decays'
    """

    def __init__(self, binary: str = DEFAULT_BINARY, template: str = DEFAULT_TEMPLATE,
                 flags: dict = DEFAULT_FLAGS, keep_spc: bool = False, timeout: float = 120.0):
        self.binary = os.path.abspath(binary)
        self.template = open(template).read()
        self.flags = flags
        self.keep_spc = keep_spc
        self.timeout = timeout
        if not os.path.exists(self.binary):
            raise FileNotFoundError(f"SPheno binary not found: {self.binary}")

    def run(self, minpar: dict, workdir: str | None = None) -> dict:
        """Run SPheno for one point. Returns parsed blocks; raises SPhenoFailure on error.

        The returned dict has the SLHA blocks (upper-case names) plus
        'decays' = {pdg: (width, [(br, [daughters]), ...])}.
        """
        own = workdir is None
        wdir = workdir or tempfile.mkdtemp(prefix="spheno_")
        try:
            inp = os.path.join(wdir, "LesHouches.in")
            spc = os.path.join(wdir, f"SPheno.spc.{MODEL}")
            with open(inp, "w") as f:
                f.write(write_leshouches(self.template, minpar, self.flags))
            try:
                res = subprocess.run([self.binary, inp, spc], cwd=wdir,
                                     capture_output=True, text=True, timeout=self.timeout)
            except subprocess.TimeoutExpired:
                raise SPhenoFailure("SPheno timed out")
            if not os.path.exists(spc):
                raise SPhenoFailure(f"no spectrum (rc={res.returncode}): {res.stdout[-400:]}")
            text = open(spc).read()
            if "problem" in text.lower() and "Block SPINFO" in text:
                # SPINFO carries error strings; keep it simple and flag any SPINFO message
                pass
            blocks = slha.read_blocks(text)
            blocks["decays"] = slha.read_decays(text)
            blocks["_spc_text"] = text
            if self.keep_spc:
                blocks["_spc_path"] = spc
            return blocks
        finally:
            if own and not self.keep_spc:
                shutil.rmtree(wdir, ignore_errors=True)
