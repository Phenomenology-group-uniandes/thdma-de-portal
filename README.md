# collider-thdm-a-DE

SARAH/SPheno implementation of the type-II **2HDM+a** with Dirac dark matter, plus a
**dark-energy (DE) portal**. It accompanies the paper *Collider Probes of Dark Energy
Microphysics* (Bashyam, Gurrola, Flórez, Rodríguez).

The DE scalar φ couples derivatively to the singlet mediator a⁰:

    L ⊃ (C5/Λ5) a⁰ (∂φ)²  +  (C8/Λ8⁴) (∂φ)² (∂a⁰)²

This repository implements **option A**:

* **SARAH/SPheno** handle a clean 2HDM+a and know nothing about φ. Its a⁰ parameters are
  the canonically normalised ones, so the kinetic rescaling Z_a from the dimension-8
  operator is already absorbed.
* **Python post-processing** adds the invisible channel P_k → φφ for both CP-odd states
  analytically:

      Γ(P_k → φφ) = ξ |Z^A_{k,a⁰}|² m_k³ / (128π),
      ξ = C5² / (Z_a Λ5²) · (1 + c_s²)² / (κ² c_s³)

  All of the DE microphysics (c_s², κ = P_X, Z_a, C5/Λ5) enters through the single number ξ.

  The normalisation is 4× larger than in the paper draft (v2): the amplitude carries a
  factor 2 from the two contractions of the identical φ fields, |M|² = 4g²(p₁·p₂)². For
  c_s = κ = Z_a = 1 this gives C5² m³/(32π Λ5²), cross-checked with h → G⁰G⁰ in the SM.

`presentation/thdma_de.pdf` derives all of this step by step: the potential, EWSB, the
rescalings, and the proposal.

## Layout

| Path | Contents |
|---|---|
| `model/THDMaII/` | SARAH model (`THDMaII.m`, `particles.m`, `parameters.m`, `SPheno.m`) |
| `scripts/compile_sarah.wls` | runs SARAH, `MakeSPheno[]` (add `--ufo`, `--tex` for UFO/LaTeX) |
| `scripts/build_spheno.sh` | copies the SARAH output into SPheno, applies the 1×1 patch, compiles `SPhenoTHDMaII` |
| `scripts/patch_spheno_1x1.py` | fixes SARAH's rank mismatches for the one-generation Dirac χ |
| `src/thdma/physbasis.py` | physical basis → Lagrangian basis (arXiv:2212.14788 conventions) |
| `src/thdma/constraints.py` | unitarity and bounded-from-below, eqs. (16)–(18) of 2212.14788 (scalar, used by `run_points.py`) |
| `src/thdma/constraints_pl.py` | the same constraints, vectorised with polars |
| `cli/check_constraints.py` | CLI: CSV/Parquet/JSON points → validity flags per condition (≈1 M points/s) |
| `src/thdma/darkenergy.py` | ξ and Γ(P_k → φφ), EFT checks |
| `src/thdma/slha.py` | minimal SLHA reader and DECAY editor |
| `src/thdma/spheno.py` | process-safe SPheno runner (one temp dir per point) |
| `src/thdma/observables.py` | pulls S,T,U, masses and a⁰ admixtures from the SPC |
| `src/thdma/stu.py` | S,T,U experimental values + Gaussian likelihood (Gfitter 2018) |
| `src/thdma/likelihood.py` | layered log-posterior: ranges → theory cut → SPheno → S,T,U |
| `src/thdma/mcmc.py` | emcee driver, parallel (Pool), streams all points to Parquet |
| `cli/scan_mcmc.py` | run the MCMC from a YAML config |
| `config/scan.yaml` | scan ranges, fixed values, S,T,U, MCMC settings |
| `cli/run_points.py` | points → SPheno → SPC with the DE channel |
| `cli/check_constraints.py` | CLI: CSV/Parquet/JSON points → validity flags per condition (≈1 M points/s) |
| `cli/check_ufo.py` | checks that the UFO has the key vertices (a t t̄, a χχ̄, A a h, …) |
| `cli/make_results_table.py` | builds the benchmark slides from `summary.csv` |
| `points/benchmarks.json` | 5 benchmark points |
| `presentation/` | pedagogical Beamer slides (Spanish) |

## Parameter-space MCMC

Free parameters are physical (2212.14788 eq. quartic_phys): `tanb, mH, mA, mHc, ma,
sintheta, lam5` (the extra 2HDM knob ↔ m₁₂² ↔ M²) and the +a quartics `lamP1, lamP2,
lama`; `cba`, `mh`, `mchi`, `ychi` fixed by default. The masses are the inputs and the
quartics are solved analytically, so positive masses are assumed from the start. Each
`config/scan.yaml` field is a fixed value or a `[min, max]` range.

The log-posterior is layered cheap → expensive: range prior → theory cut (unitarity + BFB
+ global minimum, no SPheno if it fails) → SPheno (reject tachyon/non-convergence) → S,T,U
Gaussian (+ optional Higgs-mass window and user hooks, e.g. HiggsTools). Each evaluation
runs SPheno in its own temp dir, so `emcee` runs in parallel over a process Pool.

```bash
.venv/bin/python -m pip install -e .        # once
.venv/bin/python cli/scan_mcmc.py           # uses config/scan.yaml -> results/scan.parquet
.venv/bin/python cli/scan_mcmc.py --nwalkers 64 --nsteps 2000 --nproc 24 --out results/run1.parquet
```

Every proposed point is streamed to Parquet with the free parameters, derived `lam1..lam4`,
`S,T,U`, the loop masses, the a⁰ admixtures, `log_post`, and a `stage` flag (0 outside box,
1 theory-rejected, 2 SPheno-failed, 3 fully evaluated).

## Installation (as done here)

```bash
# SARAH 4.15.5 and SPheno 4.0.4 in ~/HEP
cd ~/HEP
curl -LO "https://sarah.hepforge.org/downloads/?f=SARAH-4.15.5.tar.gz"   # save as SARAH-4.15.5.tar.gz
curl -LO "https://spheno.hepforge.org/downloads/?f=SPheno-4.0.4.tar.gz"  # save as SPheno-4.0.4.tar.gz
tar xzf SARAH-4.15.5.tar.gz && tar xzf SPheno-4.0.4.tar.gz

# make SARAH loadable as <<SARAH` from any notebook (optional)
ln -s ~/HEP/SARAH-4.15.5 ~/.Wolfram/Applications/SARAH

# link the model into SARAH (the model lives in this repo)
ln -s $PWD/model/THDMaII ~/HEP/SARAH-4.15.5/Models/THDMaII
```

SPheno's Makefile only accepts `F90=gfortran` literally, so put the desired gfortran first
in `PATH`. Here that is the conda one:

```bash
export PATH=$HOME/.anaconda3/envs/root_delphes_env/bin:$PATH
cd ~/HEP/SPheno-4.0.4 && make F90=gfortran      # serial: parallel make breaks module order
```

## Usage

```bash
wolframscript -file scripts/compile_sarah.wls --ufo   # about 10 min; SPheno code + UFO
scripts/build_spheno.sh
.venv/bin/python cli/check_ufo.py                            # vertex check of the UFO
.venv/bin/python cli/run_points.py                           # uses points/benchmarks.json
.venv/bin/python cli/make_results_table.py && (cd presentation && latexmk -pdf thdma_de.tex)
```

SARAH can hang. The scripts have no interactive steps, but wrap long runs in
`timeout`, as done here.

Outputs go to `points/out/<point>/`:

* `SPheno.spc.THDMaII`: raw SPheno spectrum, decays, S/T/U, unitarity, HiggsBounds blocks
* `SPheno_DE.spc`: the same SPC with
  * `Ah2/Ah3 → φφ` added (PDG 9000007, invisible) and BRs rescaled
  * `Block DEINPUT`: C5, Λ5, c_s², κ, Z_a, ξ
  * `Block DEWIDTHS`: Γ(φφ) and Z^A_{k,a⁰}
  * `Block THEORYCHECKS`: unitarity and bounded-from-below on the effective couplings,
    plus EFT validity k = m/(2c_s) < Λ5

`points/out/summary.csv` has one row per point.

### Input parameters (per point, `points/benchmarks.json`)

| Group | Keys |
|---|---|
| 2HDM+a (effective, physical basis) | `tanb, cba, mh, mH, mA, mHc, ma, sintheta, lam3, lamP1, lamP2, lama` |
| DM | `mchi, ychi` (L ⊃ i y_χ a⁰ χ̄γ₅χ) |
| DE | `C5, Lambda5` [GeV], `cs2, kappa, Za` |

## Validation done

* SARAH runs without warnings. SPheno reproduces the physical-basis inputs: M_a, M_A, M_H,
  M_H± to < 10⁻⁵, and |Z^A_{3,a⁰}| = sin θ.
* Γ(a → χχ̄) from SPheno matches (y_χ cos θ)² m_a β_χ / 8π (10.66 vs 10.67 GeV for
  y_χ = 1, P1).
* The UFO (`~/HEP/SARAH-4.15.5/Output/THDMaII/EWSB/UFO`) contains a/A → t t̄, b b̄, χχ̄,
  A → a h, h → a a, H → a Z, A → h Z, H± → a W±, H± → t b, g t t̄. The couplings have the
  expected structure: a t t̄ ∝ Y_u Z^A_{k2}, a χχ̄ ∝ y_χ Z^A_{k3}. `MakeUFO[]` excludes
  four-scalar vertices by default.
* Benchmarks (tanβ = 1, sin θ = 0.35, g_t ≈ g_χ ≈ 0.25, C5/Λ5 = 10⁻⁴ GeV⁻¹): see
  `points/out/summary.csv` and the slides. All pass unitarity and bounded-from-below.

## Conventions and caveats

* Potential: arXiv:2212.14788 eqs. (1) and (5), with the trilinear named `BP` (b_P).
  SARAH uses `M12 = −m12²`.
* `Ah` = {G⁰, Ah2 (lighter, PDG 36), Ah3 (heavier, PDG 46)}. The a⁰ admixture is the third
  column of `PSEUDOSCALARMIX`.
* SPheno's loop-corrected masses differ slightly from the tree-level physical inputs.
* The (c_s, κ) factor is valid for φ as a final state. MadGraph cannot reproduce the φ
  kinematics (|p| = m/2c_s), so for tt̄ use only the total width from `SPheno_DE.spc`.
* Off shell, Γ(s) ∝ s^{3/2}. With broad resonances, a fixed width misdescribes the lineshape.
* φ carries no electroweak charge, so it does not contribute to S, T, U at one loop.
* SPheno is generated with `MakeSPheno[IncludeLoopDecays -> False]`. SARAH's one-loop-decay
  code is inconsistent for a one-generation Dirac fermion, so decays are tree level (plus the
  usual effective h → gg, γγ).
* SPheno runs with tree-level masses (flag 55 = 0) so that the spectrum equals the inputs.
  Set it to 1 in `cli/run_points.py` for loop-corrected masses.
