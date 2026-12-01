Off[General::spell]

Model`Name = "THDMaI";
Model`NameLaTeX = "Type-I Two-Higgs-Doublet Model plus pseudoscalar singlet and Dirac DM (2HDM+a)";
Model`Authors = "C. Rodriguez (based on THDM-II by F. Staub; type-I Yukawas: all fermions couple to H2)";
Model`Date = "2026-10-21";

(* Option A of the 2HDM+a+DE project:
   - the dark-energy scalar phi is NOT part of this model;
   - all a0 parameters are the canonically normalised (Z_a-absorbed) ones;
   - Gamma(a,A -> phi phi) is added analytically in post-processing (python/).
   Potential conventions follow arXiv:2212.14788, eqs. (1) and (5),
   with the trilinear portal named BP (b_P of arXiv:1701.07427). *)

(*-------------------------------------------*)
(*   Particle Content                        *)
(*-------------------------------------------*)

(* Z2 under which only the DM fermion is odd *)
Global[[1]] = {Z[2], Z2};

Gauge[[1]] = {B,   U[1], hypercharge, g1, False,  1};
Gauge[[2]] = {WB, SU[2], left,        g2, True,   1};
Gauge[[3]] = {G,  SU[3], color,       g3, False,  1};

FermionFields[[1]] = {q,  3, {uL, dL},   1/6, 2,  3,  1};
FermionFields[[2]] = {l,  3, {vL, eL},  -1/2, 2,  1,  1};
FermionFields[[3]] = {d,  3, conj[dR],   1/3, 1, -3,  1};
FermionFields[[4]] = {u,  3, conj[uR],  -2/3, 1, -3,  1};
FermionFields[[5]] = {e,  3, conj[eR],     1, 1,  1,  1};
FermionFields[[6]] = {xL, 1, xL0,          0, 1,  1, -1};   (* Dirac DM, left  *)
FermionFields[[7]] = {xR, 1, conj[xR0],    0, 1,  1, -1};   (* Dirac DM, right *)

ScalarFields[[1]] = {H1, 1, {H1p, H10}, 1/2, 2, 1, 1};
ScalarFields[[2]] = {H2, 1, {H2p, H20}, 1/2, 2, 1, 1};
ScalarFields[[3]] = {a0, 1, a00,          0, 1, 1, 1};      (* CP-odd singlet mediator *)

RealScalars = {a0};

(*----------------------------------------------*)
(*   DEFINITION                                 *)
(*----------------------------------------------*)

NameOfStates = {GaugeES, EWSB};

DEFINITION[GaugeES][Additional] = {
	{LagHC,   {AddHC -> True}},
	{LagNoHC, {AddHC -> False}}
};

(* V = m11^2|H1|^2 + m22^2|H2|^2 - m12^2 (H1^+H2 + h.c.) + l1/2|H1|^4 + l2/2|H2|^4
       + l3|H1|^2|H2|^2 + l4|H1^+H2|^2 + l5/2[(H1^+H2)^2 + h.c.]
       + 1/2 mP^2 a0^2 + la/4 a0^4 + a0^2 (lP1|H1|^2 + lP2|H2|^2)
       + (i bP a0 H1^+H2 + h.c.)
   with M12 = -m12^2.  L_chi = -MChi chibar chi + i Ychi a0 chibar g5 chi. *)

LagNoHC = -( M112 conj[H1].H1 + M222 conj[H2].H2
           + Lambda1/2 conj[H1].H1.conj[H1].H1 + Lambda2/2 conj[H2].H2.conj[H2].H2
           + Lambda3 conj[H1].H1.conj[H2].H2 + Lambda4 conj[H1].H2.conj[H2].H1
           + MP2/2 a0.a0 + LambdaA/4 a0.a0.a0.a0
           + LambdaP1 a0.a0.conj[H1].H1 + LambdaP2 a0.a0.conj[H2].H2 );

LagHC = -( M12 conj[H1].H2 + Lambda5/2 conj[H1].H2.conj[H1].H2
         + \[ImaginaryI] BP a0.conj[H1].H2
         + Yd conj[H2].d.q + Ye conj[H2].e.l - Yu H2.u.q
         + MChi xL.xR + \[ImaginaryI] Ychi a0.xL.xR );

DEFINITION[EWSB][GaugeSector] = {
  {{VB, VWB[3]}, {VP, VZ}, ZZ},
  {{VWB[1], VWB[2]}, {VWm, conj[VWm]}, ZW}
};

DEFINITION[EWSB][VEVs] = {
  {H10, {v1, 1/Sqrt[2]}, {sigma1, \[ImaginaryI]/Sqrt[2]}, {phi1, 1/Sqrt[2]}},
  {H20, {v2, 1/Sqrt[2]}, {sigma2, \[ImaginaryI]/Sqrt[2]}, {phi2, 1/Sqrt[2]}}
};

(* Ah = {G0, lighter CP-odd, heavier CP-odd} ordered by mass *)
DEFINITION[EWSB][MatterSector] = {
  {{phi1, phi2}, {hh, ZH}},
  {{sigma1, sigma2, a00}, {Ah, ZA}},
  {{conj[H1p], conj[H2p]}, {Hm, ZP}},
  {{{dL}, {conj[dR]}}, {{DL, Vd}, {DR, Ud}}},
  {{{uL}, {conj[uR]}}, {{UL, Vu}, {UR, Uu}}},
  {{{eL}, {conj[eR]}}, {{EL, Ve}, {ER, Ue}}},
  {{{xL0}, {conj[xR0]}}, {{XL, VX}, {XR, UX}}}
};

DEFINITION[EWSB][DiracSpinors] = {
  Fd   -> {DL, conj[DR]},
  Fe   -> {EL, conj[ER]},
  Fu   -> {UL, conj[UR]},
  Fv   -> {vL, 0},
  Fchi -> {XL, conj[XR]}
};

DEFINITION[EWSB][GaugeES] = {
  Fd1 -> {FdL, 0},
  Fd2 -> {0, FdR},
  Fu1 -> {Fu1, 0},
  Fu2 -> {0, Fu2},
  Fe1 -> {Fe1, 0},
  Fe2 -> {0, Fe2},
  Fx1 -> {xL0, 0},
  Fx2 -> {0, xR0}
};
