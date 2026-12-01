OnlyLowEnergySPheno = True;

(* Lagrangian-basis inputs; the conversion from the physical basis
   (masses, cos(beta-alpha), sin(theta), ...) is done in python/thdma/physbasis.py *)
MINPAR = {{1,  Lambda1Input},
          {2,  Lambda2Input},
          {3,  Lambda3Input},
          {4,  Lambda4Input},
          {5,  Lambda5Input},
          {6,  LambdaP1Input},
          {7,  LambdaP2Input},
          {8,  LambdaAInput},
          {9,  M12Input},
          {10, TanBeta},
          {11, BPInput},
          {12, MP2Input},
          {13, MChiInput},
          {14, YchiInput}};

RealParameters = {TanBeta};

ParametersToSolveTadpoles = {M112, M222};

DEFINITION[MatchingConditions] = {
  {v1, vSM*Cos[ArcTan[TanBeta]]},
  {v2, vSM*Sin[ArcTan[TanBeta]]},
  {Ye, YeSM*vSM/v2},
  {Yd, YdSM*vSM/v2},
  {Yu, YuSM*vSM/v2},
  {g1, g1SM},
  {g2, g2SM},
  {g3, g3SM}
};

BoundaryLowScaleInput = {
  {Lambda1,  Lambda1Input},
  {Lambda2,  Lambda2Input},
  {Lambda3,  Lambda3Input},
  {Lambda4,  Lambda4Input},
  {Lambda5,  Lambda5Input},
  {LambdaP1, LambdaP1Input},
  {LambdaP2, LambdaP2Input},
  {LambdaA,  LambdaAInput},
  {M12,      M12Input},
  {BP,       BPInput},
  {MP2,      MP2Input},
  {MChi,     MChiInput},
  {Ychi,     YchiInput}
};

ListDecayParticles   = {Fu, Fe, Fd, hh, Ah, Hm};
ListDecayParticles3B = {{Fu, "Fu.f90"}, {Fe, "Fe.f90"}, {Fd, "Fd.f90"}};

AddTreeLevelUnitarityLimits = True;

DefaultInputValues = {Lambda1Input -> 0.258, Lambda2Input -> 0.258, Lambda3Input -> 3.0,
                      Lambda4Input -> -0.62, Lambda5Input -> -2.1,
                      LambdaP1Input -> 3.0, LambdaP2Input -> 3.0, LambdaAInput -> 3.0,
                      M12Input -> -360000, TanBeta -> 1, BPInput -> -100,
                      MP2Input -> 100000, MChiInput -> 100, YchiInput -> 1};

RenConditionsDecays = {
  {dCosTW, 1/2*Cos[ThetaW]*(PiVWm/(MVWm^2) - PiVZ/(mVZ^2))},
  {dSinTW, -dCosTW/Tan[ThetaW]},
  {dg2, 1/2*g2*(derPiVPheavy0 + PiVPlightMZ/MVZ^2 - (-(PiVWm/MVWm^2) + PiVZ/MVZ^2)/Tan[ThetaW]^2 + (2*PiVZVP*Tan[ThetaW])/MVZ^2)},
  {dg1, dg2*Tan[ThetaW] + g2*dSinTW/Cos[ThetaW] - dCosTW*g2*Tan[ThetaW]/Cos[ThetaW]}
};
