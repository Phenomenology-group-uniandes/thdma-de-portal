ParameterDefinitions = {

{g1,      {Description -> "Hypercharge-Coupling"}},
{g2,      {Description -> "Left-Coupling"}},
{g3,      {Description -> "Strong-Coupling"}},
{AlphaS,  {Description -> "Alpha Strong"}},
{e,       {Description -> "electric charge"}},
{Gf,      {Description -> "Fermi's constant"}},
{aEWinv,  {Description -> "inverse weak coupling constant at mZ"}},

{Yu, {Description -> "Up-Yukawa-Coupling",
      DependenceNum -> Sqrt[2]/v2*{{Mass[Fu,1],0,0},{0,Mass[Fu,2],0},{0,0,Mass[Fu,3]}}}},
{Yd, {Description -> "Down-Yukawa-Coupling",
      DependenceNum -> Sqrt[2]/v1*{{Mass[Fd,1],0,0},{0,Mass[Fd,2],0},{0,0,Mass[Fd,3]}}}},
{Ye, {Description -> "Lepton-Yukawa-Coupling",
      DependenceNum -> Sqrt[2]/v1*{{Mass[Fe,1],0,0},{0,Mass[Fe,2],0},{0,0,Mass[Fe,3]}}}},

(* 2HDM potential, arXiv:2212.14788 conventions *)
{Lambda1, {LaTeX -> "\\lambda_1", OutputName -> Lam1, LesHouches -> {HMIX,31}}},
{Lambda2, {LaTeX -> "\\lambda_2", OutputName -> Lam2, LesHouches -> {HMIX,32}}},
{Lambda3, {LaTeX -> "\\lambda_3", OutputName -> Lam3, LesHouches -> {HMIX,33}}},
{Lambda4, {LaTeX -> "\\lambda_4", OutputName -> Lam4, LesHouches -> {HMIX,34}}},
{Lambda5, {LaTeX -> "\\lambda_5", OutputName -> Lam5, LesHouches -> {HMIX,35}}},
{M112,    {LaTeX -> "m^2_{11}", OutputName -> M112, LesHouches -> {HMIX,20}}},
{M222,    {LaTeX -> "m^2_{22}", OutputName -> M222, LesHouches -> {HMIX,21}}},
{M12,     {LaTeX -> "M_{12}",   OutputName -> M12,  LesHouches -> {HMIX,22},
           Description -> "equals -m12^2"}},

(* pseudoscalar singlet sector (canonically normalised, Z_a absorbed) *)
{MP2,      {LaTeX -> "m^2_{a^0}",    OutputName -> MP2,  LesHouches -> {AMIX,1}}},
{BP,       {LaTeX -> "b_P",          OutputName -> BP,   LesHouches -> {AMIX,2}}},
{LambdaP1, {LaTeX -> "\\lambda_{P1}", OutputName -> LamP1, LesHouches -> {AMIX,3}}},
{LambdaP2, {LaTeX -> "\\lambda_{P2}", OutputName -> LamP2, LesHouches -> {AMIX,4}}},
{LambdaA,  {LaTeX -> "\\lambda_a",    OutputName -> LamA, LesHouches -> {AMIX,5}}},

(* Dirac dark matter *)
{MChi, {LaTeX -> "M_\\chi", OutputName -> MChi, LesHouches -> {DMIX,1}}},
{Ychi, {LaTeX -> "y_\\chi", OutputName -> Ychi, LesHouches -> {DMIX,2}}},

{v1,  {Description -> "Down-VEV", LaTeX -> "v_1"}},
{v2,  {Description -> "Up-VEV",   LaTeX -> "v_2"}},
{v,   {Description -> "EW-VEV"}},

{\[Beta],  {Description -> "Pseudo Scalar mixing angle"}},
{TanBeta,  {Description -> "Tan Beta"}},
{\[Alpha], {Description -> "Scalar mixing angle"}},

{ZH, {Description -> "Scalar-Mixing-Matrix"}},
{ZA, {Description -> "Pseudo-Scalar-Mixing-Matrix",
      Dependence -> None, DependenceOptional -> None, DependenceNum -> None,
      LesHouches -> PSEUDOSCALARMIX}},
{ZP, {Description -> "Charged-Mixing-Matrix"}},

{ThetaW, {Description -> "Weinberg-Angle"}},
{ZZ, {Description -> "Photon-Z Mixing Matrix"}},
{ZW, {Description -> "W Mixing Matrix"}},

{Vu, {Description -> "Left-Up-Mixing-Matrix"}},
{Vd, {Description -> "Left-Down-Mixing-Matrix"}},
{Uu, {Description -> "Right-Up-Mixing-Matrix"}},
{Ud, {Description -> "Right-Down-Mixing-Matrix"}},
{Ve, {Description -> "Left-Lepton-Mixing-Matrix"}},
{Ue, {Description -> "Right-Lepton-Mixing-Matrix"}},
{VX, {Description -> "Left-DM-Mixing (1x1 phase)",  LaTeX -> "V^\\chi", OutputName -> VX, LesHouches -> VXMIX}},
{UX, {Description -> "Right-DM-Mixing (1x1 phase)", LaTeX -> "U^\\chi", OutputName -> UX, LesHouches -> UXMIX}}

};
