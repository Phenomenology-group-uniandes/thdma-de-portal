ParticleDefinitions[GaugeES] = {
  {H0,  {PDG -> {0}, Width -> 0, Mass -> Automatic, FeynArtsNr -> 1,
         LaTeX -> "H^0", OutputName -> "H0"}},
  {Hp,  {PDG -> {0}, Width -> 0, Mass -> Automatic, FeynArtsNr -> 2,
         LaTeX -> "H^+", OutputName -> "Hp"}},
  {a00, {PDG -> {0}, Width -> 0, Mass -> Automatic, FeynArtsNr -> 3,
         LaTeX -> "a^0", OutputName -> "a0"}},
  {Fx1, {PDG -> {0}, Width -> 0, Mass -> Automatic, FeynArtsNr -> 4,
         LaTeX -> "\\chi_L", OutputName -> "xL"}},
  {Fx2, {PDG -> {0}, Width -> 0, Mass -> Automatic, FeynArtsNr -> 5,
         LaTeX -> "\\chi_R", OutputName -> "xR"}},

  {VB,  {Description -> "B-Boson"}},
  {VG,  {Description -> "Gluon"}},
  {VWB, {Description -> "W-Bosons"}},
  {gB,  {Description -> "B-Boson Ghost"}},
  {gG,  {Description -> "Gluon Ghost"}},
  {gWB, {Description -> "W-Boson Ghost"}}
};

ParticleDefinitions[EWSB] = {
  {hh,  {Description -> "Higgs"}},
  (* Ah[2] is the lighter, Ah[3] the heavier physical CP-odd state *)
  {Ah,  {Description -> "Pseudo-Scalar Higgs",
         PDG -> {0, 36, 46},
         PDG.IX -> {0, 101000002, 101000003},
         Mass -> {0, Automatic, Automatic},
         FeynArtsNr -> 2,
         LaTeX -> "A^0",
         OutputName -> "Ah"}},
  {Hm,  {Description -> "Charged Higgs"}},

  {VP,   {Description -> "Photon"}},
  {VZ,   {Description -> "Z-Boson"}},
  {VG,   {Description -> "Gluon"}},
  {VWm,  {Description -> "W-Boson", Goldstone -> Hm[{1}]}},
  {gP,   {Description -> "Photon Ghost"}},
  {gWm,  {Description -> "Negative W-Boson Ghost"}},
  {gWmC, {Description -> "Positive W-Boson Ghost"}},
  {gZ,   {Description -> "Z-Boson Ghost"}},
  {gG,   {Description -> "Gluon Ghost"}},

  {Fd,  {Description -> "Down-Quarks"}},
  {Fu,  {Description -> "Up-Quarks"}},
  {Fe,  {Description -> "Leptons"}},
  {Fv,  {Description -> "Neutrinos"}},
  {Fchi, {Description -> "Dirac Dark Matter",
          PDG -> {52},
          PDG.IX -> {800000001},
          ElectricCharge -> 0,
          Width -> 0,
          Mass -> Automatic,
          FeynArtsNr -> 10,
          LaTeX -> "\\chi",
          OutputName -> "chi"}}
};

WeylFermionAndIndermediate = {
  {H, {PDG -> {0}, Width -> 0, Mass -> Automatic, LaTeX -> "H", OutputName -> ""}},

  {H10, {LaTeX -> "H_1^0"}},
  {H20, {LaTeX -> "H_2^0"}},
  {H1p, {LaTeX -> "H_1^+"}},
  {H2p, {LaTeX -> "H_2^+"}},
  {a0,  {LaTeX -> "a^0"}},

  {sigma1, {LaTeX -> "\\sigma_1"}},
  {sigma2, {LaTeX -> "\\sigma_2"}},
  {phi1,   {LaTeX -> "\\phi_1"}},
  {phi2,   {LaTeX -> "\\phi_2"}},

  {dR,  {LaTeX -> "d_R"}},
  {eR,  {LaTeX -> "e_R"}},
  {lep, {LaTeX -> "l"}},
  {uR,  {LaTeX -> "u_R"}},
  {q,   {LaTeX -> "q"}},
  {eL,  {LaTeX -> "e_L"}},
  {dL,  {LaTeX -> "d_L"}},
  {uL,  {LaTeX -> "u_L"}},
  {vL,  {LaTeX -> "\\nu_L"}},
  {xL,  {LaTeX -> "\\chi_L"}},
  {xR,  {LaTeX -> "\\chi_R"}},
  {xL0, {LaTeX -> "\\chi_L^0"}},
  {xR0, {LaTeX -> "\\chi_R^0"}},

  {DR, {LaTeX -> "D_R"}},
  {ER, {LaTeX -> "E_R"}},
  {UR, {LaTeX -> "U_R"}},
  {EL, {LaTeX -> "E_L"}},
  {DL, {LaTeX -> "D_L"}},
  {UL, {LaTeX -> "U_L"}},
  {XL, {LaTeX -> "X_L"}},
  {XR, {LaTeX -> "X_R"}}
};
