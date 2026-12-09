/* Minimal test: relic density and <sigma v> today for one SPheno spectrum
   (SPheno.spc.THDMaI in the current directory, read by the SARAH model). */
#include"../include/micromegas.h"
#include"../include/micromegas_aux.h"
#include"lib/pmodel.h"
#include<stdlib.h>

int main(int argc, char** argv)
{
  int err, i; char cdmName[10]; double Xf, Omega, sigmaV;
  double SpA[NZ], SpE[NZ], SpP[NZ];
  ForceUG = 0; VZdecay = 0; VWdecay = 0;
  if(getenv("NO_SLHA_WIDTH")) useSLHAwidth = 0;
  err = sortOddParticles(cdmName);
  if(err) { printf("ERROR sortOddParticles: %s\n", cdmName); return 1; }
  printf("DM %s  m=%.3f GeV  useSLHAwidth=%d  W(Ah2)=%.4e W(Ah3)=%.4e\n", CDM[1], McdmN[1], useSLHAwidth, pWidth("Ah2",NULL), pWidth("Ah3",NULL));
  Omega = darkOmega(&Xf, 1, 1E-4, &err);
  printf("Xf=%.3e Omega_h2=%.4e err=%d\n", Xf, Omega, err);
  if(Omega > 0) printChannels(Xf, 1E-3, 1E-4, 1, stdout);
  sigmaV = calcSpectrum(0, SpA, SpE, SpP, NULL, NULL, NULL, &err);
  printf("sigmav_today=%.4e cm3/s\n", sigmaV);
  for(i = 0; vSigmaCh && vSigmaCh[i].weight > 0; i++)
    if(vSigmaCh[i].weight > 1E-3)
      printf("  %.3f  %s %s -> %s %s\n", vSigmaCh[i].weight, vSigmaCh[i].prtcl[0],
             vSigmaCh[i].prtcl[1], vSigmaCh[i].prtcl[2], vSigmaCh[i].prtcl[3]);
  return 0;
}
