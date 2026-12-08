#!/usr/bin/env wolframscript
(* Run SARAH on a 2HDM+a model (THDMaII by default, or $MODEL / --model=THDMaI) and produce the SPheno (and UFO/LaTeX) output.
   Usage: wolframscript -file scripts/compile_sarah.wls [SARAH_DIR] [--model=THDMaI] [--ufo] [--tex] [--chep] [--no-spheno]
   SARAH_DIR defaults to $SARAH_DIR or ~/HEP/SARAH-4.15.5 *)

args = Select[Rest[$ScriptCommandLine], !StringStartsQ[#, "--"] &];
sarahDir = Which[
  Length[args] > 0, First[args],
  Environment["SARAH_DIR"] =!= $Failed, Environment["SARAH_DIR"],
  True, FileNameJoin[{$HomeDirectory, "HEP", "SARAH-4.15.5"}]];

model = Which[
  AnyTrue[$ScriptCommandLine, StringStartsQ[#, "--model="] &],
    StringDrop[SelectFirst[$ScriptCommandLine, StringStartsQ[#, "--model="] &], 8],
  Environment["MODEL"] =!= $Failed, Environment["MODEL"],
  True, "THDMaII"];

SetDirectory[sarahDir];
<< "SARAH.m";
Start[model];

(* one-loop decays are skipped: their code is inconsistent for the one-generation Fchi *)
If[!MemberQ[$ScriptCommandLine, "--no-spheno"], MakeSPheno[IncludeLoopDecays -> False]];
If[MemberQ[$ScriptCommandLine, "--ufo"], MakeUFO[]];
If[MemberQ[$ScriptCommandLine, "--tex"], MakeTeX[]];
(* CalcHEP/micrOMEGAs model files (read the SPheno spectrum via SLHA) *)
If[MemberQ[$ScriptCommandLine, "--chep"], MakeCHep[]];
Print["SARAH finished. Output in ", FileNameJoin[{sarahDir, "Output", model, "EWSB"}]];
