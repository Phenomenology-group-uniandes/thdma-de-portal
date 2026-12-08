# micrOMEGAs test (first check)

micrOMEGAs 7.1.1 (Zenodo record 20547050; the download links on the official page were broken) in `~/HEP/micromegas_7.1.1`.

1. `make` in `~/HEP/micromegas_7.1.1`, then `./newProject THDMaI`.
2. CalcHEP model files from SARAH: `wolframscript -file scripts/compile_sarah.wls --model=THDMaI --chep --no-spheno`,
   copy `~/HEP/SARAH-4.15.5/Output/THDMaI/EWSB/CHep/*.mdl` to `~/HEP/micromegas_7.1.1/THDMaI/work/models/`.
3. Copy `main_test.c` to the project and build: `make main=main_test.c`.
4. Run `../main_test` in a directory that holds `SPheno.spc.THDMaI` (the SARAH model reads that name).

The chi chibar -> phi phi annihilation is NOT included (phi is not in the SARAH model).
