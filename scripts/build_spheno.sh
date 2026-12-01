#!/usr/bin/env bash
# Copy the SARAH output for a 2HDM+a model into SPheno and compile it.
# Usage: [MODEL=THDMaI] scripts/build_spheno.sh [SARAH_DIR] [SPHENO_DIR]   (MODEL defaults to THDMaII)
set -euo pipefail

SARAH_DIR=${1:-${SARAH_DIR:-$HOME/HEP/SARAH-4.15.5}}
SPHENO_DIR=${2:-${SPHENO_DIR:-$HOME/HEP/SPheno-4.0.4}}
MODEL=${MODEL:-THDMaII}
F90=gfortran   # SPheno only accepts the literal name; put the desired gfortran first in PATH

src="$SARAH_DIR/Output/$MODEL/EWSB/SPheno"
[ -d "$src" ] || { echo "No SARAH SPheno output in $src; run scripts/compile_sarah.wls first" >&2; exit 1; }

rm -rf "$SPHENO_DIR/$MODEL"
mkdir -p "$SPHENO_DIR/$MODEL"
cp -r "$src"/. "$SPHENO_DIR/$MODEL/"
python3 "$(dirname "$0")/patch_spheno_1x1.py" "$SPHENO_DIR/$MODEL" "$MODEL"

cd "$SPHENO_DIR"
# SPheno's own library first (only once), then the model
[ -f lib/libSPheno.a ] || make F90="$F90" -j"$(nproc)"
make F90="$F90" Model="$MODEL"
echo "Built $SPHENO_DIR/bin/SPheno$MODEL"
