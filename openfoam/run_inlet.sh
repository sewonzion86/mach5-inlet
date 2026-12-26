#!/bin/bash
set -e
source "${FOAM_BASHRC:-/usr/share/openfoam/etc/bashrc}" > /dev/null 2>&1 || true
cd "$(dirname "$(readlink -f "$0")")"
NP=${NP:-2}
N=${1:-base}; ANGLES=${2:-7.6,7,9.4}; ZETA=${3:-0}; T=${4:-0.008}
python3 make_case.py "$N" "$ANGLES" "$ZETA" "$T"
( cd "runs/$N"
  blockMesh > log.blockMesh 2>&1
  checkMesh > log.checkMesh 2>&1 )
python3 start_field.py "runs/$N"
cd "runs/$N"
printf 'FoamFile{version 2.0;format ascii;class dictionary;object decomposeParDict;}\nnumberOfSubdomains %s;\nmethod simple;\nsimpleCoeffs { n ( %s 1 1 ); delta 0.001; }\n' "$NP" "$NP" > system/decomposeParDict
decomposePar > log.decomposePar 2>&1
mpirun --allow-run-as-root -np "$NP" rhoCentralFoam -parallel > log.rhoCentralFoam 2>&1
reconstructPar > log.reconstructPar 2>&1
cd ../..
python3 results.py "$N"
