#!/bin/bash
set -euo pipefail
src=$(cd "$(dirname "$0")" && pwd)
export EC_HOME=${EC_HOME:-${EC_N4LO:-"$HOME/EC_N4LO"}}
export vv=$EC_HOME/scripts/lean/n4lo_x31/vvstar
wk=${WOLFRAM_KERNEL:-"$HOME/programs/WolframEngine/15.0/Executables/WolframKernel"}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p "$1"; cd "$1"
run(){ python3 -B "$src/guard.py" "$@"; }
wl(){ run "$wk" -noprompt -script "$1"; }
run python3 -B "$src/spin.py" .
run python3 -B "$src/matrix.py" .
run python3 -B "$vv/export.py" garland.wl
wl "$src/loop.wls"
wl "$src/poles.wls"
wl "$src/source.wls"
for color in FFF FFA FAA; do
 COLOR=$color wl "$vv/reduce.wls"
done
wl "$src/evaluate.wls"
run python3 -B "$src/data.py" .
wl "$src/final.wls"
cmp VVstarR.json "$src/VVstarR.json"
