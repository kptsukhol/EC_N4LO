#!/bin/bash
set -eu
src=$(cd "$(dirname "$0")" && pwd)
lib=${EC_N4LO:-"$HOME/EC_N4LO"}/scripts/lean/n4lo_x31/vvstar
wk=${WOLFRAM_KERNEL:-"$HOME/programs/WolframEngine/15.0/Executables/WolframKernel"}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$1"
python3 -IB "$lib/export.py" garland.wl
"$wk" -noprompt -script "$src/source.wls"
for color in FFF FFA FAA Zbox; do
  COLOR=$color "$wk" -noprompt -script "$lib/reduce.wls"
done
python3 -IB "$lib/relations.py" relations.json
for stage in evaluate constants quadrature; do
  "$wk" -noprompt -script "$lib/$stage.wls"
done
sed -i 's/ *$//' red.wl
"$wk" -noprompt -script "$src/poles.wls"
cmp red.wl "$src/series.wl"
