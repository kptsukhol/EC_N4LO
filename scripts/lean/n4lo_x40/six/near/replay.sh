#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
s=scripts/lean/n4lo_x40/six/near
r=results/lean/n4lo_x40/six/near
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
w=$1
mkdir "$w"
for step in source nested inclusive combine axis check; do
    "$py" -Bu "$s/$step.py" "$w"
done
script=$PWD/$s/central.wls
(cd "$w" && /home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$script")
"$py" -Bu "$s/check_central.py" "$w"
for table in maps status plan integrated axis central; do
    cmp "$w/$table.json" "$r/$table.json"
done
