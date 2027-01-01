#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
s=$PWD/scripts/lean/n4lo_x40/six/m6/ternary
r=$PWD/results/lean/n4lo_x40/six/m6/ternary
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
kernel=/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel
w=$(realpath "$1")
test -s "$w/../source.json"
mkdir "$w"
cd "$w"
"$py" -B "$s/prepare.py" "$w"
"$kernel" -noprompt -script "$s/nested.wls"
"$kernel" -noprompt -script "$s/project.wls"
"$py" -B "$s/reduce.py" "$w"
"$kernel" -noprompt -script "$s/assemble.wls"
cmp nested.json "$r/nested.json"
cmp coefficients.json "$r/scalar.json"
cmp conditional.json "$r/conditional.json"
"$py" -B "$s/sample.py" "$w"
