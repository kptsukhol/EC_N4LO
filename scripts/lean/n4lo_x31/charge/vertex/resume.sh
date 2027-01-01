#!/bin/bash
# Run from an empty writable work directory with the source JSON as first argument.
set -euo pipefail
ulimit -c 0
lib=$(cd "$(dirname "$0")" && pwd)
src=${EC_HOME:-$HOME/EC_N4LO}/scripts/lean/n4lo_x40
export PYTHONPATH=$src/vvvr30:$src/dis:${PYTHONPATH:-}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
f=$(realpath "$1")
v=${2:-"$src/../n4lo_x31/charge/odd-vertex/q31.json"}
python3 -B "$lib/reduce.py" "$f" main --families $(seq -f 'v%03g' 2 21)
for t in 7 8 9; do python3 -B "$lib/repair.py" main/$t; done
python3 -B "$lib/reduce.py" "$f" test --workers 1 --families v001
python3 -B "$lib/reduce.py" "$f" polar --workers 2 --families v022 v023
python3 -B "$lib/integrate.py" "$f" test/7 main/{7,8,9} polar/{6,7} >integrated.json
python3 -B "$lib/verify.py" "$f" integrated.json
python3 -B "$lib/reflection.py" integrated.json
python3 -B "$lib/compare.py" integrated.json "$v" >vertex.json
