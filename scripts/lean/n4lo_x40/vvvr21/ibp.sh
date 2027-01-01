#!/usr/bin/env bash
set -euo pipefail
d=$(cd "$(dirname "$0")" && pwd)
x=$(cd "$d/../../n4lo_x31" && pwd)
w=$1; v=$2; c=$3
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PATH=$HOME/programs/kira-3.1/bin:$HOME/programs/form/bin:$PATH
export FERMATPATH=${FERMATPATH:-$HOME/programs/fermat/ferl64/fer64}
run_x40_kira() {
 (cd "$1" && timeout -k 30 1500 kira --parallel=2 jobs.yaml > job.log 2>&1)
}
cache=("$v"/{fixed,basis,close1} "$c"/{fs,fsclose,gl,glclose})
python3 -B "$d/source21.py" "$v/source.json" "$w"
python3 -B "$x/vvr_color/map.py" "$w/tensor" "$w/source.json" -- "${cache[@]}"
if test -s "$w/tensor/jobs.yaml"; then
 run_x40_kira "$w/tensor"
 cache+=("$w/tensor")
 python3 -B "$x/vvr/close.py" "$w/tensorclose" "${cache[@]}"
 if test -s "$w/tensorclose/jobs.yaml"; then
   run_x40_kira "$w/tensorclose"
   python3 -B "$x/vvr/close.py" "$w/last" "${cache[@]}" "$w/tensorclose"
   test ! -s "$w/last/jobs.yaml"
 fi
fi
