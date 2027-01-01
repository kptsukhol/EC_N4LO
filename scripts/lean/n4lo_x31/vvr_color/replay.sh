#!/usr/bin/env bash
# Usage: bash replay.sh cf3_scratch new_scratch [fs|gl|all]
set -eu
d=$(cd "$(dirname "$0")" && pwd)
v=$(cd "$1" && pwd)
mkdir -p "$2"
w=$(cd "$2" && pwd)
mode=${3:-all}
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export X31VVR="$w" BASE="$v"
export FERMATPATH=${FERMATPATH:-$HOME/programs/fermat/ferl64/fer64}
export PATH=$HOME/programs/kira-3.1/bin:$HOME/programs/form/bin:$HOME/programs/WolframEngine/15.0/Executables:$PATH
run_vvr_color_kira() {
  (cd "$1" && timeout -k 30 1800 kira --parallel=2 jobs.yaml >job.log 2>&1)
}
prepare_vvr_color() {
  name=$1
  shift
  python3 -B "$d/map.py" "$w/$name" "$@" -- "${cache[@]}"
  run_vvr_color_kira "$w/$name"
  cache+=("$w/$name")
  python3 -B "$d/../vvr/close.py" "$w/${name}close" "${cache[@]}"
  if test -s "$w/${name}close/jobs.yaml"; then
      run_vvr_color_kira "$w/${name}close"
      cache+=("$w/${name}close")
  fi
  python3 -B "$d/../vvr/close.py" "$w/${name}check" "${cache[@]}"
  test ! -s "$w/${name}check/jobs.yaml"
}
project_vvr_color() {
  export SRC=$1 COLORS=$2 TABLES=$3
  WolframKernel -noprompt -script "$d/project.wls"
  WolframKernel -noprompt -script "$d/ward.wls"
}
cache=("$v/fixed" "$v/close1" "$v/basis")
python3 -B "$d/ward.py" "$w/ward.json"
if test "$mode" = fs || test "$mode" = all; then
    for s in f s; do
      python3 -B "$d/graphs.py" "$w/$s.json" "$s"
      python3 -B "$d/graphs.py" "$w/${s}w.json" "$s" ward
    done
    prepare_vvr_color fs "$w"/{f,s,fw,sw}.json
    project_vvr_color fs 'FFf FAf S' 'fs fsclose'
else
    cache+=("$w/fs" "$w/fsclose")
fi
if test "$mode" = gl || test "$mode" = all; then
    python3 -B "$d/gluons.py" "$w/gw.json" "$v/source.json" ward
    python3 -B "$d/gluons.py" "$w/g.json" "$v/source.json"
    WolframKernel -noprompt -script "$d/color.wls"
    mkdir "$w/swap"
    cp -r "$v/basis/config" "$w/swap/"
    sed -e '/\[na/d' -e '/\[nb/d' "$v/basis/jobs.yaml" >"$w/swap/jobs.yaml"
    echo 'pa[1,2,0,0,1,1,1,0,0]' >"$w/swap/pa.txt"
    run_vvr_color_kira "$w/swap"
    prepare_vvr_color gl "$w"/{g,gw}.json
    export SRC='fs gl' TABLES='fs fsclose gl glclose' COLORS='FFf FAf S FFA FAA'
    WolframKernel -noprompt -script "$d/fixed_ward.wls"
    project_vvr_color gl 'FFA FAA' 'fs fsclose gl glclose'
    WolframKernel -noprompt -script "$d/probe.wls"
fi
