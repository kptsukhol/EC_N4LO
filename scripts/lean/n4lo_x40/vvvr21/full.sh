#!/usr/bin/env bash
set -euo pipefail
d=$(cd "$(dirname "$0")" && pwd)
w=$X31VVR
cd "$w"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PATH=$HOME/programs/WolframEngine/15.0/Executables:$PATH
timeout -k 30 1800 WolframKernel -noprompt -script "$d/tensor.wls" >tensor.log 2>&1
for f in PE PA NA NB;do
  FAMILY=$f timeout -k 30 1800 WolframKernel -noprompt -script "$d/project.wls" >"$f.project.log" 2>&1
done
