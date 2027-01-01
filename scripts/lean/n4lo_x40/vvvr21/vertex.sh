#!/usr/bin/env bash
set -eu
d=$(cd "$(dirname "$0")" && pwd)
cd "$X31VVR"
export FAMILY=V
WolframKernel -noprompt -script "$d/vertex.wls" >V.prepare.log 2>&1
bash "$d/boundary.sh" V
WolframKernel -noprompt -script "$d/reduce.wls" >V.reduce.log 2>&1
WolframKernel -noprompt -script "$d/evaluate.wls" >V.evaluate.log 2>&1
