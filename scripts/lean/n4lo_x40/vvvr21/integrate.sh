#!/usr/bin/env bash
set -euo pipefail
d=$(cd "$(dirname "$0")" && pwd)
cd "$X31VVR"
for f in "$@";do
  export FAMILY=$f
  if [[ $f == PA ]]; then
     timeout -k 30 300 WolframKernel -noprompt -script "$d/merge.wls" > merge.log 2>&1
  fi
  if [[ $f == PE || $f == V ]];then
    timeout -k 30 600 WolframKernel -noprompt -script "$d/reduce.wls" > "$f.reduce.log" 2>&1
  fi
  if [[ $f != V ]];then
    timeout -k 30 1800 WolframKernel -noprompt -script "$d/fast.wls" > "$f.fast.log" 2>&1
    if [[ $f == PE ]];then cmp PE.fast PE.series;fi
    cp "$f.fast" "$f.series"
  fi
  timeout -k 30 1800 WolframKernel -noprompt -script "$d/evaluate.wls" > "$f.evaluate.log" 2>&1
done
