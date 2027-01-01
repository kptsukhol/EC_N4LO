#!/usr/bin/env bash
# Reuse the x31 boundary construction. The new phase-space residues are
# Kronecker sums with an extra one-loop matrix.
set -eu
d=$(cd "$(dirname "$0")" && pwd)
base=$(cd "$d/../../n4lo_x31/vvr_integration" && pwd)
cd "$X31VVR"
sed -e "s|DirectoryName\[\\\$InputFileName\]|\"$base\"|g" \
    -e 's/(m+i id).(m+i id),{i,1,6}/MatrixPower[m+i id,4],{i,1,9}/' \
    "$base/boundary.wls" > boundary.wls
if [[ "$1" == regularity ]]; then
   sed '1d;/^c=Get/,$d' boundary.wls > definitions.wl
   timeout -k 30 420 WolframKernel -noprompt -script "$d/consistency.wls" > regularity.log 2>&1
   exit
fi
for f in "$@"; do
   FAMILY=$f timeout -k 30 420 WolframKernel -noprompt -script boundary.wls > "$f.bdry.log" 2>&1
done
