#!/bin/bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
out="$s/../../../../results/lean/n4lo_x31/vvstar"
work=$(mktemp -d)
echo "VV*R scratch $work"
cd "$work"
kernel=/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel
python3 -IB "$s/export.py" garland.wl
python3 -IB "$s/relations.py" relations.json
"$kernel" -noprompt -script "$s/source.wls"
for color in FFF FFA FAA Zbox; do
  COLOR=$color "$kernel" -noprompt -script "$s/reduce.wls"
done
for stage in evaluate constants quadrature; do
  "$kernel" -noprompt -script "$s/$stage.wls"
done
sed -i 's/ *$//' red.wl
cmp red.wl "$out/series.wl"
