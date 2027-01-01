#!/usr/bin/env bash
set -euo pipefail
d=$(cd "$(dirname "$0")" && pwd)
x=$(cd "$d/../../n4lo_x31" && pwd)
out=$(cd "$d/../../../../results/lean/n4lo_x40/vvvr21" && pwd)
mkdir -p "$1"
export X31VVR=$(cd "$1" && pwd)
cd "$X31VVR"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PATH=$HOME/programs/form/bin:$HOME/programs/WolframEngine/15.0/Executables:$PATH
python3 -IB "$x/vvstar/export.py" garland.wl
python3 -IB "$x/vvr_integration/mzv.py" mzv.json relations.json
python3 -IB "$x/vvr/source.py" original.json
python3 -IB "$d/source21.py" original.json .
python3 -IB "$d/traces.py" source.json
gzip -dc "$out/source.json.gz"|cmp - source.json
WolframKernel -noprompt -script "$d/garland.wls"
bash "$d/vertex.sh"
FAMILIES=V WolframKernel -noprompt -script "$d/constants.wls"
for name in vertex one;do
 sed 's/ *$//' "$name.wl"|cmp - "$out/$name.wl"
done
