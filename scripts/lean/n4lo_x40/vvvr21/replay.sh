#!/usr/bin/env bash
# Shared x31 caches in argument order: abelian, colored, canonical, helicity.
set -euo pipefail
d=$(cd "$(dirname "$0")" && pwd)
x=$(cd "$d/../../n4lo_x31" && pwd)
mkdir -p "$1"
export X31VVR=$(cd "$1" && pwd)
export BASE=$(cd "$2" && pwd)
color=$(cd "$3" && pwd)
export CANONICAL=$(cd "$4" && pwd)
export HELICITY=$(cd "$5" && pwd)
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PATH=$HOME/programs/kira-3.1/bin:$HOME/programs/form/bin:$HOME/programs/WolframEngine/15.0/Executables:$PATH
export TABLES="$color/fs $color/fsclose $color/gl $color/glclose tensor tensorclose"
cd "$X31VVR"
ln -s "$BASE/anc" anc
ln -s "$CANONICAL/PE.t" .
python3 -IB "$x/vvstar/export.py" garland.wl
python3 -IB "$x/vvr_integration/mzv.py" mzv.json relations.json
bash "$d/ibp.sh" "$X31VVR" "$BASE" "$color"
python3 -IB "$d/traces.py" source.json
WolframKernel -noprompt -script "$d/garland.wls"
bash "$d/boundary.sh" regularity
WolframKernel -noprompt -script "$d/product.wls"
bash "$d/boundary.sh" PA NA NB PE
bash "$d/full.sh"
WolframKernel -noprompt -script "$d/check.wls"
bash "$d/integrate.sh" PE PA NA NB
FAMILIES="PA NA NB PE" WolframKernel -noprompt -script "$d/sum.wls"
WolframKernel -noprompt -script "$d/poles.wls"
out=$(cd "$d/../../../../results/lean/n4lo_x40/vvvr21" && pwd)
sed 's/ *$//' series.wl | cmp - "$out/series.wl"
WolframKernel -noprompt -script "$d/verify.wls"
