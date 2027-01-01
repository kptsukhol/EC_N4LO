#!/bin/bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
out="$s/../../../../results/lean/n4lo_x31/vvr_integration"
rows="$out/../vvr"
archive=$(realpath "${1:?pass the arXiv 1910.07522 source archive}")
echo "422b4142a1dd25426046b841e01cc6fbcf1dc7c9101bb3c217282e064a90d27a  $archive" | sha256sum --check
work=$(mktemp -d)
echo "VVR scratch $work"
cd "$work"
tar xf "$archive" anc/1to3
python3 -IB "$s/mzv.py" mzv.json relations.json
run_wolfram_stage() {
    /home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$s/$1.wls"
}
mkdir control
export FAMILY ROW FAMILIES
for FAMILY in PA NA NB PE; do
    if [[ $FAMILY == PE ]]; then
        run_wolfram_stage pe
        ROW="$rows/pe_extra.wl"
    else
        run_wolfram_stage canonical
        ROW="${FAMILY,,}_total.wl"
        gzip -dc "$rows/$ROW.gz" > "$ROW"
    fi
    run_wolfram_stage boundary
    run_wolfram_stage endpoint
    run_wolfram_stage project
done
run_wolfram_stage share
for FAMILY in PA NA NB PE; do
    run_wolfram_stage reduce
    run_wolfram_stage evaluate
done
FAMILIES=PA,NA,NB,PE
run_wolfram_stage sum
sed -i 's/ *$//' series.wl
cmp series.wl "$out/series.wl"
cp {PA,NA,NB}.{bc,c,m} relations.json control
cd control
ln -s ../anc .
ROW="$s/control.wl"
for FAMILY in PA NA NB; do
    run_wolfram_stage project
    run_wolfram_stage reduce
    run_wolfram_stage evaluate
done
FAMILIES=PA,NA,NB
run_wolfram_stage sum
run_wolfram_stage control
