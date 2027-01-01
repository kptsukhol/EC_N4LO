#!/bin/bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
prev="$s/../vvr_integration"
out="$s/../../../../results/lean/n4lo_x31/vvr_color_integration"
archive=$(realpath "${1:?pass the arXiv 1910.07522 source archive}")
echo "422b4142a1dd25426046b841e01cc6fbcf1dc7c9101bb3c217282e064a90d27a  $archive" | sha256sum --check
if [[ -n ${2:-} ]]; then hv=$(realpath "$2"); fi
work=$(mktemp -d)
echo "VVR scratch $work"
cd "$work"
tar xf "$archive" anc/1to3
python3 -IB "$prev/mzv.py" mzv.json relations.json
run_stage() {
    /home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$1.wls"
}
export FAMILY COLOR
for FAMILY in PA NA NB PE; do
    if [[ $FAMILY == PE ]]; then
        run_stage "$prev/pe"
    else
        run_stage "$prev/canonical"
    fi
    run_stage "$prev/boundary"
    run_stage "$prev/endpoint"
done
if [[ -n ${hv:-} ]]; then
    ln -s "$hv"/{alpha,gamma}{1,2,3}.m .
    sha256sum --check "$s/hv.sha256"
    python3 -IB "$s/../vvstar/export.py" garland.wl
    for stage in hv helicity fixed; do run_stage "$s/$stage"; done
fi
for COLOR in FFf FAf S FAA FFA; do
    bash "$s/integrate.sh" "$out/../vvr_color/$COLOR" | tee "$COLOR.log"
    int=$(head -n1 "$COLOR.log")
    cd "${int#VVR scratch }"
    cmp series.wl "$out/$COLOR/series.wl"
    if [[ -n ${hv:-} ]]; then run_stage "$s/compare"; fi
    cd "$work"
done
