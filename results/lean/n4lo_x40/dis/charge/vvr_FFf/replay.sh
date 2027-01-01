#!/bin/bash
# Reintegrate the stored charge rows. Optional argument is the local
# arXiv:1910.07522 v1 source tarball instead of the existing master cache.
set -euo pipefail
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 KMP_STACKSIZE=2M MALLOC_ARENA_MAX=2
[[ ${GUARDED:-} ]] || exec env GUARDED=1 taskset -c "${CPU:-$(awk '/Cpus_allowed_list/ {split($2, a, /[-,]/); print a[1]}' /proc/self/status)}" prlimit --as=4100000000 timeout -k 5s 360s bash "$0" "$@"
test "$(awk '/MemAvailable/{print $2}' /proc/meminfo)" -gt 20971520
src=${EC_HOME:-$HOME/EC_N4LO}/scripts/lean/n4lo_x31
master=${EC_COLOR:-/tmp/x31-vvrcolor}
rows=$(cd "$(dirname "$0")" && pwd)
work=$(mktemp -d "$PWD/replay.XXXXXXXX")
echo "Work $work"
if [[ $# -eq 1 ]]; then
    archive=$(realpath "$1")
    echo "422b4142a1dd25426046b841e01cc6fbcf1dc7c9101bb3c217282e064a90d27a  $archive" | sha256sum --check
    cd "$work"
    tar xf "$archive" anc/1to3
    prev="$src/vvr_integration"
    python3 -IB "$prev/mzv.py" mzv.json relations.json
    export FAMILY
    for FAMILY in PA NA NB PE; do
        first=canonical
        if [[ $FAMILY == PE ]]; then first=pe; fi
        for stage in "$first" boundary endpoint; do
            "$HOME/programs/WolframEngine/15.0/Executables/WolframKernel" -noprompt -script "$prev/$stage.wls"
        done
    done
else
    cd "$work"
    ln -s "$master"/{anc,relations.json,PE.t,{PA,NA,NB,PE}.{m,c,bc}} .
fi
bash "$src/vvr_color_integration/integrate.sh" "$rows/FFf"
cmp int.*/series.wl "$rows/series.wl"
