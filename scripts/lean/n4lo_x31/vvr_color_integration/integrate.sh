#!/bin/bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
prev="$s/../vvr_integration"
rows=$(realpath "${1:?directory containing Kira rows}")
work=$(mktemp -d "$PWD/int.XXXXXXXX")
echo "VVR scratch $work"
cd "$work"
ln -s ../{anc,relations.json,PE.t,{PA,NA,NB,PE}.{m,c,bc}} .
run_stage() {
    /home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$1.wls"
}
export FAMILY ROW
for FAMILY in PA NA NB PE; do
    if [[ $FAMILY == PE ]]; then
        ROW="$rows/pe_extra.wl"
    else
        ROW="$rows/${FAMILY,,}_total.wl"
        if [[ -f $ROW.gz ]]; then
            gzip -dc "$ROW.gz" > "$(basename "$ROW")"
            ROW="$PWD/$(basename "$ROW")"
        fi
    fi
    run_stage "$prev/project"
done
run_stage "$prev/share"
for FAMILY in PA NA NB PE; do
    if ! grep -q '[^ 0{},]' "$FAMILY.row"; then
       echo '{1,{0}}' > "$FAMILY.value"
       continue
    fi
    run_stage "$prev/reduce"
    run_stage "$prev/evaluate"
done
run_stage "$s/sum"
sed -i 's/ *$//' series.wl
