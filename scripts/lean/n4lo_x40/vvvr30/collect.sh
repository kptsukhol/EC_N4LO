#!/bin/bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
base=$(cd "$(dirname "$0")" && pwd)
export VVDIR
VVDIR=$(cd "$1" && pwd)
python3 -B "$base/close.py" "$VVDIR"
WolframKernel -noprompt -script "$base/batch_collect.wls"
python3 -B "$base/finalize.py" "$VVDIR" "$2"
if [[ -f "$VVDIR/v0" && ! -f "$VVDIR/results/v0/verified" ]]; then
    # Production nine-line batch. Include the previously checked eight-line batch.
    eight=$base/../../../../results/lean/n4lo_x40/vvvr30/eight.json
    python3 -B "$base/combine.py" "$eight" "$2" > "$VVDIR/combined.tmp"
    mv "$VVDIR/combined.tmp" "$VVDIR/combined.json"
fi
