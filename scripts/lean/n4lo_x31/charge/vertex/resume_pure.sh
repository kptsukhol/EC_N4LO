#!/bin/bash
# Fresh scratch directory, using form-factor sources from replay.py.
set -euo pipefail
ulimit -c 0
lib=$(cd "$(dirname "$0")" && pwd)
ec=${EC_HOME:-$HOME/EC_N4LO}
src=$ec/scripts/lean/n4lo_x40
export PYTHONPATH="$src/vvvr30:$src/dis:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export VERTEX_STACK_KB=${VERTEX_STACK_KB:-4096}
data=$(realpath "$1")
bare=$(realpath "$2")
prior=${3:-"$ec/results/lean/n4lo_x31/charge/vertex/integrated.json"}
cross=${4:-"$lib/../odd-vertex/cross.json"}
for file in chords cubic gluons; do
    test -e "$file.json" || ln -s "$data/$file.json" "$file.json"
    cmp "$data/$file.json" "$file.json"
done
python3 -Bu "$lib/supervisor.py" chords/0,chords/5 chords/1,chords/4 chords/2,chords/3
python3 -Bu "$lib/pure_sum.py" "$data" "$prior" "$bare" "$cross" pure --until FFF
python3 -Bu "$lib/supervisor.py" cubic/0 cubic/1,cubic/4 cubic/2,cubic/3
python3 -Bu "$lib/pure_sum.py" "$data" "$prior" "$bare" "$cross" pure --until FFA
python3 -Bu "$lib/supervisor.py" gluons/0,gluons/3 gluons/1 gluons/2
python3 -Bu "$lib/pure_sum.py" "$data" "$prior" "$bare" "$cross" pure
python3 -Bu "$lib/pure_sum.py" "$data" "$prior" "$bare" "$cross" pure --replay
