#!/bin/bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
root=$(cd "$s/../../../.." && pwd)
out="$root/results/lean/n4lo_x40/vvrr11"
cache="$root/local/cache/n4lo_x40/vvrr11"
mkdir -p "$cache"
work=$(mktemp -d "$cache/replay.XXXXXXXX")
echo "scratch $work"
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
wl=/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$py" -B "$s/project.py" "$work" build
project_channel() {
    "$py" -B "$s/project.py" "$work" "$1"
    "$py" -B "$s/check.py" "$work" "$1"
    "$py" -B "$s/families.py" "$work" "$1"
}
project_channel G &
g=$!
project_channel E &
e=$!
status=0
wait "$g" || status=1
wait "$e" || status=1
test "$status" == 0
"$py" -B "$s/index.py" "$work" "$work/info"
cmp "$work/info/summary.json" "$out/summary.json"
for channel in G E; do
    cmp <(gzip -dc "$work/info/$channel.json.gz") <(gzip -dc "$out/$channel.json.gz")
done
"$py" -B "$s/kira.py" "$work/E/families.jsonl.gz" 24 "$work/E24"
diff -r "$work/E24" "$out/E24"
"$py" -B "$s/diagonal.py" "$work"
"$wl" -noprompt -script "$s/diagonal.wls" "$work"
sed -i 's/ *$//' "$work/diagonal.wl"
cmp "$work/diagonal.wl" "$out/diagonal.wl"
echo 'All checks passed'
