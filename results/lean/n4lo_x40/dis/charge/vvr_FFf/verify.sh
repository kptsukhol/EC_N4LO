#!/bin/bash
# Cross-check the modified numerator against independently assembled helicities.
set -euo pipefail
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 KMP_STACKSIZE=2M MALLOC_ARENA_MAX=2
[[ ${GUARDED:-} ]] || exec env GUARDED=1 taskset -c "${CPU:-$(awk '/Cpus_allowed_list/ {split($2, a, /[-,]/); print a[1]}' /proc/self/status)}" prlimit --as=4100000000 timeout -k 5s 180s bash "$0" "$@"
test "$(awk '/MemAvailable/{print $2}' /proc/meminfo)" -gt 20971520
script=${EC_HOME:-$HOME/EC_N4LO}/scripts/lean/n4lo_x31/vvr_color_integration
v=${EC_COLOR:-/tmp/x31-vvrcolor}
export COLOR=FFf
cd "${1:?pass directory from run.sh}"
ln -s "$v"/{hv.raw,garland.wl,{PA,NA,NB,PE}.fixed} .
ln -s "$script/gpl.wl" .
python3 -B - "$script/helicity.wls" <<'PY'
import sys,pathlib
helicity=pathlib.Path(sys.argv[1]).read_text()
old='(1/t[#1]).#2'
new='({1,1,0}/t[#1]^2).#2'
assert helicity.count(old)==1
pathlib.Path('charge_helicity.wls').write_text(helicity.replace(old,new))
PY
kernel="$HOME/programs/WolframEngine/15.0/Executables/WolframKernel"
"$kernel" -noprompt -script "$PWD/charge_helicity.wls"
cd int.*
"$kernel" -noprompt -script "$script/compare.wls"
