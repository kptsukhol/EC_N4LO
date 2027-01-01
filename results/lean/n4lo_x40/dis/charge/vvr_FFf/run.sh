#!/bin/bash
# Connected, parity-even, two-loop x tree three-body cut in the full Born scheme.
set -euo pipefail
ulimit -c 0
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_THREAD_LIMIT=1 KMP_STACKSIZE=2M MALLOC_ARENA_MAX=2
[[ ${GUARDED:-} ]] || exec env GUARDED=1 taskset -c "${CPU:-$(awk '/Cpus_allowed_list/ {split($2, a, /[-,]/); print a[1]}' /proc/self/status)}" prlimit --as=4100000000 timeout -k 5s 360s bash "$0" "$@"
test "$(awk '/MemAvailable/{print $2}' /proc/meminfo)" -gt 20971520
script=${EC_HOME:-$HOME/EC_N4LO}/scripts/lean/n4lo_x31
v=${EC_COLOR:-/tmp/x31-vvrcolor}
export BASE=${EC_BASE:-/tmp/x31-vvr} X31VVR=$(mktemp -d "$PWD/vvr.XXXXXXXX") SRC=charge COLORS=FFf
export TABLES="$v/fs $v/fsclose"
echo "Work $X31VVR"
cd "$X31VVR"
mkdir charge
python3 -B - "$v/fs/fixed.json" <<'PY'
import json,sys
source=json.load(open(sys.argv[1]))
physical=[r for r in source if 'FFf' in r['colors'] and 'W:' not in r['id']]
assert len(physical)==24
charge=[]
for r in physical:
 tag=int(r['id'].split(':')[-1])
 if tag==3: continue
 # x_i in the permuted basis, with u=s12,v=s13,w=s23.
 i=r['basis'][tag-1].index(1)
 x=['(1*u+1*v)','(1*u+1*w)','(1*v+1*w)'][i]
 assert r['den'].startswith(x+'*')
 # W charges divided by their total can be set to 1/2,1/2 by
 # reflection of the integrated pair. Replace x_i/2 by 1/2.
 charge.append(dict(r,den=x+'*'+r['den']))
assert len(charge)==12 and len(set().union(*(r['num'].keys() for r in charge)))==615
# Unchanged energy Ward rows test only the common reduction.
ward=[r for r in source if 'FFf' in r['colors'] and 'W:' in r['id']]
json.dump(charge+ward,open('charge/fixed.json','w'))
PY
cp "$v/ward.json" .
ln -s "$v"/{anc,relations.json,PE.t,{PA,NA,NB,PE}.{m,c,bc}} .
for stage in project ward; do
 "$HOME/programs/WolframEngine/15.0/Executables/WolframKernel" -noprompt -script "$script/vvr_color/$stage.wls"
done
bash "$script/vvr_color_integration/integrate.sh" "$PWD/FFf"
