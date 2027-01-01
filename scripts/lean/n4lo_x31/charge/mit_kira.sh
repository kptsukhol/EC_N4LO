#!/bin/bash
#SBATCH --job-name=q31vrr
#SBATCH --time=03:00:00
#SBATCH --mem-per-cpu=2G
#SBATCH --output=logs/%A_%a.log
#SBATCH --exclude=submit08
set -euo pipefail
ulimit -c 0
export FERMATPATH=$PWD/fer64 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
export PATH=/usr/bin:/bin
export PYTHONPATH="$PWD"
base=$PWD
work=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/q31.XXXXXXXX")
trap 'rm -rf -- "$work"' EXIT
read -r name id < <(python3 - "$1" "$SLURM_ARRAY_TASK_ID" "$work/p" <<'PY'
from pathlib import Path
import sys,json,batch,os
name,ids,cpus=json.loads(Path(sys.argv[1]).read_bytes())[int(sys.argv[2])]
assert name in ('first','other','odd','ex','gg') and cpus<=int(os.environ['SLURM_CPUS_PER_TASK'])
data=json.loads(Path(name+'.json').read_bytes())
assert ids in batch.jobs(data,[])
batch.execute=lambda *a:None
batch.solve(Path(sys.argv[3]),data,ids,0)
print(name,ids[0])
PY
)
dest=$base/returns/$name/vrun/$id
mkdir -p "$(dirname "$dest")"
exec 9>"$dest.lock"
flock -n 9
test ! -d "$dest" || exit 0
cd "$work/p"
printf '%s %s %s\n' "$name" "$id" "$SLURM_CPUS_PER_TASK"
if ! /usr/bin/time -v "$base/kira" --parallel="$SLURM_CPUS_PER_TASK" jobs.yaml > run.log 2>&1; then
    tail -34 run.log
    exit 1
fi
grep -E 'unreduced integrals:|Maximum resident|Elapsed' run.log |tail -4
grep -q 'unreduced integrals: 0\.' run.log
test -s results/ps/kira_targets.m
stage=$(mktemp -d "$dest.tmp.XXXXXXXX")
mkdir -p "$stage/results/ps"
cp results/ps/{kira_targets.m,masters} "$stage/results/ps"
cp group.json jobs.yaml targets run.log "$stage/"
python3 - "$base/$1" "$SLURM_ARRAY_TASK_ID" "$stage" <<'PY'
import sys,json
from pathlib import Path
name,ids,cpus=json.loads(Path(sys.argv[1]).read_bytes())[int(sys.argv[2])]
(Path(sys.argv[3])/'status.json').write_text(json.dumps(dict(ids=ids,rc=0,exported=True,cpus=cpus))+'\n')
PY
mv -T "$stage" "$dest"
