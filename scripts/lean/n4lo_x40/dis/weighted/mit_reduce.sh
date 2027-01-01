#!/bin/bash
#SBATCH --job-name=x40color
#SBATCH --output=logs/%A_%a.log
#SBATCH --cpus-per-task=2
#SBATCH --mem-per-cpu=2G
#SBATCH --time=06:00:00
#SBATCH --exclude=submit08
set -euo pipefail
ulimit -c 0
P=/work/submit/anjiegao/programs
export PATH="$P/pyenv/bin:/usr/bin:/bin" PYTHONPATH="$PWD/py" PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 DIS_FORCER="$P/forcer"
export DIS_TRACE="$PWD/bin/trace" DIS_JET4="$PWD/bin/jet4" DIS_SERIES2="$PWD/bin/series2"
export CF4_SHIFT="$PWD/bin/jet" CF4_PREPARE="$PWD/bin/jet.py"
(cd bin && sha256sum -c ../build.sha256)
s=scripts/lean/n4lo_x40/dis/weighted
if [[ ${1:-} == --smoke ]]; then
    test -f expected.json
    family=${2:-4q/Md227}
    color=${3:-FFFA}
    python -Bu "$s/reduce.py" "$PWD/smoke" "$family" "$color"
    cmp "smoke/$color/$family/answer.json" expected.json
    exit 0
fi
read -r color family digest < <(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" tasks.tsv)
[[ $color =~ ^(c[BV](FFFF|FFFA|FFAA|FAAA|QFA|FFFf|FFAf|FAAf|FFff|FAff|Ffff|QFF)|adjoint|sea(FFFf|FFAf|FAAf|FFff|FAff|Ffff|FS|AS|fS|QFF)|(int)?(FFAA|FAAA|QFA))$ && $family =~ ^4[qg]/M[a-z0-9]+$ && $digest =~ ^[a-f0-9]{64}$ ]]
target="$PWD/returns/$color/$family"
mkdir -p "$(dirname "$target")"
exec 9>"$target.lock"
flock -n 9
if [[ ! -d $target ]]; then
    work=$(mktemp -d "${SLURM_TMPDIR:-/tmp}/x40.${SLURM_JOB_ID}.XXXXXXXX")
    trap 'rm -rf -- "$work"' EXIT
    base="$work/$color/$family"
    if ! /usr/bin/time -v python -Bu "$s/reduce.py" "$work" "$family" "$color"; then
        # Keep completed fields for a second reconstruction without repeating IBP.
        failed="$PWD/partial/${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}/$color/$family"
        mkdir -p "$failed"
        if [[ -d $base ]]; then
            find "$base" -maxdepth 1 -type f -name '*.json' -exec cp -t "$failed" {} +
        fi
        exit 1
    fi
    stage=$(mktemp -d "$target.tmp.XXXXXXXX")
    cp "$base"/*.json "$stage/"
    cmp "$base/answer.json" "$stage/answer.json"
    python -c 'import json,sys; assert json.load(open(sys.argv[1]))["source"]==sys.argv[2]' "$stage/answer.json" "$digest"
    mv -T "$stage" "$target"
fi
python -c 'import json,sys; assert json.load(open(sys.argv[1]))["source"]==sys.argv[2]' "$target/answer.json" "$digest"
echo "verified $color $family $digest"
