#!/bin/bash
#SBATCH --job-name=x40dis
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem-per-cpu=2G
#SBATCH --output=logs/%A_%a.log
set -euo pipefail
umask 077
export PATH=/usr/bin:/bin OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
programs=/work/submit/anjiegao/programs
python="$programs/miniforge3/bin/python3.12"
export TFORM="$programs/form/bin/tform"
if [[ ${1:-} == --smoke ]]; then
    family=4q/Md291
    manifest=smoke.json
    export THREADS=1
else
    cd "${SLURM_SUBMIT_DIR:?}"
    family=$(sed -n "$((SLURM_ARRAY_TASK_ID+1))p" remote.list)
    manifest=manifest.json
    export THREADS=$((SLURM_CPUS_PER_TASK-1))
fi
[[ $family =~ ^4[qg]/M[a-zA-Z0-9]+$ ]]
tag=${family/\//-}
root=${SLURM_TMPDIR:-/tmp}
if [[ $manifest == manifest.json ]] && (( $(df -PB1 "$root" | awk 'END{print $4}') < 25*1024**3 )); then
    root=$PWD
fi
scratch=$(mktemp -d "$root/x40-$tag-XXXXXXXX")
trap 'if [[ -f "$scratch/reduce.log" ]]; then tail -20 "$scratch/reduce.log"; fi; rm -r -- "$scratch"' EXIT
printf '#!/bin/bash\nexec "$TFORM" -w"$THREADS" "$@"\n' > "$scratch/run-tform"
chmod 700 "$scratch/run-tform"
echo "$family on $(hostname) with $THREADS workers"
zstd -qdc "input/$tag.zst" > "$scratch/poly"
"$python" -B worker/mit_reduce.py "$manifest" "$family" "$scratch" "$scratch/run-tform" tools/forcer
if [[ $manifest == smoke.json ]]; then
    cmp reference.json "$scratch/answer.json"
    echo 'Local and MIT records match'
else
    result=$(mktemp -d "results/.$tag-XXXXXXXX")
    cp "$scratch"/{answer.json,answer.txt,reduce.log} "$result/"
    printf '%s\n' "${SLURM_ARRAY_JOB_ID}_${SLURM_ARRAY_TASK_ID}" > "$result/job"
    mv -T "$result" "results/$tag"
fi
