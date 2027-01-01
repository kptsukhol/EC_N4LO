set -eu
tool=$PWD
work=$(realpath "$1")
vc=${EC_HOME:-$HOME/EC_N4LO}/scripts/lean/n4lo_x31/vvr_color
base=${EC_BASE:-/tmp/x31-vvr}
cache=${EC_COLOR:-/tmp/x31-vvrcolor}
export FERMATPATH=${FERMATPATH:-$HOME/programs/fermat/ferl64/fer64}
dirs=("$base"/{fixed,close1,basis} "$cache"/{fs,fsclose,gl,glclose})
run_stage(){
  (cd "$1" && python3 -B "$tool/guard.py" "$HOME/programs/kira-3.1/bin/kira" --parallel=2 jobs.yaml > job.log)
  grep -q 'unreduced integrals: 0\.' "$1/job.log"
  if grep -Eq 'unreduced integrals: [1-9]' "$1/job.log"; then return 1; fi
}
if test -s "$work/odd/jobs.yaml";then
 run_stage "$work/odd"
 dirs+=("$work/odd")
 for n in 1 2; do
  python3 -B guard.py python3 -B "$vc/../vvr/close.py" "$work/close$n" "${dirs[@]}"
  if ! test -s "$work/close$n/jobs.yaml"; then break; fi
  run_stage "$work/close$n"
  dirs+=("$work/close$n")
 done
 python3 -B guard.py python3 -B "$vc/../vvr/close.py" --fixed "$work/close3" "${dirs[@]}"
 if test -s "$work/close3/jobs.yaml"; then
  run_stage "$work/close3"
  dirs+=("$work/close3")
 fi
 python3 -B guard.py python3 -B "$vc/../vvr/close.py" --fixed "$work/leftover" "${dirs[@]}"
 test ! -s "$work/leftover/jobs.yaml"
fi
