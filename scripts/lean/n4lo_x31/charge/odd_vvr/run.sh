#!/usr/bin/env bash
# Full source reproduction or compact integration replay, always in fresh scratch.
set -euo pipefail
work=$(mktemp -d "$PWD/va-vvr.XXXXXXXX")
echo "VA VVR $work"
cd "$(dirname "$0")"
unset COLORS
case ${1:-all} in
 all)
   python3 -B guard.py python3 -B odd_vvr.py "$work"
   python3 -B guard.py python3 -B check.py "$work"
   bash map.sh "$work"
   python3 -B guard.py python3 -B manifest.py "$work"
   cmp "$work/routes.json.gz" routes.json.gz
   bash reduce.sh "$work"
   bash project.sh "$work"
   bash probe.sh "$work"
   for c in FFf FAf;do
     for entry in {pa,na,nb}_total.wl pe_extra.wl; do
       cmp "$work/$c/$entry" "$c/$entry"
     done
   done;;
 phase)
   for c in FFf FAf;do
     mkdir "$work/$c"
     cp "$c"/{pa_total,na_total,nb_total,pe_extra}.wl "$work/$c/"
   done;;
 *) echo 'use all or phase'; exit 1;;
esac
bash integrate.sh "$work"
X31VVR="$work" python3 -B guard.py prlimit --as=4100000000 "$HOME/programs/WolframEngine/15.0/Executables/WolframKernel" -noprompt -script collect.wls
cmp "$work/VVR.json" VVR.json
for c in FFf FAf; do cmp "$work/$c/series.wl" "$c/series.wl";done
echo 'All exact output rows agree'
