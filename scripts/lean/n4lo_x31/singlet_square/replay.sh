#!/bin/bash
set -euo pipefail
s=$(cd "$(dirname "$0")" && pwd)
v="$s/../vvstar"
out="$s/../../../../results/lean/n4lo_x31/singlet_square"
work=$(mktemp -d)
echo "Singlet VV*R scratch $work"
cd "$work"
kernel=$HOME/programs/WolframEngine/15.0/Executables/WolframKernel
export FERMATPATH=$HOME/programs/fermat/ferl64/fer64 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python3 -IB "$s/kira.py"
"$HOME/programs/kira-3.1/bin/kira" --parallel=1 jobs.yaml > kira.out
grep -F 'unreduced integrals: 0.' kira.out
python3 -IB "$v/relations.py" relations.json
for stage in amplitude reduce; do
    "$kernel" -noprompt -script "$s/$stage.wls"
done
# Keep the common integration code unchanged and evaluate only this square.
cp "$v/matrices.wl" .
sed 's/{"FFF","FFA","FAA","Zbox"}/{"Singlet"}/' "$v/evaluate.wls" > evaluate.wls
cat >> evaluate.wls <<'WL'
(* Verify the inner total derivative at the lower tangential boundary. *)
azero=Join[Sequence@@Normal[inner],2];
Do[check[Union[Expand[azero.vec[j]]]==={0}],{j,2,6}];
WL
"$kernel" -noprompt -script evaluate.wls
"$kernel" -noprompt -script "$s/constants.wls"
for result in amplitude Singlet series; do
    sed 's/ *$//' "$result.wl" | cmp - "$out/$result.wl"
done
"$kernel" -noprompt -script "$s/quadrature.wls"
