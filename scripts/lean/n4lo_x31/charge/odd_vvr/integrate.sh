set -euo pipefail
wd=$(realpath "$1")
vc=${EC_HOME:-$HOME/EC_N4LO}/scripts/lean/n4lo_x31/vvr_color_integration
cache=${EC_COLOR:-/tmp/x31-vvrcolor}
tool=$PWD
cd "$wd"
for file in anc relations.json PE.t {PA,NA,NB,PE}.{m,c,bc}; do
  test -e "$cache/$file"
  if ! test -e "$file"; then ln -s "$cache/$file" .; fi
done
# Keep the original family paths when wrapping each kernel with the memory guard.
sed -e "s|^s=.*|s=$vc|" -e 's|^    /home/anjie/programs|    python3 -B "$GUARD" prlimit --as=4100000000 /home/anjie/programs|' "$vc/integrate.sh" > phase.sh
grep -Fq 'prlimit --as' phase.sh
export GUARD="$tool/guard.py"
for color in ${COLORS:-FFf FAf}; do
   bash phase.sh "$color" > "$color/phase.log" 2>&1
   out=$(sed -n '1s/^VVR scratch //p' "$color/phase.log")
   cp "$out"/{series,numeric}.wl "$color/"
done
