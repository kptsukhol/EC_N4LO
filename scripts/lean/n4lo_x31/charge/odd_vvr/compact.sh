set -eu
vc=${EC_HOME:-$HOME/EC_N4LO}/scripts/lean/n4lo_x31/vvr_color
cache=${EC_COLOR:-/tmp/x31-vvrcolor}
export BASE=${EC_BASE:-/tmp/x31-vvr} X31VVR=$(realpath "$1") SRC=${SRC:-odd} COLORS="${COLORS:-FFF FFA FAA}"
export TABLES="$cache/fs $cache/fsclose $cache/gl $cache/glclose odd close1 close2 close3"
# The physical rows only. The vector longitudinal test includes no axial vertex.

python3 -B guard.py python3 -B compact.py collect
python3 -B guard.py python3 -B compact.py project
sed -e 's/{ward,{False,True}}/{ward,{False}}/' -e 's|^rows=Import.*|rows={};|' \
 -e '/^ selected=Select/,/^ Put\[co,dest/c\ co=Get[dest<>"/kira.wl"];check[Sort[Keys[co]]===Sort[masters],"masters"];' \
 "$vc/project.wls" > "$1/compact.wls"
grep -Fq 'co=Get[dest' "$1/compact.wls"
python3 -B guard.py prlimit --as=4500000000 "$HOME/programs/WolframEngine/15.0/Executables/WolframKernel" -noprompt -script "$1/compact.wls"
