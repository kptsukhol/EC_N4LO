set -eu
vc=${EC_HOME:-$HOME/EC_N4LO}/scripts/lean/n4lo_x31/vvr_color
cache=${EC_COLOR:-/tmp/x31-vvrcolor}
export BASE=${EC_BASE:-/tmp/x31-vvr} X31VVR=$(realpath "$1") SRC=odd COLORS="${COLORS:-FFf FAf}"
export TABLES="$cache/fs $cache/fsclose $cache/gl $cache/glclose odd close1 close2 close3"
# The physical rows only. The vector longitudinal test includes no axial vertex.
sed 's/{ward,{False,True}}/{ward,{False}}/' "$vc/project.wls" > "$1/project.wls"
grep -Fq '{ward,{False}}' "$1/project.wls"
python3 -B guard.py prlimit --as=4100000000 "$HOME/programs/WolframEngine/15.0/Executables/WolframKernel" -noprompt -script "$1/project.wls"
