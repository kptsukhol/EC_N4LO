set -eu
vc=${EC_HOME:-$HOME/EC_N4LO}/scripts/lean/n4lo_x31/vvr_color
base=${EC_BASE:-/tmp/x31-vvr}
cache=${EC_COLOR:-/tmp/x31-vvrcolor}
python3 -B guard.py python3 -B "$vc/map.py" "$1/odd" "$1/odd.json" -- "$base"/{fixed,close1,basis} "$cache"/{fs,fsclose,gl,glclose}
