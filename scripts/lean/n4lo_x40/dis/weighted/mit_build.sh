#!/usr/bin/env bash
# From the checkout root, use --sources for rsync --files-from, or pass a new tools directory.
set -euo pipefail
[[ $# == 1 ]] || { echo "usage: $0 --sources | OUTDIR" >&2; exit 2; }
jt=scripts/lean/n4lo_cf4
dis=scripts/lean/n4lo_x40/dis
cxx=${CXX:-g++}
out=$1

build() {
    local name=$1
    shift
    if [[ $out == --sources ]]; then
        "$cxx" -MM -MT target "$@" | awk '{for(i=1;i<=NF;i++) if ($i!="target:" && $i!="\\") print $i}'
    else
        "$cxx" -O3 "$@" -o "$out/$name"
    fi
}

tools() {
    build trace -std=c++17 -DDIS_JET4 "$dis/spin.cpp" -lzstd
    build glue -std=c++17 "$dis/colors/glue.cpp"
    build jet4 -std=c++17 -DCF4_SCALAR_ZSTD "$jt/reduce/propagate.cpp" -lzstd
    build jet -std=c++17 -DCF4_JET "$jt/shift4/shift.cpp"
    build series2 -std=c++20 "$jt/lower3/spark.cpp"
}

if [[ $out == --sources ]]; then
    { tools; printf '%s\n' "$jt/shift4/prepare.py" "$dis/weighted/mit_build.sh"; } |
        xargs realpath -e --relative-to=. | LC_ALL=C sort -u
else
    mkdir -p "$out"
    for f in trace glue jet4 jet series2 jet.py; do
        [[ ! -e "$out/$f" && ! -L "$out/$f" ]] || { echo "$out/$f exists" >&2; exit 1; }
    done
    tools
    cp "$jt/shift4/prepare.py" "$out/jet.py"
    [[ $("$out/jet4" --scalar-zstd) == 'CF4_SCALAR_ZSTD 1' ]]
    (cd "$out" && sha256sum trace glue jet4 jet series2 jet.py)
fi
