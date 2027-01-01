#!/bin/bash
# Collect complete Kira exports atomically into the scratch batch directory.
set -euo pipefail
base=$(cd "$(dirname "$0")" && pwd)
wd=$(cd "$1" && pwd)
case "${2:-}" in
    wait)
        for ((j=0;j<1440;j++)); do
            if grep -q '^Total time:' "$wd/reduce.log"; then break; fi
            if grep -qE '(Segmentation fault|Exception|aborted)' "$wd/reduce.log";then
                echo "Kira error in $wd" >&2
                exit 1
            fi
            sleep 10
        done
        ;;
esac
grep -q '^Total time:' "$wd/reduce.log"
if grep -Eq '^unreduced integrals: [1-9]' "$wd/reduce.log";then
    echo "Unreduced integrals in $wd" >&2
    exit 2
fi
bash "$base/collect.sh" "$wd" "$wd/integrated.json"
python3 -B "$base/combine.py" "$wd/integrated.json" > "$wd/subtotal.tmp"
mv "$wd/subtotal.tmp" "$wd/subtotal.json"
