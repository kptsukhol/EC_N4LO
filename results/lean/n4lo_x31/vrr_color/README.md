# Shared four-parton reductions

Combine the [four-quark](../vrr_pairs/README.md) and [two-gluon](../vrr_gluon/README.md) sources with their recorded signs and symmetry factors. P and G below denote their respective contributions. FFf and Fff have no G term. The fermion loop in the nonsinglet two-gluon channel gives only FAf. S includes both sources. The weights use the detector and virtual normalization of [the first color](../vrr/README.md).

Each scalar is keyed by the ordered propagators including irreducible scalar products and by all 14 signed indices. The four cut powers start at one. Kira uses the negative of the off-shell continuation of the detector energy fraction. Both input and output detector powers enter the sign. The [collector](../../../../scripts/lean/n4lo_x31/share_vrr.py) checks the indices and original groups for every export. The 199 separately integrated FFF groups are excluded from the reusable data. Other colors have no such exclusion.

| Requests | Projects | Groups | New scalar targets |
|---|---:|---:|---:|
| FFF outside the bubble subset | 576 | 629 | 6858 |
| FFf, FAf and S | 351 | 475 | 2772 |
| FFA and FAA | 310 | 330 | 1228 |
| Fff control | 0 | 0 | 0 |

The last row reuses all 171 terms in its 40 groups. At generic dimension the reconstruction of the Abelian column returns the same 132 master coefficients as direct summation of the original Kira exports. For each color, combine the sources before determining the required expansion depth. The [additional scalar reductions](../catalog/extra.md) extend the signed orbit dictionary. The [catalog](../catalog/README.md) and [tagged moments](../tagged/README.md) specify the master and endpoint conventions.

## Rebuilding

Use Bash with python-flint, SymPy, mpmath, Kira and Fermat. Let base be the [completed FFF directory](../vrr/README.md#four-loop-reduction), dots its row 401 project and w an empty scratch directory. Set cpus to a comma-separated list of allocated CPU IDs.

~~~sh
src=scripts/lean/n4lo_x31
res=results/lean/n4lo_x31
export PYTHONPATH="$src"
python3 -B "$src/share_vrr.py" archive "$w/FFF.xz" "$base"
python3 -B "$src/share_vrr.py" check "$w/FFF.xz" "$base/vrr.json" "$dots"
for c in FFf FAf S Fff FFA FAA; do
  python3 -B "$src/sectors.py" 4 "$w/P$c.json" "$res/vrr_pairs/$c.json.xz"
done
for c in FAf S FFA FAA; do
  python3 -B "$src/sectors.py" 4 "$w/G$c.json" "$res/vrr_gluon/$c.json.xz"
done
python3 -B "$src/share_vrr.py" new "$w/first.json" "$w/FFF.xz" -- "$w"/{PFFf,PFAf,GFAf,PS,GS}.json
python3 -B "$src/share_vrr.py" new "$w/second.json" "$w/FFF.xz" "$w/first.json" -- "$w"/{PFFA,PFAA,GFFA,GFAA}.json
echo '[]' > "$w/omit.json"
for batch in first second; do
  python3 -B "$src/batch.py" "$w/$batch.json" "$w/omit.json" "$w/$batch/vrun" "$cpus" 16
done
~~~

If a worker exhausts a lower memory limit, use an available CPU for its retry in a fresh directory.

~~~sh
python3 -B "$src/batch.py" retry "$w/first" "${cpus%%,*}" 16
~~~

Successful original exports are preserved. Collection requires every project to have a successful export and every scalar to be mapped. If a scratch directory named extra exists under w, the collector expects completed [additional reductions](../catalog/extra.md) there. Otherwise it uses archived dictionaries.

~~~sh
for batch in first second; do
  python3 -B "$src/share_vrr.py" archive "$w/$batch.xz" "$w/$batch"
done
python3 -B "$src/share_vrr.py" collect "$w" "$dots" Fff FFf FAf S FFA FAA
~~~

Each output contains exact polynomials in d in ascending order, master depths, hashes of the uncompressed inputs, coverage and Laurent coefficients. The collector rejects missing targets or orders and disagreements with the separate Fff control.
