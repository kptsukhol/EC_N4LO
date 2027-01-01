# Seven masses with a repeated three-particle invariant

[indices.json](indices.json) identifies all 52 such keys in the sorted list of
928 seven-mass keys of the [signed trace](../../trace/README.md), starting at
zero. The [conditional moments](conditional.json) cover all 41 nonzero keys.
The 11 missing entries vanish in the source. Grouping by the triple gives
22/22 for 123, 3/7 for 234, 4/7 for 345 and 12/16 for 456.

## Convention

Let the repeated triple have momentum \(T\), the two simple internal masses
be \(s_a,s_b\), and \(X=2T\cdot p_1/T^2\) for a tagged triple or 1 otherwise.
At fixed outer momenta and \(n=p_1/X\), the table averages
\[
  \frac{N}{X(T^2)^2 s_a s_b}
\]
over the normalized internal three-body decay. Wolfram expressions use
`m[i]` for a squared mass and `s[i,j]` for twice the dot product. The labels
are bit masks with bit \(2^{k-1}\) for leg \(k\). Slot 1 always denotes \(n\).
Divide by \(2q\cdot n\) and the four remaining simple masses listed by
`prepare.partition(key)[-1]`. For an internal tag the direction of \(n\)
is isotropic in the triple rest frame. The [outer integration](../../m6/four/README.md)
includes [seven of these groups](../../m6/four/integrated.json) with
the overall \(V_6/(d-2)\). The other 34 still need this last integration.

## Projection and checks

For 31 keys, exact division gives \(N=s_aP+s_bQ\). Each term leaves a single
binary decay tree for the [nested moments](../../near/README.md).
For the other ten, let \(t\) be the common leg of the two pairs,
\(T=p_t+p_i+p_j\), \(U=p_t+p_i\), and \(z=U\cdot p_t/(T\cdot p_t)\).
Then \(X_t=2T\cdot p_t/T^2=U^2/(zT^2)\) and
\(s_{tj}=X_tT^2(1-z)\). For an internal tag the common leg is the tag.
The second pole adds \(z/[U^2(1-z)]\) to the tagged moments.
For an outside tag the tagged moments already supply the auxiliary
\(1/X_t\), leaving \(1/[T^2(1-z)]\). Average this auxiliary null direction
isotropically in the triple rest frame and undo the relabeling. Both routes
give identical expressions at generic \(d\) for keys 132, 416 and 421.

[sample.json](sample.json) compares the full signed six-body integrands with
the restored projections on 98,304 common unweighted events at \(d=12\),
before the overall factor. The largest paired discrepancy was 3.36 batch
standard errors. The three groups above 2.5 were checked again on an
independent 393,216 events, with discrepancies at most 1.04 standard errors.

## Replay

With the trace shards available from the repository root, run

```bash
set -eo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
s=$PWD/scripts/lean/n4lo_x40/six/m7/four
r=results/lean/n4lo_x40/six/m7/four
w=$(mktemp -d)
k=/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel
"$py" -B "$s/prepare.py" local/cache/n4lo_x40/trace/exact "$w"
(cd "$w" && "$k" -noprompt -script "$s/project.wls")
"$py" -B "$s/axis.py" "$w"
"$py" -B "$s/check.py" "$w"
cmp "$w/conditional.json" "$r/conditional.json"
cmp "$w/indices.json" "$r/indices.json"
```
