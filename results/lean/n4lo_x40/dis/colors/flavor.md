# Sea-quark and separate-current DIS calculation

The [ordered input](flavor_graphs.json.gz) holds 7,295 directed JJ
parents with more than one quark loop. The [color calculation](../../../../../scripts/lean/n4lo_x40/dis/colors/flavor_graphs.py)
applies charge conjugation on each cycle before evaluating the ordered
commutators. The spin-two moment is even under reversal. A single gluon
on a separate current trace has zero color and a pair of gluons cancels
between reversed traces. For the box joining two traces, first separate
the fully symmetric invariant \(Q_{FF}=n_f d_F^{abcd}d_F^{abcd}/N_F\).
This avoids resolving the quartic contribution by a fit to SU(N) alone.
No correlator value enters the forward graph weights.

The [forward input](flavor.json.gz) retains all 2,512 nonzero parents,
including 257 with the currents on different traces. Each output records
the original JJ parent and edge ID. There are 17,724 quark and 7,824
gluon or ghost openings. The scaled singlet conventions are given in the
[mixing calculation](mixing/flavor.md).

For a quark target average the incoming flavor and divide by
\(\operatorname{tr}(Q^2)/n_f\). Closing the external indices restores
the vacuum graph weight even for a cut on a loop with neither current.
For each quark loop include every opening at half weight, summing
both even-moment current orderings. The gluon projector already includes
both external labels and uses the full graph weight. Discard a cut only
if a hard line vanishes or a direct summand is scaleless. The maximal
flavor gluon channels have no surviving openings.

The [tensor contraction](../../../../../scripts/lean/n4lo_x40/dis/colors/glue.cpp)
inserts 4 for each normalized spin trace. In the [Clifford calculation](../../../../../scripts/lean/n4lo_x40/dis/spin.cpp)
each Wick pair lies on one trace. Metric contractions link indices
between traces and every closed metric cycle contributes \(d\).
The cache retains the trace boundaries, Lorentz labels and vector slots.
The trace emits batches of at most about 1.5 million distinct products
to the scalar collector, which sums matching integrals before reduction.
A separate implementation of Clifford multiplication checked 2,640
integer-dimensional cases. At two and three loops, the [bare sums](lower/flavor.json)
give all 20 [Wilson entries](mixing/flavor_lower.json) and the five
physical detector coefficients in the flavor sector.

## Four-loop coverage

Use \(F=C_F\), \(A=C_A\), \(f=T_F n_f\), and
\(S=(\operatorname{tr}Q)^2 d^{abc}d^{abc}/(N_F\operatorname{tr}Q^2)\).
Each topology needs only a basis of its columns of ordered cut weights.
The [17 relations](../weighted/sea_relations.json) were checked on every
cut and every quartic vertex component. The [317 independent reductions](../weighted/sea.tsv)
cover 334 target, topology and color combinations.

| Color | Quark families | Gluon families | Independent jobs |
|---|---:|---:|---:|
| Ffff | 3 | 0 | 3 |
| FFff | 24 | 2 | 26 |
| FAff | 24 | 2 | 23 |
| fS | 7 | 1 | 8 |
| FS | 17 | 6 | 23 |
| AS | 16 | 9 | 25 |
| QFF | 9 | 2 | 11 |
| FFFf | 55 | 14 | 69 |
| FFAf | 53 | 20 | 68 |
| FAAf | 50 | 20 | 61 |

## Finite results

The 317 independent reductions are complete, covering all ten flavor
channels after exact reconstruction of the other 17 projections.
The [color table](../X40.json) gives all results in the generic basis.
The [SU(3) table](../QCD.json) also includes both quartic invariants
and the three separate-current terms.

The [Ffff result](full/Ffff/coefficient.json) agrees with the
[separate Mellin calculation](../../Ffff.json) through the physical
finite term. Its quark bare Laurent series also agrees with a direct
FORCER reduction of all three families.

The [FFff result](full/FFff/coefficient.json) uses all 26 families.
Both columns are pole-free after subtraction. Writing \(z_i=\zeta_i\),
\[
\begin{aligned}
 [F^2f^2]\rho_4={}&-\frac{8252}{45}+\frac{5376}{25}z_2^2
 -\frac{4096}{7}z_2^3-\frac{13376}{25}z_3-\frac{2048}{5}z_3^2
 +\frac{52736}{15}z_5,\\
 [F^2f^2]X_{40}={}&\frac{433736}{675}+\frac{85792}{15}z_2
 -\frac{87776}{25}z_2^2+\frac{588032}{525}z_2^3
 -\frac{22304}{225}z_3-\frac{11008}{5}z_2z_3
 +\frac{3712}{5}z_3^2+\frac{14272}{15}z_5.
\end{aligned}
\]
The corresponding values are \(204.64615049626484\) and
\(3122.70371575041673\). The physical shift uses the [lower slopes](../../SHIFTS.md)
and inherits the endpoint assumption where those slopes depend on it.

For [QFF](full/QFF/coefficient.json), the eleven families give
\[
 [QFF]\rho_4=[QFF]X_{40}=-\frac{24048}{5}+66816z_3
 -\frac{50688}{5}z_3^2-26112z_5-\frac{169344}{5}z_7.
\]
The quark and gluon targets are finite separately and the shift vanishes.
For [fS](full/fS/coefficient.json) the only shift is
\(-4[S]X_{31}/3\). [FAff](full/FAff/coefficient.json) uses all
26 projections, including the three obtained by exact weight relations.
See [the exact table](../X40.json) for the completed coefficients.

## Replay

Run from the repository root. Generating the inputs uses the FORCER
templates. The lower reduction uses FORM and the final check uses
Wolfram 15. The saved modular archives do not require the large solver
databases.

~~~bash
set -euo pipefail
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
w=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export DIS_GLUE="$w/glue" DIS_PLAIN="$w/plain"
g++ -O3 -std=c++17 "$s/colors/glue.cpp" -o "$DIS_GLUE"
g++ -O3 -std=c++17 "$s/spin.cpp" -o "$DIS_PLAIN"
g++ -O2 -std=c++17 "$s/colors/check_traces.cpp" -o "$w/check"
"$w/check"
python3 -B "$s/colors/flavor_graphs.py"
for i in 2 3 4; do
    python3 -B "$s/colors/sea.py" "$i" "$w/$i.json.gz"
done
cmp <(gzip -dc "$w/4.json.gz") <(gzip -dc "$r/colors/flavor.json.gz")
python3 -B "$s/colors/interaction_lower.py" "$w" --flavor
cmp "$w/flavor.json" "$r/colors/lower/flavor.json"
python3 -B "$s/weighted/check.py" --flavor
python3 -B "$s/weighted/sea_tasks.py" "$w/relations.json" | cmp - "$r/weighted/sea.tsv"
cmp "$w/relations.json" "$r/weighted/sea_relations.json"
for c in Ffff FFff FAff fS FS AS QFF FFFf FFAf FAAf; do
    d="$r/colors/full/$c"
    mkdir -p "$w/full/$c"
    python3 -B "$s/weighted/check.py" "$d/weighted.json.gz" "$w/full/$c/checked.json"
    cmp "$w/full/$c/checked.json" "$d/checked.json"
    python3 -B "$s/weighted/sea_tasks.py" "$c" "$w/full" "$w/full/$c/raw.json"
    cmp "$w/full/$c/raw.json" "$d/raw.json"
    python3 -B "$s/colors/mixing/flavor.py" "$w/flavor.json" "$d/raw.json" | cmp - "$d/coefficient.json"
done
~~~

See the [MIT collection commands](../weighted/README.md#flavor-arrays)
for subsequent channels.
