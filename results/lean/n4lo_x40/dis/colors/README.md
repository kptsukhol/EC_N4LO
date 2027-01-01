# DIS calculation beyond pure powers of the fundamental Casimir

The [flavor calculation](flavor.md) covers sea-quark loops and separate current traces.

## Combined fourth-order sums

The [exact table](../X40.json) contains only projections with complete
coverage and separate pole cancellation in the two Wilson columns. Each
[full record](full) holds the modular images, checked families, bare
quark and gluon sums, and the final detector coefficients. For example,
adding 129 interaction families to 94 exchange contributions gives
\([C_F^2 C_A^2]\rho_4=3672.07067992080748\) and
\([C_F^2 C_A^2]X_{40}=45071.0973370090922\).
The directories FFAA, FAAA and QFA outside full/ contain only exchanges.

To replay a saved interaction record without downloading the solver
outputs, use the following loop. The FAAA projection depends on FFAA and
QFA. The [flavor replay](flavor.md#replay) has its own dependencies.

~~~bash
set -euo pipefail
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
w=$(mktemp -d)
for c in QFA FFAA FAAA; do
    d="$r/colors/full/$c"
    test -f "$d/coefficient.json" || continue
    mkdir -p "$w/$c"
    python3 -B "$s/weighted/check.py" "$d/weighted.json.gz" "$w/$c/checked.json"
    cmp "$w/$c/checked.json" "$d/checked.json"
    python3 -B "$s/weighted/interaction_tasks.py" "$c" "$w" "$w/$c/raw.json"
    cmp "$w/$c/raw.json" "$d/raw.json"
    if [[ $c == QFA ]]; then
        python3 -B "$s/colors/mixing/quartic.py" "$w/QFA/raw.json" | cmp - "$d/coefficient.json"
    else
        rows=("$w/FFAA/raw.json")
        if [[ $c == FAAA ]]; then rows+=("$w/FAAA/raw.json"); fi
        python3 -B "$s/colors/mixing/higher.py" --lower "$r/colors/lower/FAA.json" "${rows[@]}" | cmp - "$d/coefficient.json"
    fi
done
~~~

## One adjoint Casimir

For \(a=\alpha_s^{\overline{\rm MS}}(Q)/(4\pi)\) and \(z_k=\zeta(k)\), the
[forward amplitudes](adjoint/raw.json) give the following fixed-point ratio
and four-dimensional detector [coefficients](adjoint/coefficient.json).
All expressions in this section are the coefficients of \(C_F^3 C_A\).
\[
\begin{aligned}
\rho_4={}&\frac{32384}{7}z_2^3-\frac{94512}{25}z_2^2
 +\frac{17584}{5}z_3^2+\frac{23405236}{75}z_3
 +\frac{4087576}{15}z_5-659778 z_7-\frac{1573321}{150}\\
={}&-2638.39774219063580736\ldots,\\
X_{40}={}&\rho_4+\frac{11}{3}[C_F^3]X_{31}\\
={}&\frac{77440}{7}z_2^3-\frac{4125748}{75}z_2^2
 +\frac{82896}{5}z_2 z_3+\frac{154748}{5}z_2
 +\frac{864}{5}z_3^2+\frac{71448566}{225}z_3\\
 &+\frac{1465324}{5}z_5-659778z_7-\frac{7831514}{675}\\
={}&-6954.86564845698728527\ldots,\\
 A_4={}&-X_{40}/2=3477.43282422849364263\ldots .
\end{aligned}
\]

Both longitudinal Wilson coefficients are pole-free after the coupling
and spin-two operator subtractions. The independent inverse-matrix test
reproduces each finite column. A separate Wolfram 15 calculation solved
for the inverse matrix and used the unnormalized stationary vector
\((B,-A)^t\). It reproduces the Wilson coefficients including the lower
positive powers of \(\epsilon\) and the final matching. The critical
dimension correction to the DIS ratio is \(+2120.915494717454844\ldots\).
The subsequent physical shift is \(-4316.467906266351478\ldots\).
Only the latter uses the [cut slope](../../../n4lo_x31/README.md)
and inherits its endpoint assumption. See [mixing](mixing/README.md).

The 103 [family sums](adjoint/checked.json) cover 60 quark and 43 gluon
families, including five gluon families without an exchange source.
Their [modular data](adjoint/weighted.json.gz) contain 613 rational
master coefficients and 412 field records. An independent evaluation
of the rational functions by Horner expansion reproduced all 104,021
entries, including the extra scalar point. The original JTJ ledger recorded
264 unrepresented parents in this projection. A future check
should compare the renormalized fixed-point ratio after dividing the
two JTJ series. No JTJ observable was used in the forward calculation.

## Four-loop inputs

Each archive has been replayed locally through its bare sum. The final
three rows contain only one-line exchange diagrams. They still require
gauge interactions before forming physical coefficients.

| Source | Quark | Gluon | Bare sums |
|---|---:|---:|---|
| \(C_F^3 C_A\), all | 60 | 43 | [adjoint](adjoint/raw.json) |
| \(C_F^2 C_A^2\), exchange | 56 | 38 | [FFAA](FFAA/raw.json) |
| \(C_F C_A^3\), exchange | 36 | 32 | [FAAA](FAAA/raw.json) |
| \(d_F^{abcd}d_A^{abcd}/N_F\), exchange | 11 | 11 | [QFA](QFA/raw.json) |

~~~bash
set -euo pipefail
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
w=$(mktemp -d)
for c in adjoint FFAA FAAA QFA; do
    d="$r/colors/$c"
    python3 -B "$s/weighted/check.py" "$d/weighted.json.gz" "$w/$c.json"
    cmp "$w/$c.json" "$d/checked.json"
    python3 -B "$s/weighted/tasks.py" "$c" "$w/$c.json" "$w/$c-raw.json"
    cmp "$w/$c-raw.json" "$d/raw.json"
done
d="$r/colors/adjoint"
python3 -B "$s/colors/mixing/assemble.py" "$r/raw.json" "$d/raw.json" | cmp - "$d/coefficient.json"
python3 -B "$s/colors/mixing/check.py" "$d/raw.json" "$d/coefficient.json"
~~~

## Interaction graphs

The [generator](../../../../../scripts/lean/n4lo_x40/dis/colors/interaction.py)
starts from the local [directed JJ table](../../../n4lo_cf4/reuse/pure68_scope.json.gz).
It uses only the graph, symmetry factor and ordered color components.
Of the 6,150 one-quark-loop parents, 945 have four exchanges and 255 of
the remaining parents vanish in every color slot. The [input](interaction.json.gz)
retains all 4,950 other parents. The 12,901 quark and 26,777 gluon openings
include 5,120 ghost cuts. The labels are the original JJ parent and
one-based edge number. These openings define forward matrix elements.
They do not put real final-state particles on shell.

Choose the current ordering on the open quark line as in the
[single-adjoint calculation](mixing/README.md). Substitute the external
momentum for one loop momentum at a unit pivot. Discard cuts with a
vanishing hard line or a scaleless direct summand. Retain the direction
of each momentum for the numerator. The [tensor contraction](../../../../../scripts/lean/n4lo_x40/dis/colors/glue.cpp)
uses the momentum entering the antighost port. For four-gluon ports in
order, let \(X,Y,Z\) be the pairings \(12|34,13|24,14|23\).
The three ordered color tensors multiply \(Y-Z,Z-X,X-Y\).
An independent comparison with the explicit product of metric differences
agreed for one, two and three quartic vertices. The gauge and ghost terms
also agreed with the earlier generator on 704 three-loop and seven
four-loop openings.

| Interaction projection | Quark cuts | Gluon cuts | Quark families | Gluon families | Integer weight divisor |
|---|---:|---:|---:|---:|---:|
| QFA | 922 | 1,729 | 38 | 18 | 2 |
| FFAA | 8,597 | 14,355 | 78 | 51 | 24 |
| FAAA | 8,166 | 17,589 | 70 | 46 | 96 |

The projections overlap. In each family the [dispatcher](../../../../../scripts/lean/n4lo_x40/dis/weighted/interaction_tasks.py)
forms the three columns of integer weights, with one row per opening
and ordered quartic choice. It checks each exact column relation before
dividing by the appropriate color normalization. The resulting
[ten relations](../weighted/relations.json) reduce 301 requests to
[291 independent jobs](../weighted/interaction.tsv). For instance, on
the interaction part of either Mno2 target,
\(R_{FAAA}=-R_{FFAA}/3-R_{QFA}/24\).
The exchange part is added separately once per color. The
[execution record](../weighted/README.md#interaction-arrays) includes
the collection commands.

### Three-loop control

Removing a distinguished adjacent gluon exchange immediately after the
first current removes one factor of \(C_F\). The remaining ordered
graphs give all three-loop projections. Complete FORCER reductions
reproduce the earlier \(C_F^3\) and \(C_F^2 C_A\) bare rows, including
their dimensional terms. For \(C_F C_A^2\) the [bare pair](lower/FAA.json)
gives four pole-free Wilson entries in agreement with the published
spin-two moments and
\[
 [C_F C_A^2]X_{30}=-\frac{2599751}{450}-638\zeta_2+
 \frac{13376}{25}\zeta_2^2+\frac{39296}{25}\zeta_3-696\zeta_5 .
\]
This matches the earlier cut calculation. The [higher Casimir calculation](mixing/higher.md)
also determines the fourth-order matching terms up to the finite quark
and gluon Wilson entries. The [quartic calculation](mixing/quartic.md)
requires the two complete raw rows to be separately free of poles.

Use the local JJ table and the trace executable and maps from the
[DIS setup](../README.md#replay). The three-loop reduction generates
its own maps to cover additional topologies.

~~~bash
set -euo pipefail
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
w=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 DIS_GLUE="$w/glue"
g++ -std=c++17 -O3 "$s/colors/glue.cpp" -o "$DIS_GLUE"
python3 -B "$s/colors/interaction.py" 4 "$w/4.json.gz"
cmp <(gzip -dc "$w/4.json.gz") <(gzip -dc "$r/colors/interaction.json.gz")
python3 -B "$s/colors/check_glue.py" "$DIS_GLUE"
python3 -B "$s/colors/interaction.py" 3 "$w/3.json.gz"
python3 -B "$s/colors/interaction_lower.py" "$w"
cmp "$w/third.json" "$r/colors/lower/FAA.json"
python3 -B "$s/colors/mixing/higher.py" "$w/third.json" | cmp - "$r/colors/mixing/higher3.json"
python3 -B "$s/colors/mixing/quartic.py"
~~~
