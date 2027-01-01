# Four-gluon six-particle tree at \(C_F^4\)

The [FORM generator](../../../../../scripts/lean/n4lo_x40/six/gluon/source.py)
builds the nonsinglet \(q_A(1)\bar q_B(2)g(3)g(4)g(5)g(6)\) part of
the bare longitudinal numerator. The [pilot](pilot.json) is one
complete denominator group of this source. Add the signed
[exchange contribution](../exchange/README.md) with the same key once.

## Signed source

Use the [five-particle conventions](../../../n4lo_x31/rrr/README.md) in CDR
with \(q=\sum_i p_i\), \(q^2=1\), \(p_i^2=0\), \(s_A=(\sum_{i\in A}p_i)^2\)
and \(x_1=2q\cdot p_1\). For every entry, divide the numerator by the
product of the comma-separated factors, including \(x_1\). Repetitions
mean higher powers. Average over normalized massless six-body phase space
and multiply by
\[
 \frac{V_6}{d-2},\qquad
 V_6=\frac{e^{4\gamma_E\epsilon}\Gamma(h)^5\Gamma(2h)}
 {\Gamma(5h)\Gamma(6h)},\qquad h=1-\epsilon.
\]
This follows from the two-body phase-space recursion relative to Born
at \(a=\alpha_s/(4\pi)\). The projector supplies \(2/x_1\) and the
Born divisor is \(2(d-2)\). No extra energy factor enters.

Each amplitude contains the \(5!\) orderings of the current J and gluons
a,b,c,d along the fermion line. In the normalized trace the four singlet
Fierz choices isolate the \(N_c^{-4}\) coefficient. Commutators vanish in
that projection. The [color table](../../../n4lo_cf4/reuse/all_chords.json)
gives weight one for all 24 relative gluon orders. Four Feynman-gauge
metrics give positive overall sign. With six tags the ordered square has
86,400 terms. Simultaneous gluon relabeling fixes their order on the
left, and its multiplicity cancels \(1/4!\). The [maps](pilot.maps.json)
retain both words, original tag, propagator slash sign, image of 123456
and denominator key. The same image acts on numerator and denominators.
The label d becomes the dummy index h in FORM.

The 3,600 representatives give 877 keys before canceling propagators.
Cyclic rotation, reversal of the even trace, index relabeling and
\(\slashed p_1^2=0\) leave 883 trace words in 765 groups.
For the pilot, key 769 in zero-based sorted order, four representatives
compress to two words. Their 6,289-term polynomial matched the
uncompressed FORM result exactly. The compressed run took 29.9 seconds
and 173 MiB peak RSS here.

## Checks and replay

The [point checks](checks.json) compare each of the 877 trace groups
before symbolic expansion to open spinor amplitudes with the original
propagator momenta in four dimensions. The largest absolute discrepancy
divided by the larger of both magnitudes and \(10^{-7}\) was below
\(10^{-10}\). Independently at a common event, the full 120-ordering
amplitude summed over tags gave matching transverse and covariant
polarization sums. Its squared current Ward test gave
\(1.9\times10^{-25}\). The pilot polynomial itself agreed with open
spinor contractions in 4, 6 and 8 dimensions to relative error below
\(9\times10^{-15}\), with \(\mathrm{tr}\,1=4\). This does not make an
individual group gauge invariant. The [diagonal integration](../diagonal/README.md)
and [pilot reduction](../README.md) use the same source convention.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/anjie/miniforge3/envs/py312/bin/python
s=scripts/lean/n4lo_x40/six/gluon
r=results/lean/n4lo_x40/six/gluon
w=$(mktemp -d)
"$py" -B "$s/source.py" "$w"
cmp "$w/pilot.json" "$r/pilot.json"
cmp "$w/pilot.maps.json" "$r/pilot.maps.json"
"$py" -B "$s/check.py" "$w"
~~~

For other keys append `--batch START STOP` to the source command.
The interval is half-open on sorted keys. Use small disjoint batches,
for example `--batch 260 261` to reproduce a vanishing group.
Each batch writes its source map and polynomial table to a fresh name.
