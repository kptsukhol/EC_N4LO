# Exact CDR traces for the six-particle tree at \(C_F^4\)

The [generator](../../../../../scripts/lean/n4lo_x40/six/trace/generate.py)
forms the complete signed detector numerator separately for each
[denominator key](../exchange/inventory.json). It uses the original
[four-gluon](../gluon/README.md) and [exchange](../exchange/README.md)
maps, with factors \(+1,-1,+1\) for one, two and three quark pairs.
The four-gluon source already fixes the left gluon order to cancel
the symmetry divisor. The two-pair source includes a factor of two
from charge conjugation in its effective weight. Do not apply either
multiplicity again. Each key still requires division by its listed
factors, including repetitions and \(x_1\), a phase-space average and
\(V_6/(d-2)\). This stage precedes cancellation of propagators and IBP.

The [full run](summary.json) yielded 3,115 nonzero polynomials of which
five have nonintegral coefficients. Four workers completed generation in
133 seconds and produced 140,211,630 compressed bytes. Direct FORM
expansion agreed on 67 groups, including one with fractional coefficients.
Explicit spin traces agreed for all 56 sampled groups at a four-dimensional
point. These comparisons use the same graph maps as the generator.

## Evaluation

Of 3,956 raw groups, 841 have empty compact trace sums. Preserve
these keys as well. The others contain 6,054 words with 20 gamma
matrices. For a repeated Lorentz index use cyclicity and
\[
 H(B)=\gamma^\mu B\gamma_\mu,\qquad
 H(1)=d,\qquad H(XB)=2BX-XH(B)
\]
for a single gamma matrix or slash \(X\). FORM applies this rule four
times, preferring short gaps between the two occurrences. The remaining
12 slash slots are labeled separately even if two carry the same momentum.
Each resulting ordering has a polynomial coefficient in \(d\).

A single FORM trace of 12 arbitrary vectors gives all 10,395 Wick
pairings with their signs and \(\mathrm{tr}(1)=4\). An adjacent swap
reverses the pairing sign unless it exchanges the two members of a
single pair. Hence a permutation with inversion set \(I\) changes the
sign of pairing \(P\) by \((-1)^{|I|-|I\cap P|}\). The
[contraction code](../../../../../scripts/lean/n4lo_x40/six/trace/contract.cpp)
uses this identity to collect the permutations for each pairing
before substituting momenta. Each dot product of two subset sums
contributes a linear form in the 15 variables \(s_{ij}/2\) with
\(s_{ii}=0\). Six such forms give degree six, so three bits per
exponent suffice and the factor \(2^{-6}\) is applied once. Integer
arithmetic is checked for signed overflow. Some coefficients require
a rational factor even after summing the ordered interferences.

## Replay

Run from the project root with an unused output directory. The small
mode `pilot` uses the 11 [diagonals](../diagonal/README.md), the 54
keys with five distinct masses and the [crossed pilot](../README.md).
The full job uses four processes with gzip compression.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/anjie/miniforge3/envs/py312/bin/python
s=scripts/lean/n4lo_x40/six/trace
w=$(mktemp -d)/full
"$py" -Bu "$s/generate.py" "$w" full
"$py" -B "$s/check.py" "$w" | cmp - results/lean/n4lo_x40/six/trace/summary.json
~~~

For the original projection use `w=local/cache/n4lo_x40/trace/exact`
and skip generation. The four files `part0.json.gz` through
`part3.json.gz` map denominator strings to polynomial strings with
integer or rational coefficients and powers written with `^`.
Partition \(i\) contains `sorted(keys)[i::4]`. Read each file with
`json.load(gzip.open(path, "rt"))`. The [check](../../../../../scripts/lean/n4lo_x40/six/trace/check.py)
regenerates all 65 four- and five-mass numerators in direct FORM
batches, then includes the two signed pilot numerators. It also recomputes a group with fractional
coefficients using direct FORM and samples remaining groups against
explicit four-dimensional spin traces at a massless point. The check
matches the original map hashes and all output keys.
