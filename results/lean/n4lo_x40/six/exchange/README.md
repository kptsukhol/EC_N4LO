# Exchange terms in the six-particle tree cut

The [inventory](inventory.json) counts nonsinglet \(C_F^4\) products before
numerator cancellation. The two exchange channels share denominator
groups with the four-gluon tree. The union contains 3,956 groups, 2,726
with eight distinct invariant masses. In `union.by_pair_counts` each
digit identifies a contributing quark-pair count. For example, 108
groups contain all three channels. For each group the inventory adds
the one-pair and three-pair terms and subtracts the two-pair terms.
It identifies cyclically equivalent and reversed even traces with
renamed dummy indices, and drops words with adjacent tagged slashes by
\(\slashed p_1^2=0\). This leaves 6,054 words and eliminates 841 groups.
The hash of the sorted list of empty keys is saved with the counts.
The [pilot](pilot.json) gives a direct FORM comparison for the
[full signed source](../trace/README.md).

## Flavor, statistics and color

Use a charged vector current with distinct flavors \(A,B\) as in the
[five-particle calculation](../../../n4lo_x31/rrr/README.md). Label the
\(n\) quarks and antiquarks independently and sum over their flavors
with divisor \((n!)^2\). Each side gives a pairing and a current slot.
Following the left pairing and then the inverse right pairing traces
cycles. The two current insertions must lie on one cycle. Each other
cycle supplies a free \(n_f\), so keep only single cycles for this
projection.

Fix the left lines to \(q_i\bar q_i\) and the right lines to
\(q_i\bar q_{i-1}\), taking indices modulo \(n\). Fix the left current
at 0. There are \(n!(n-1)!n=(n!)^2\) equivalent choices for each
relative right current slot \(j\). The Fermi sign of the sewing is
\((-1)^{n-1}\). The enumeration includes both orders of interference.
The external gluon metrics contribute \((-1)^{6-2n}=1\).

* **Two pairs and two gluons.** On each side there are
  \(4!+2\cdot3!2!+2!3!=60\) diagrams according to whether zero, one or
  both real gluons attach to the secondary line. The two current slots
  exchange quarks or antiquarks. Charge conjugation reverses both
  amplitudes and exchanges these channels under the complete tag sum.
  Keep \(j=1\) and include both with factor \(-2/2!=-1\).
  This gives 21,600 tagged products in 3,458 groups.
* **Three pairs.** Each tree connects the three lines by two internal
  gluons. If the current line is central there are \(3!\) orderings.
  Otherwise there are \(2\cdot2!2!\), totaling 14 per side.
  Retain all three slots with factor \(+1\) each. This gives
  3,528 tagged products in 897 groups.

The single spin trace has four paired color indices. Each ordering has
unit coefficient of \(C_F^4\) after the Born color division, checked for
every generated word against the [universal table](../../../n4lo_cf4/reuse/all_chords.json).
In the SU(\(N\)) projection only the all-singlet Fierz term produces
\(N^{-4}\). A commutator kills this term, so gluon self-interaction
vertices do not contribute. The phase-space and dimensional Born
factor \(V_6/(d-2)\) remains external.

## Projected pilot and replay

The [generator](../../../../../scripts/lean/n4lo_x40/six/exchange/source.py)
returns trace counters and maps. Each map records the left and right
words, tag, slash sign, image of 123456, denominator key and \(j\).
A word lists the current line first, then the other lines by quark
index. The generated maps reproduce the archived five-particle maps
after dropping \(j\), and the trace counters reproduce the older source.

For `x1,s123,s124,s23,s24,s35,s356,s45,s456` four two-pair products
and no three-pair products enter. The signed FORM polynomial contains
7,795 terms. Add it directly to the [gluon polynomial](../gluon/pilot.json).
The [spin check](checks.json) undoes each relabeling and computes the
numerator with explicit Minkowski gamma matrices and the original
propagator momenta. The largest relative difference at the three
points in 4, 6 and 8 dimensions is below \(1.1\times10^{-13}\).
The isolated group uses Feynman gauge. These checks do not establish
gauge invariance of a subset or evaluate the integrated cut.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
s=scripts/lean/n4lo_x40/six/exchange
d=results/lean/n4lo_x40/six/exchange
py=/home/anjie/miniforge3/envs/py312/bin/python
"$py" -B "$s/source.py" | cmp - "$d/inventory.json"
"$py" -B "$s/project.py" | cmp - "$d/pilot.json"
"$py" -B "$s/check.py" | cmp - "$d/checks.json"
~~~
