# Timelike cuts for the connected charge moments

These are forward calculations of the dimensionally regulated charge flow
at order $a^3$, with $a=\alpha_s(Q)/(4\pi)$, $d=4-2\epsilon$, $F=C_F$,
$A=C_A$ and $f=T_F n_f$. The linear terms in $\epsilon$ enter the
[spin-one matching](../../n4lo_x40/dis/charge/README.md). Gluons have no
detector charge. All spin sums, virtual phases and Born divisors are kept
in the cut calculation. No pole or finite coefficient of a physical
observable was used to fix any of the master integrals.

* [Even](even_x31.md) uses the longitudinal moment of a flavor-changing
  current after dividing by its net charge. The [bare cuts](bare.json)
  include the five-, four- and three-particle terms for the completed
  colors. The [assembly](even_x31.json) adds the coupling counterterm and
  inclusive rate division and checks the finite terms. The $Ff^2$ chain
  is imported separately. The two-particle longitudinal projection vanishes.
* [Odd](odd_x31.md) uses the connected single flavor trace of the
  vector–axial dipole. The [real cuts](odd_real.json) contain both
  placements of the antisymmetrized three-form where the orientations are
  inequivalent. [Subtraction](odd_x31.json) includes the bare two-particle
  terms and axial factors, with no division by the inclusive rate.
  [Direct form factors](vertex/README.md) fix both transverse constants
  in the [vertex conversion](../../../../scripts/lean/n4lo_x31/charge/odd-vertex/q31.md).
  An extra power in the lower two-loop conversion contributes to the
  finite FFf hard ratio. The direct cut is independent of that conversion.

## Reductions

[Source programs](../../../../scripts/lean/n4lo_x31/charge/) include the
momentum maps, sign checks and spin checks. For a five-particle longitudinal
tag the key contains two copies of x1. Both are the same detector
denominator. The VA dipole has one copy. Hard and irreducible scalar
products use the same momentum routing. The common spin divisor $d-2$ is
applied by weight.evaluate. O prefixes on filenames denote the VA dipole.

| Color | RRR terms | RRR weights | VRR terms | VRR weights |
|---|---:|---:|---:|---:|
| FFf | 535 | 8 | 1589 | 16 |
| FAf | 917 | 11 | 1986 | 26 |
| FFF | 6473 | 106 | 11759 | 121 |
| FFA | 6938 | 108 | 14488 | 121 |
| FAA | 6467 | 108 | 12085 | 110 |
| OFFf | 2290 | 11 | 3885 | 20 |
| OFAf | 3815 | 14 | 6064 | 29 |
| OFFF | 12873 | 119 | 22623 | 153 |
| OFFA | 13970 | 119 | 27141 | 154 |
| OFAA | 13433 | 119 | 24656 | 146 |

The five-particle reducer shares tangent IBP pivots across colors. A
120-permutation rational point test compares every grouped source to its
scalarized integrand. Eight remaining raised integrals on two four-line
supports use sparse modular selection followed by exact elimination of
516 and 421 equations. Pinched sectors are included before continuing to
three lines. Tagged row 71 needs $\epsilon^8$. The
[extension](../../../../scripts/lean/n4lo_x31/charge/tag71/README.md)
through $\epsilon^9$ matches all earlier orders. [Quadrature](check.json)
checks the three highest orders independently.

For four particles the [source sectors](vrr_sources) include the signed
spin and color weights. We reuse the three scalar maps of the
[energy reduction](../vrr_color/README.md), then subtract already
requested targets across batches. The new [plans](plans) contain 1227
and 3498 targets for the even projection, and 2895 more for the odd one.
All 820 Kira projects exported. This includes 77 local completions, one
remote pilot and the remaining MIT arrays 8156357, 8156362–64, 8156522–24,
8156828–29 and 8156920–22. The plans retain retries separately. No solver
databases are included.

The odd pure-color extension adds 3,187 quark-exchange targets and
1,367 gluon targets after sharing existing reductions. All 424 and 290
projects exported from MIT arrays 8157209–11 and 8157688–90. A further
[34 Kira jobs](../../../../scripts/lean/n4lo_x31/charge/odd_native.md)
resolve 130 signed orbits. Four further terms vanish as massless
on-shell bubbles on simple cuts. Rows 26, 27 and 334 required deeper
expansions. The [direct decay integrals](decay.md) test all new orders.
The five- and four-particle results now include every color for both
moments. For FFF, FFA and FAA the [two-particle cut](vertex/README.md#pure-quadratic-casimirs),
[one-loop square](../../../../scripts/lean/n4lo_x31/charge/odd-vvstar/README.md)
and
[two-loop interference](../../../../scripts/lean/n4lo_x31/charge/odd_vvr/README.md#connected-fff-ffa-and-faa-projection)
with a three-particle tree amplitude complete the odd assembly.

A new exact identity from the five-propagator family removes spurious
depth requirements. For stripped tagged moments $M_i$ it reads

$$
45(5d-22)M_{356}=(2760-690d)M_{359}
 +(25200-13020d+1680d^2)M_{379}
 +150(d-4)M_{380}+975(d-4)M_{390}
 +(-12950+7585d-1110d^2)M_{50}.
$$

It was checked at generic $d$ with the signs of both detector powers
and against the independently integrated moments through $\epsilon^5$.
After substitution the first four rows on the right need only order four
and row 50 needs order six. The [RRR](rrr) and [VRR](vrr) archives give
the actual required orders and rational weights per color.

### Endpoint dependence

The FFF, FFA and FAA slopes use the
[small-x projection](../tagged/README.md#small-x-projection-and-its-checks)
on the tagged scalar solutions. The five-parton cuts use rows 462 and
653 and the four-parton cuts use rows 383, 386, 398 and 408.
The calculation assumes the remaining nonzero-slope branches of those
solutions are correct. The single-flavor FFf and FAf cuts use none of
these six rows. See the individual depth records in each archive.

### Color cancellation before integration

For either parity and either multiplicity, let $W_{i,c}(d)$ denote
the rational weight on the inverse moment of row $i$ in color $c$.
For each of the six projected rows the archived weights obey
$$
 W_{i,FFF}(d)+2 W_{i,FFA}(d)+4 W_{i,FAA}(d)=0.
$$
The [cut replay](../../../../scripts/lean/n4lo_x31/charge/replay_cuts.py)
adds the fractions over $\mathbb Q(d)$ and checks that every listed
row disappears. It then integrates the remaining weights and compares
each Laurent coefficient through $\epsilon^1$ with the corresponding
sum of the original cuts. This is done separately for the two phase
spaces, whose prefactors differ.

| Parity | Five-particle weights left | Four-particle weights left |
|---|---:|---:|
| Even | 18 | 43 |
| Odd | 23 | 49 |

Consequently $P=x_{31,FFF}+2x_{31,FFA}+4x_{31,FAA}$ is independent of
these six inputs. This cancellation does not require knowing any pole
or finite coefficient of the detector. Its
[fourth-order consequences](../../n4lo_x40/dis/charge/README.md#leading-color)
follow from the coefficient of $x_{31}$ in the matching.

## Replay

Run from the checkout root with Python 3.12, python-flint, SymPy, mpmath,
Wolfram 15 and the catalog inputs. Use a scratch directory on a Linux host
with the account memory guard available. The examples assume the relevant
tools are in PATH. Run the matching script with the default Python path
so the two projects' independent colors modules stay separate.

~~~bash
set -eu
export EC_HOME=$PWD
s=scripts/lean/n4lo_x31
d=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x31/charge
v=results/lean/n4lo_x40/dis/charge
w=$(mktemp -d)
export PYTHONPATH=$PWD/$s:$PWD/$d
python3 -B "$s/charge/charge_decay.py"
python3 -B "$s/charge/odd_native.py"
python3 -B "$s/charge/replay_cuts.py" "$r/vrr" FFF FFA FAA FFf FAf OFFF OFFA OFAA OFFf OFAf
python3 -B "$s/charge/bare.py" "$r/rrr" "$r/vrr" FFf FAf FFF FFA FAA > "$w/bare.json"
cmp "$w/bare.json" "$r/bare.json"
Q31_CUTS="$w/bare.json" WolframKernel -noprompt -script "$s/charge/even_x31.wls" > "$w/even.json"
cmp "$w/even.json" "$r/even_x31.json"
PYTHONPATH= python3 -B "$d/charge/match_cuts.py" "$w/even.json" > "$w/physical.json"
cmp "$w/physical.json" "$v/physical_even.json"
python3 -B "$s/charge/stage_odd.py" "$s/charge/odd_vvr/VVR.json" "$r/vrr" --pure "$s/charge/odd_vvr" > "$w/odd_real.json"
cmp "$w/odd_real.json" "$r/odd_real.json"
Q31_ODD_CUTS="$w/odd_real.json" WolframKernel -noprompt -script "$s/charge/odd_x31.wls" > "$w/odd.json"
cmp "$w/odd.json" "$r/odd_x31.json"
PYTHONPATH= python3 -B "$d/charge/match_cuts.py" --parity odd "$w/odd.json" > "$w/physical_odd.json"
cmp "$w/physical_odd.json" "$v/physical_odd.json"
WolframKernel -noprompt -script "$s/charge/check_even.wls"
WolframKernel -noprompt -script "$s/charge/check_odd.wls"
~~~

For a fresh reduction set energy to the energy VRR working directory with
FFF.xz, first.xz and second.xz, dots to the completed row 401 directory,
and cpus to a comma-separated list of allocated CPU numbers. Use the
catalog replay instructions for external ingredients. The Kira stages
are optional when using the compact results above.

~~~bash
python3 -B "$s/charge/five.py" "$w/rrr" FFf FAf FFF FFA FAA --workers 5
python3 -B "$s/charge/five.py" "$w/rrr" OFFf OFAf
export VA_FIVE="$w"
mkdir -p "$w/odd-exchange" "$w/odd-gluon"
cp "$s/charge/odd-rrr/color.json" "$w/odd-exchange/"
for step in source check collect; do
  python3 -B "$s/charge/odd-rrr/$step.py" "$w/odd-exchange" exchange
  python3 -B "$s/charge/odd-gluon/$step.py" "$w/odd-gluon"
done
python3 -B "$s/charge/five.py" "$w/rrr" OFFF OFFA OFAA --workers 3
python3 -B "$s/charge/dot356.py" "$w/p356"
echo '[]' > "$w/omit.json"
for b in first other odd ex gg; do
  xz -dc "$r/plans/$b.json.xz" > "$w/$b.json"
  python3 -B "$s/batch.py" "$w/$b.json" "$w/omit.json" "$w/$b/vrun" "$cpus" 16
done
python3 -B "$s/charge/four.py" "$w" "$energy" "$dots"
python3 -B "$s/charge/four.py" "$w" "$energy" "$dots" --odd
python3 -B "$s/charge/four.py" "$w" "$energy" "$dots" --pure
~~~
