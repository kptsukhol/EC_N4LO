# Two-loop three-parton current beyond the abelian projection

The rows under [vvr_color](../../../../results/lean/n4lo_x31/vvr_color/)
multiply the same positive-square propagator masters as the [abelian
calculation](../vvr/README.md#two-loop-reduction-of-all-40-remaining-current-positions).
Use its full common multiplier, including the factor −2, the timelike cosine
and the conversion from the table convention. These rows **already include
the current-first and current-last vertices**. Add no separate vertex term.
The external legs are massless and outgoing in CDR. Each row contains the
detector weight and is valid under the full simplex integral, or after summing
all six permutations at a fixed nonsingular point.

| Label | Color and charge factor |
| --- | --- |
| FFf | \(C_F^2 T_F n_f\) |
| FAf | \(C_F C_A T_F n_f\) |
| FFA | \(C_F^2 C_A\) |
| FAA | \(C_F C_A^2\) |
| S | \(d^{abc}d^{abc}(\sum e_i)^2/[N_c\sum e_i^2]\) |

Here \(\operatorname{tr}(T^a T^b T^c)=(d^{abc}+if^{abc})/4\).
For the two fermion-loop terms \(T_F=1/2\) is factored out. The
\(T_F^2 n_f^2\) projection has only scaleless gluon dressing on the external
on-shell line in this cut. The flavor-singlet three-gluon final state
contributes separately through the one-loop square.

## Construction

Along the outgoing quark line, A, B, C, D are virtual gluon attachments,
G is the real gluon and J the current. Following the open-line conventions in
[the source description](../vvr/README.md#complete-open-line-source),
`graphs.py` takes each of the two conjugate tree orderings and each of the
three tags. The vanishing combinations JG with tag 1 and GJ with tag 2
are dropped by the on-shell Dirac equation. Each graph is assigned its own
ID, including the loop topology and ordered word, then the tree and tag.
On-shell external self energies are scaleless and omitted. FORM takes the generic-d
spin traces, including the gluon sum \(-g\). With transverse tree and full
transverse loop currents this sum gives the physical CDR polarizations.

All weights in the Python source are integers in units of 1/8. Use a
quark-gluon vertex \(-ig_0 T^a\gamma^\mu\), gluon propagator \(-ig^{\mu\nu}/k^2\)
and the all-outgoing three-gluon tensor
\(g_0 f^{abc}[g^{\alpha\beta}(p_a-p_b)^\gamma+\text{cyclic}]\).
Strip \((-i)^2\) from the two-loop amplitude with the ordinary Minkowski
loop measure. These conventions give a single gluon exchanged on the
open line at relative weight 1 at one loop after stripping \(-i\).
The real-gluon emission from a pair of virtual gluons has relative color
\(C_A/2\) since \(f^{abg}T^a T^b=i C_A T^g/2\).

For FFf and FAf there are 17 graphs. Eight words with a single exchanged
gluon receive the closed-fermion polarization insertion, of weight
\(-T_Fn_f\) times the trace. The open color is \(C_F\), shifted by
\(-C_A/2\) if G is between its two attachments. In the three orderings
ABJ, AJB, JAB the two virtual gluons have momenta \(k,p_3-k\). Each admits
a polarization insertion on either gluon or the triangle. For the latter,
the cyclic propagators after A, B, G are \(l-k,l-p_3,l\).
The orientation-reversed trace comes with a minus from charge conjugation,
so the color trace is \(i T_F f^{abg}\). Including the closed-loop sign,
the stripped triangle has coefficient \(+C_A T_F n_f/2\).
The resulting 54 nonzero physical rows contain 24 FFf and 44 FAf entries,
including their overlaps.

For S there are three inequivalent cyclic orders of A, B, G, J on
the closed loop, after pairing reversals. The four vector vertices give
the same sign under reversal. The sum of the two color traces gives
\(d^{abg}/2\) and its contraction with the Born-closed open line gives
\(d^{abg}d^{abg}/8\). The stripped diagram has the negative sign.
The vector current on a loop with only two gluons vanishes by charge
conjugation. There are 12 nonzero physical rows.

## Gluonic color factors

The 60 two-chord topologies from the abelian calculation share its original
FORM source. To recover the extra color coefficients, close the open
color line with the conjugate gluon and count pairwise chord crossings.
Writing \(H=C_F-C_A/2\), the resulting polynomials after removing the
common \(C_F\) for zero through three crossings are
\(C_F^2,C_F H,H^2,H(C_F-C_A)\). The 12 zero-crossing words drop out of
the two requested projections. The other classes follow by placing the
current J at every position among the ordered quark-gluon vertices.

| Graph class | Nonzero graphs | Physical interference rows |
| --- | ---: | ---: |
| Remaining two-chord words | 48 | 168 |
| Three-gluon vertex joining three quark-line attachments | 16 | 52 |
| Three-gluon emission plus an independent chord | 24 | 86 |
| Gluon and ghost polarizations | 28 | 88 |
| Two cubic vertices or one quartic vertex at tree level | 12 | 42 |
| Proper gluon and ghost triangles | 9 | 30 |
| One cubic and one quartic vertex in a loop | 6 | 20 |

All gluon-vertex momenta are outgoing. For example, when A, B, C are emitted
from the quark line, their momenta entering the internal three-gluon vertex
are \(k,l,-k-l\), so the vertex uses \(-k,-l,k+l\).
Two identical parallel gluon propagators bring the symmetry factor 1/2.
The ghost vertex carries the outgoing antighost momentum with color order
antighost, gluon, ghost. A closed ghost loop carries a minus and the two
orientations of the ghost triangle are distinct. Four-gluon tadpoles and
self energies on external gluon legs are scaleless, as is the cubic-quartic
loop if the external gluon attaches to its cubic vertex.
The three-leg color contraction with the nonadjacent A,C pair in the
tree with two cubic vertices vanishes. In the quartic tensor ordered
A,B,C,G the three color coefficients are proportional to \((1,0,-1)\).

The gauge-independent color check in `color.wls` rewrites
\(f^{abc}=-2i\operatorname{tr}(T^a[T^b,T^c])\), then iterates the fundamental
Fierz identity, keeping \(N_c\) symbolic. It reproduces the 60 chord
weights, the placements of the single three-gluon vertex and each remaining
gluon and ghost color class.

## Reduction, coverage and gauge test

`map.py` maps every physical and test numerator, including its measurement
and tree denominators, to the six two-loop families. A finite-field test
compares each row before and after mapping. In the first run (FFf, FAf, S)
1,589 of the 2,376 targets reuse the abelian tables, with 787 new targets
and 19 further right-hand sides needed for closure. `project.wls` checks
coverage and inverts each basis transformation exactly. The projected
coefficients contain respectively 6, 10 and 59 nonzero entries before
combining equivalent masters. For the gluonic colors the 486 physical
rows have 354 FFA and 338 FAA entries including overlaps. The 143
additional Ward rows share the same reduction. The union has 4,012
targets, with 3,888 already available, 124 new and eight additional
right-hand sides needed for closure.

For a separate Ward test replace the real polarization on the two-loop side
by \(p_3\), and the conjugate tree polarization by \(p_1\), tagging leg 3.
This is a nontrivial longitudinal contraction of the gluon current.
`ward.py` identifies equivalent scalar masters under external permutations
by enumerating independent pairs of loop propagators as new loop momenta.
The unimodular changes of variables map the complete multiset of signed
squares including dots. `ward.wls` sums coefficients under the six
permutations before any phase integration. The 71 scalar slots times six
permutations group into 95 distinct classes. All 95 coefficients vanish identically in \(d,y,z\), separately for each of the five colors.

A stronger test in `fixed_ward.wls` reverses the external permutations of
each graph before summing. At \(d=37/8\) and \((x,y,z)=(2,3,6)/11\)
the exact rational coefficients vanish for all five colors. This test
needs an additional identity because exchanging \(p_1,p_2\) sends PA6 to
another dot via \(k\mapsto q-k,\;l\mapsto-q-l\). Its powers are
\((1,2,0,0,1,1,1,0,0)\). `swap.wls` reduces this integral by Kira and
verifies the conversion to the published basis. The unsymmetrized test
keeps each shared Kira master once.

The large gluonic sums group terms by common denominator. For each
primitive factor the largest exponent gives its power in the common
denominator, so each scaled numerator is a polynomial. `probe.wls` checks
this summation against direct Kira rule substitution before the change of
basis. All 55 rational master coefficients match separately for FFA and
FAA at \((d,y,z)=(29/7,5/23,7/23)\) and \((33/8,4/19,9/19)\).
Both colors have 69 nonzero entries in the three published families.
Only FFA also has the two extra factorized PE terms. See the
[separate phase integration](../vvr_color_integration/) for the helicity
comparisons and the integrated bare cuts.

## Replay

Use the [abelian IBP scratch](../vvr/README.md#regenerate-the-fixed-invariant-rows)
after its first closure, including `source.json`, `mapping.json`, `fixed`,
`basis` and `close1`. This uses FORM, Kira 3.1 with Fermat, and Wolfram 15.
Set the first argument to the path of that scratch. The `fs` option
regenerates the FFf, FAf and S amplitudes and Ward tests.
The `gl` option continues in that same scratch with FFA and FAA.
The default runs both stages, including the SU(n) color test and the
fixed-label Ward test.

```sh
d=scripts/lean/n4lo_x31/vvr_color
work=$(mktemp -d)
bash "$d/replay.sh" "$abelian_scratch" "$work" all
for c in FFf FAf S FFA FAA; do
  for f in pa na nb; do
    gzip -dc "results/lean/n4lo_x31/vvr_color/$c/${f}_total.wl.gz" | cmp - "$work/$c/${f}_total.wl"
  done
  sed 's/ *$//' "$work/$c/pe_extra.wl" | cmp - "results/lean/n4lo_x31/vvr_color/$c/pe_extra.wl"
done
```
