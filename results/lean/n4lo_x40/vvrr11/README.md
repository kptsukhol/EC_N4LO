# Four-particle one-loop square at \(a^4 C_F^4\)

This is the bare longitudinal source and its collection into independent
propagator families. The [diagonal check](diagonal.wl) evaluates a subset
through the finite term. The other integrals are still required.

| Source | Tagged pairs | Denominator groups | Nonzero groups | Independent families | Monomials including \(d\) |
| --- | ---: | ---: | ---: | ---: | ---: |
| [G](G.json.gz) | 9216 | 1889 | 1473 | 2267 | 35467364 |
| [E](E.json.gz) | 1024 | 906 | 647 | 696 | 18591243 |

## Sewing and normalization

We square the complete Abelian one-loop words of the
[three-loop four-particle calculation](../../n4lo_x31/vrr/README.md).
The external momenta are outgoing, \(q=\sum_{i=1}^4p_i\) and \(q^2=1\).
The nonsinglet current carries momentum \(-q\). In the independent
color basis the coefficient of \(C_F^4\) on a single trace is obtained
by commuting the generators until all four pairs are adjacent.
Commutator terms carry adjoint or higher color invariants. Closed
fermion loops give flavor factors. For a massless external line an
adjacent virtual pair at the boundary gives a scaleless self-energy.

* G is \(q_1\bar q_2g_3g_4\). The left and right each have
  \(5!/2-12=48\) words, ordered from 1 to 2 with external emissions
  \(a,b\) and one virtual chord \(c,C\). Both gluon sums use \(-g\).
  The weight is \(1/2!\) for the identical gluons.
* E is the identical-fermion exchange. The left open lines are
  \((12;34)\) and the right lines are \((32;14)\). Each side has
  eight current-line corrections, two splitting-line vertex corrections
  and six exchanges between lines. For the last six, the two momenta
  leaving the current line are the loop momentum and its complement in
  the total momentum of the second pair. The crossed sewing closes a
  single trace. One repeated flavor gives the Fermi minus, the factor
  \(1/2!\) and two choices of crossed partner. Repeating the antiquark
  instead gives the same integral after summing all tags, hence weight
  \(-2\). Direct squares have a free secondary flavor sum.
* Each ordered product occurs once and all four tags enter. The
  one-loop square has no extra interference factor of two. The right
  spin chains are reversed on conjugation. In G the two physical sums
  give a positive metric product. On each side the virtual insertion
  gives \(-i g_s^2\) relative to tree, with the conjugate on the right.
  These factors give the positive product using the measures below.

For each nonzero group integrate its signed numerator divided by
the ten propagator squares and by \(x_1(d-2)\), where
\(x_1=2q\cdot p_1\). The factor follows from the longitudinal tag
\(2/x_1\) and the full Born spin sum \(2(d-2)\).
The loop measures are
\(e^{\gamma_E\epsilon}d^dl/(i\pi^{d/2})\) and
\(e^{\gamma_E\epsilon}d^dk/(-i\pi^{d/2})\), with Feynman prescriptions
\(+i0\) for \(l\) and \(-i0\) for \(k\). The time-like phases of the two
one-loop amplitudes cancel. Take the normalized four-particle
phase-space average and multiply by
\[
 V=e^{2\gamma_E\epsilon}
 \frac{\Gamma(1-\epsilon)^3\Gamma(2-2\epsilon)}
 {\Gamma(4-4\epsilon)\Gamma(3-3\epsilon)} .
\]
These conventions strip \(a^4 C_F^4\) at \(a=\alpha_s(Q)/(4\pi)\).
The two loop measures, \(V\) and \(1/(d-2)\) remain external to the
family weights. The denominator \(x_1\) is included in the families.

## Files and checks

[summary.json](summary.json) pins the uncompressed routing, projection and
family streams. The compact G and E archives contain all routing records,
the denominator list before partial fractions and an index with the SHA-256
of every family polynomial. Indices are zero-based. The graph ID encodes
the channel, both original words and the original tag. A hyphen separates
the two lines of an E amplitude. The routing matrix expresses old
momenta in the new basis \((p_1,p_2,p_3,p_4,l,k)\). The tag goes to 1.
Each loop has its own translation and possible reversal, preserving its
prescription. The field `twice` records twice the rational weight, already
included with division by two in the projected polynomials.

The [projector](../../../../scripts/lean/n4lo_x40/vvrr11/project.py)
uses the six-body FORM code to remove four pairs of contracted indices
in dimension \(d\), then combines the 10395 Wick pairings of the
remaining twelve vector slots. The signed C++ contraction uses
\(s_{ij}=2p_i\cdot p_j, t_i=2l\cdot p_i,w_i=2k\cdot p_i,
m=2l\cdot k,u=l^2,v=k^2\).
An independent evaluation with explicit Clifford matrices normalized
to \(\operatorname{tr}1=4\) checks each original ordered pair and sums
by group. At integer massless momenta in four and six dimensions all
routed denominators and all 2795 group numerators match exactly.
The number of nonzero evaluations in four and six dimensions is 1385
and 1468 for G, 545 and 641 for E.

The [family collector](../../../../scripts/lean/n4lo_x40/vvrr11/families.py)
uses the existing exact scalar-product basis conversion. Each relation
among propagators and \(q^2\) is checked before partial fractions. The
inverse scalar-product map is checked algebraically and every numerator
conversion is tested at a further generic point with \(q^2=1,d=7\).
A separate reconstruction of the denominators undoes every partial
fraction and its momentum mapping at integer invariants.

Each line of `families.jsonl.gz` stores distinct denominators `den`,
their initial powers `pow`, completing quadratics `extra` and the
polynomial `num` in \(a_1,\ldots,a_{16},d\). The \(a_j\) are the
squared momenta in `den` followed by `extra`, with the all-zero vector
denoting \(x_1\). The `src` rows specify the original group, matrix and
partial-fraction weight. A monomial with exponents \(n_j\) gives
\(\nu_j=\mathrm{pow}_j-n_j\), taking zero initial powers for the
extra quadratics. The integral convention is \(\prod_j D_j^{-\nu_j}\).
The four cut propagators precede these indices and have unit powers.
We retain pinches inside each family, so different families can
contain equivalent lower sectors. The counts above precede any IBP.

The [Kira exporter](../../../../scripts/lean/n4lo_x40/vvrr11/kira.py)
uses \(p_4=q-k_1-k_2-k_3,l=k_4,k=k_5\). The auxiliary quadratic
\((q-k_1)^2-q^2\) equals \(-x_1\) on the cut. Its sign is included in
each coefficient according to the actual power after cancellation.
The exporter reconstructs the complete polynomial before omitting
tadpoles and massless bubbles. In [E24](E24/) 75 targets remain
after 248 scaleless terms. The weights are dictionaries from the
power of \(d\) to its rational coefficient. Kira configuration and
targets are supplied for reduction. The two loop prescriptions remain
part of the physical interpretation of the masters.

## Double self-energy check

In 96 G pairs the same tree appears on both sides with one internal
self-energy each. They occupy 16 groups, four of which vanish.
For each nonzero group the numerator is at most linear in each loop.
For denominators \(l^2,(l-P)^2\) the exact vector average sets
\(l=P/2\), independently for the second loop. Each insertion gives
\((2-d)B s^{-\epsilon}/2\), with \(s=P^2\) and the common phase removed,
\[
 B=e^{\gamma_E\epsilon}\Gamma(\epsilon)\Gamma(1-\epsilon)^2/
       \Gamma(2-2\epsilon).
\]
We verify the resulting twelve polynomials at generic dimension,
including the right-side insertion. Using the same independent beta
variables as in the [one-insertion check](../../n4lo_x31/vrr/README.md),
write \(M(a,b)\) for the average of
\((1-s_{12}/x_1)s_{12}^{-a}s_{34}^{-1-b}\).
For a middle current the answer divided by \((d-2)^3 VB^2\) is
\[
 \tfrac12 [M(2\epsilon,0)+2M(\epsilon,\epsilon)+M(0,2\epsilon)].
\]
For an end current the triple invariant has power \(-1-2\epsilon\).
The angular Gauss sum and Dalitz mean give
\[
 \frac{\mathrm B(3-2\epsilon,1-4\epsilon)}
      {\mathrm B(2-2\epsilon,2-2\epsilon)}
 \frac{3-6\epsilon}{2(2-5\epsilon)}
 [D(0)+2D(\epsilon)+D(2\epsilon)],
 \qquad
 D(a)=\frac{\Gamma(3-3\epsilon)\Gamma(1-\epsilon-a)}
 {\Gamma(3-3\epsilon-a)\Gamma(1-\epsilon)}
 \left(1-\frac{1-\epsilon}{\epsilon+a}\right).
\]
The same expressions specialized to one insertion reproduce the previous
calculation through \(\epsilon^1\). Summing both positions of the current
for the two insertions gives
\[
 -\frac{14}{3\epsilon^3}-\frac{65}{\epsilon^2}
 +\frac{-1213/2+40\pi^2/3}{\epsilon}
 -\frac{28507}{6}+\frac{556\pi^2}{3}+\frac{3416}9\zeta_3
 +O(\epsilon).
\]
These terms are already in the full source.

## Replay

From the repository root run

~~~sh
bash scripts/lean/n4lo_x40/vvrr11/replay.sh
~~~

The replay uses two workers and writes the full polynomial streams into
a new scratch directory under `local/cache/n4lo_x40/vvrr11/`. To extract a
single family from the original run use, for example,

~~~sh
src=scripts/lean/n4lo_x40/vvrr11
w=local/cache/n4lo_x40/vvrr11
/home/anjie/programs/venvs/top-eeec-v3/bin/python -B "$src/kira.py" "$w/E/families.jsonl.gz" 24 "$w/sample24"
~~~
