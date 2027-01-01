# Three-gluon five-parton source

Use the same massless CDR conventions, tags and overall
\(V_5/(d-2)\) as in [the Abelian source](../rrr/README.md).
[FFA](FFA.json.gz) and [FAA](FAA.json.gz) multiply \(C_F^2 C_A\) and
\(C_F C_A^2\), respectively. Add the appropriate four-fermion plus
gluon tables before integration. The Abelian projection in this calculation
is a check and is already counted in the pure \(C_F^3\) result.

## Ordered current

Write \(L\) for the open line from \(\bar u_1\) to \(v_2\) with
the listed gluon currents, summing every possible insertion of
\(\slashed p_{\rm tag}\). Each internal fermion is \(\slashed P/P^2\)
with accumulated outgoing momentum from the quark end and \(-q\)
at the current. The gluon letters \(A,B,C\) have momenta \(a,b,c\),
\(P=a+b+c\). The stripped Lorentz tensor for ordering ABC is
\[
 M_{ABC}=L(A,B,C)+L(J_{AB},C)+L(A,J_{BC})+L(J_{ABC}).
\]
For vectors \(U,V\) with momenta \(u,v\), define
\[
 W(U,V)=[(2u+v)\cdot V]U-[(u+2v)\cdot U]V-(U\cdot V)(u-v).
\]
The commutator of generators at the cubic vertex gives
\(J_{AB}=W(A,B)/s_{ab}\), and the two cubic trees plus the ordered
quartic vertex give
\[
 J_{ABC}=[W(J_{AB},C)+W(A,J_{BC})+2(A\cdot C)B
 -(A\cdot B)C-(B\cdot C)A]/P^2 .
\]
These give 4 sequential orderings, 3 each with a single cubic, 2 each
with the two cubic trees, and 2 with the contact term.

The color tensors are products of three fundamental generators. After
summing momenta and tags the common relabeling symmetry fixes left ABC,
canceling \(1/3!\). Using \(\sum T^a X T^a=(\mathrm{tr}(X)\,1-X/N_c)/2\)
on the Born-normalized color trace, the six right orderings give

| right | weight |
| --- | --- |
| ABC | \(C_F^3\) |
| ACB, BAC | \(C_F^2(C_F-C_A/2)\) |
| BCA, CAB | \(C_F(C_F-C_A/2)^2\) |
| CBA | \(C_F(C_F-C_A/2)(C_F-C_A)\) |

## Physical polarizations

Longitudinal contraction of leg \(i\) is of the form
\[
 p_i\cdot M=(p_j\cdot e_j)N_{ij}(e_k)+(p_k\cdot e_k)N_{ik}(e_j).
\]
Here the other two vectors can be arbitrary. For example, the Ward
contraction of a sequential gluon deletes its vertex and transfers
its momentum to the next vertex minus the term transferring to the
previous one. At the end of the chain only one transfer remains.
With \(A=a\), the corresponding cubic identity reads
\(J_{AB}=-B+[(a+b)(a\cdot B)+a(b\cdot B)]/s_{ab}\).
Summing these contractions cancels the contact terms and yields
\[
\begin{aligned}
 N_{ab}(C)={}&L(a_{ab},C)/s_{ab}
  + L\left(W(a_{ab},C)/s_{ab}+a(b\cdot C)/s_{bc}\right)/P^2,\\
 N_{ac}(B)={}&L\left((a+b)(a\cdot B)/s_{ab}-a(c\cdot B)/s_{bc}\right)/P^2,\\
 N_{ba}(C)={}&-L(b_{ab},C)/s_{ab}
  - L\left(W(b_{ab},C)/s_{ab}+(b+c)(b\cdot C)/s_{bc}\right)/P^2 .
\end{aligned}
\]
A subscript ab on a vector assigns momentum \(a+b\) to that current.
The one-block terms all carry \(P\). Reversing ABC gives the other
three contractions with the two-block terms reversed and sign-flipped.

In a null basis with longitudinal vectors \(p_i,n_i\),
\(p_i\cdot n_i=1\), the metric sum \(-g\) includes
\(-p_i n_i-n_i p_i\) besides the transverse states. Terms with only
one such unphysical pair vanish by the identity above. Two unphysical
pairs leave ordered products \(N_{ij}N_{ji}^*\) with the third
polarization transverse. Three unphysical pairs complete the third
polarization to \(-g\), since
\(N_{ij}(p_k)=N_{kj}(p_i)\) follows from the double Ward contraction.
Removing these contributions gives the physical sum for each pair of
orderings, with all dots denoting contractions by \(g\),
\[
 -M_L\cdot M_R^*+\sum_{i\ne j}N^L_{ij}\cdot (N^R_{ji})^*.
\]
Thus no auxiliary axial pole is introduced. This explicitly subtracts
unphysical states, including the terms with three longitudinal gluons.

## Replay

From the repository root use a fresh scratch directory and three local CPUs.

~~~sh
src=scripts/lean/n4lo_x31/rrr_gluon
work=$(mktemp -d)
scripts/run_py312.sh -B "$src/source.py" "$work"
OPENBLAS_NUM_THREADS=1 scripts/run_py312.sh -B "$src/check.py" "$work"
~~~

[The map](maps.json.gz) has 14,160 entries, containing right ordering,
the ordered Ward pair on the left (empty for the full metric contraction),
left and right diagram codes, tag, sign, simultaneous permutation of 12345,
and denominator key. Q is sequential, AB and BC are the two adjacent
splittings, ABC and BCA the iterated splittings and V4 the contact.
D,V,H and E,F are the displayed Ward terms in order. The numerical suffix
is the zero-based insertion of the current.

## Checks

[The numerical checks](checks.json) use explicit SU(2), SU(3), SU(4)
generators for all 36 color pairs, agreeing within \(3\times10^{-15}\).
In both four and six dimensions the open-line matrices satisfy all
18 single-gluon Ward contractions against arbitrary (including
nontransverse) vectors to relative error below \(3\times10^{-13}\).
Replacing the tagged current with \(q\) gives a relative norm below
\(5\times10^{-15}\). Using only transverse polarizations in the six
amplitudes, the direct color- and spin-summed projection agrees with each
FORM scalar color coefficient within \(6\times10^{-15}\) relative.
These comparisons average all assignments of the five on-shell momenta
to account for the group-dependent permutations in the map. The numerical
sum uses charge conjugation and gluon symmetry to keep ten assignments.

The code additionally compares the \(C_F^3\) polynomials at generic
\(d\) with [the earlier source](../rrr/ggg.json.gz). For each denominator
multiset sum its polynomial over every permutation preserving that
multiset and the unsimplified tag \(x_1\). The two sums agree exactly
on all 123 keys in their union. This checks the color and Ward
assembly independently of any master values.
