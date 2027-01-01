# Bare three-loop times tree in the three-particle cut

The [end-current subtotal](end_current.json)
covers 106 of 592 non-scaleless virtual orderings in the coefficient of
\(C_F^4\), including the conjugate interference. Its finite coefficient is

\[
 -\frac{3808}{5}\zeta_2^3+\frac{33958}{15}\zeta_2^2
 -\frac{9664}{9}\zeta_2\zeta_3+6004\zeta_2
 -992\zeta_3^2+\frac{111464}{9}\zeta_3-\frac{35408}{3}\zeta_5-\frac{140545}{6}.
\]

This subtotal excludes 42 end-current orderings, listed once before
charge doubling, and 444 internal-current orderings, listed individually
in the [earlier subtotal](partial.json). The earlier 62 words comprise
[final self energies](reducible.json) and [dressed triangles](triangle.json).
The [Kira master reduction](MASTERS.md) supplies 32 more words through the
[eight-line subtotal](eight_subtotal.json) and twelve from the first
[nine-line reductions](nine.json).
All 74 words ending with J have signed scalar targets in
[vertex.json.gz](vertex.json.gz).
No rate division or coupling conversion counterterm is included here.

## Source convention

Use the [X31 open-line convention](../../../../scripts/lean/n4lo_x31/vvr/README.md).
Commuting fundamental generators extracts the pure abelian power. A
commutator, nonabelian gluon vertex, fermion loop, or singlet current
has a different color or flavor factor. The open quark line runs from
outgoing \(p_1\) to \(-p_2\). The current J inserts \(-q\), the external
gluon G inserts \(p_3\), and A, B, C insert \(k,l,m\) on first occurrence
and their negatives on second occurrence. Label by first occurrence.
There are \(8!/(2^3 3!)=840\) words of unit weight. The 248 words with
an intermediate \(p_1\) or \(-p_2\) contain scaleless external self energies.
For each surviving word interfere with both GJ and JG and contract both
current indices with each of the three tag momenta. The gluon polarization
sum supplies \(-g\). Trace normalization is \(\mathrm{tr}\,1=4\).

Let \(q^2=1\) and \((x,y,z)=(s_{12},s_{13},s_{23})\). The source has
positive squared denominators in the order of the seven internal fermions,
the tree fermion, and three virtual gluons. Use \(+i0\) on the virtual
amplitude and \(-i0\) on the tree. Repetitions are powers. With loop
measure \(d^d k/(i\pi^{d/2})\) the \((-i)^3\) from the virtual gluons
is absorbed. Remove the common \(e^{3i\pi\epsilon}\) phase after evaluating
the timelike loops. Multiply the resulting numerator over denominators by

\[
 \frac{2e^{4\gamma_E\epsilon}\cos(3\pi\epsilon)}
 {(d-2)\Gamma(1-\epsilon)}
 \frac{(xyz)^{-\epsilon}\,dx\,dy}{2q\cdot p_{\rm tag}} .
\]

The leading 2 includes interference. The full d-dimensional Born
normalization and detector are both in this expression.

## End-current projection

For \(R=p_1+p_3\), set \(R^2=1\) in each form factor. Denote by
\(X^\mu\) the chain preceding J through its last fermion propagator.
Modulo the outgoing quark equation the even gamma structures are
\(\gamma^\mu\not p_3\), \(p_1^\mu\) and \(p_3^\mu\).
The last vanishes against the gluon-transverse tree. The two projections are

\[
 T=\mathrm{tr}(\not p_1 X^\mu\gamma_\mu)
 -2\mathrm{tr}(\not p_1 X\cdot p_1\not p_3),\qquad
 W=\mathrm{tr}(\not p_1 X\cdot p_3\not p_3).
\]

Write \(\alpha=T/[2(2-d)]\), \(\beta=W/2\). These are the coefficients
of \(\gamma^\mu\not p_3\) and \(2p_1^\mu\). The tree has both coefficients
one. For a subset of diagrams W need not vanish. Restoring scale gives
\(y^{-1-3\epsilon}\). The tag weights after interference with the full
tree, before the common factor 2, are
\(2\alpha x/(x+y),0,4\beta x/[(d-2)(y+z)]\), each times
\(y^{-3\epsilon}\). With \(a=1-\epsilon,b=1-4\epsilon\), the two simplex
means in the Dirichlet density of parameters \((a,b,a)\) are
\(a/(a+b)\) and \(a/(a+b-1)\). Multiply by
\(\Gamma(a)^2\Gamma(b)/\Gamma(2a+b)\), the phase and MS factors above,
and 2 for charge conjugation.

The signed maps have keys `T` and `W`. A comma-delimited index vector
\(\nu\) multiplies \(I(\nu)=\int\prod D_j^{-\nu_j}\). Each `den` entry
is the six-vector defining a positive square in the source basis
\((p_1,p_2,p_3,k,l,m)\). The second component vanishes for the end-current
family. The `base` entry counts propagators before numerator cancellation.
The 12 independent squares include irreducible scalar products. Their
linear part in the loop products has determinant of absolute value one.
Independent matrix traces in dimensions four and six reproduce the signed
numerators for every T and W. The eight- and nine-line targets comprise
28,963 T and 14,216 W coefficients before identifying shared integrals.

## Integrated subsets

Split each word ending in a self energy immediately before J at its
**last irreducible insertion**. Write \(G_0=\Gamma(1+\epsilon)
\Gamma(1-\epsilon)^2/\Gamma(2-2\epsilon)\). Use the
[FORCER quark propagator](../../n4lo_cf4/propagator/dressing.json)
irreducible coefficients \(\Sigma_n\) with \(G_0^n\) restored.
Continuation of a self-energy ratio gives \((-R^2-i0)^{-n\epsilon}\).
For example the one-loop trace contracts to \((2-d)(\not R+\not k)\),
whose vector bubble is \((2-d)G_0/(2\epsilon)\) times the original
line. The three terms are \(V_2\Sigma_1,V_1\Sigma_2,V_0\Sigma_3\).
\(V_i\) is the complete i-loop chain before J. For \(V_1\) and \(V_2\)
the summed Ward projections vanish. The two-loop chain comes from
[vertex.json](../../n4lo_x31/vvr/vertex.json) by removing its integrated
phase and Dirichlet factors. Its ε¹ coefficient is needed because
\(\Sigma_1\) has a simple pole. The same input gives
\(\alpha_1=(d-8)G_0/(2\epsilon)\) by stripping its final one-loop
self energy, including a separate Ward check.

A second subset has one photon across G and i and j loops dressing its
two internal quark lines, with \(i+j=2\). Use the full propagator
coefficients \(c_i c_j G_0^{i+j}\). Put
\(u=k^2,v=(p_1+k)^2,w=(R+k)^2\). Terms containing u in the projected
numerators leave a scaleless integral at \(p_3^2=0\). FORM gives

\[
 \alpha=(d-6)v-2v^2+2w(1+v),\qquad
 \beta=(d-2)(v+v^2-vw).
\]

The denominator is \(uvw\), with extra factors
\((-v-i0)^{-i\epsilon}(-w-i0)^{-j\epsilon}\) from the dressings.
For \(v^r w^s\) the scalar simplex polynomial has only the product
of the first and last Feynman parameters. With \(N=1+i+j\) the integral
after removing the phase is

\[
 M_{rs}=
 \frac{\Gamma(1+N\epsilon-r-s)\Gamma(r+s-N\epsilon)
 \Gamma(r-(1+i)\epsilon)}
 {\Gamma(1+j\epsilon-s)\Gamma(1+r+s-(N+1)\epsilon)} .
\]

In particular the terms containing w survive when \(j>0\). The replay
checks both projections at \((i,j)=(1,0),(0,1)\) against the independent
X31 IBP reductions of ABBGAJ and AGBBAJ at generic d.

## Replay and checks

The [source manifest](manifest.json) records a SHA-256 digest of the raw
signed coefficients for every word, its charge partner, and the six row
lengths for GJ tags 1–3 then JG tags 1–3. There are 2,072 nonzero rows
(518, 518, 1,036 by tag), with 15,984,214 nonzero monomials. All 3,552
interference rows including zeros agree with direct spin matrices at
complex null momenta in dimensions 4 and 6. Charge conjugation is
checked coefficient by coefficient by swapping legs 1 and 2, reversing
the chain and tree, and negating and relabeling all three loop momenta.
Independent FORM traces of ABCJGABC and ABACBGCJ agree for every monomial.

The [source reader](../../../../scripts/lean/n4lo_x40/vvvr30/catalog.py)
exposes \(D_j\) and the numerator through `source(wd,word)`. Its
coefficient column has a common denominator 64 and multiplies d raised
to `d_power` and six entries of the `PAIRS` list indexed by `products`.
A pair of distinct indices denotes twice the scalar product, a repeated
index the squared momentum. The binary maps live in the scratch directory.
The data under version control suffice to regenerate them.

Use a fresh scratch directory with Python, NumPy, SymPy, FORM and a C++17
compiler. The full source and matrix checks took about seven minutes with
two generation workers. The integrated subsets and vertex projections
can be replayed separately from that generation.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
d=scripts/lean/n4lo_x40/vvvr30
r=results/lean/n4lo_x40/vvvr30
w=$(mktemp -d)
python3 -B "$d/reducible.py" | cmp - "$r/reducible.json"
python3 -B "$d/triangle.py" | cmp - "$r/triangle.json"
python3 -B "$d/summary.py" | cmp - "$r/partial.json"
python3 -B "$d/vertex.py" "$w/proj"
python3 -B "$d/vertex_check.py" "$w/proj" "$w/vertex.json.gz"
gzip -dc "$w/vertex.json.gz" > "$w/vertex.json"
gzip -dc "$r/vertex.json.gz" | cmp - "$w/vertex.json"
g++ -O3 -std=c++17 "$d/trace.cpp" -o "$w/trace"
python3 -B "$d/run.py" "$w" 2
python3 -B "$d/check.py" "$w"
python3 -B "$d/form_check.py" "$w"
python3 -B "$d/catalog.py" "$w" | cmp - "$r/manifest.json"
```
