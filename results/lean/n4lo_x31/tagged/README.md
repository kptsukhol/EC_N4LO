# Tagged scalar moments for the dimensional energy detector

The [replay](../../../../scripts/lean/n4lo_x31/tagged/) integrates the one-based
rows in [Magerya and Fekésházy, Appendix A](https://arxiv.org/pdf/2503.19837)
from [Zenodo 15079434](https://doi.org/10.5281/zenodo.15079434). Write
\(I_i(x)\) for their dimensionless function at \(q^2=1\), with
\(x=2q\cdot p_{\rm tag}\). The measure is divided by \(\mathrm{PS}_n\) and
\(5-n\) copies of the timelike bubble in (A.2). The amplitude coefficient,
the factor 2 in \(1/(q\cdot p)=2/x\), conjugation, and the common physical
prefactor in [catalog](../catalog/README.md) are external.

| particles | inverse moments available | require polynomial moments | held back |
|---|---:|---:|---:|
| 5 | 250 | 45 | 3 |
| 4 | 242 | 31 | 4 |
| 3 | 82 | 9 | 5 |

These are scalar inputs. The counts include six rows with the small-x
projection below. The nominal stripped depth is \(6-n\), including one
extra order per virtual bubble. [Specific depths](../../../../scripts/lean/n4lo_x31/tagged/depths.txt)
override this for individual reductions. In particular 636 and 639 are
available through the finite term only. Their zero-exponent issue starts at
the next order. The [VA cut check](../charge/decay.md) covers
the ordinary moment of row 26 through ε³ and inverse moments of
27 and 334 through ε³ and ε⁵ respectively. Row 71 reaches ε⁴. Requests above the stored depth fail.

## Using the data

```python
from scripts.lean.n4lo_x31 import tagged
m = tagged.values(70, 1)  # {0: 36, 1: 99}
u = tagged.dx(70, 1)
```

The compressed JSON stores a Laurent coefficient dictionary per row,
with `depth` and `dx_depth` inclusive. A nonzero `shift` \(k\) means the
coefficient dictionary represents \(\int_0^1(1-x)^k I_i(x)\,dx/x\).
Use `tagged.values(i, through, inclusive)` in this case. The callback
`inclusive(j, through)` must return the equally normalized coefficients of
\(M_j=\int_0^1 x^j I_i(x)dx\). To recover the inverse moment, the reader adds

\[
 \sum_{j=0}^{k-1}(-1)^j {k\choose j+1} M_j .
\]

Kira's shifted denominator on a simple cut is \((q-p_{\rm tag})^2-1=-x\).
Its numerator to power \(j\) thus carries \((-1)^j\). For \(k=1\) we already
added \(M_0\) whenever a literal inclusive master or a different tagging of
the same scalar integral supplied it. In those rows `shift=0` and `via`
names the source. Row 398 uses the [separate IBP reduction](../catalog/dx398.json).
The build checked 152 integrated ordinary moments against independent inclusive
tables, coefficient by coefficient. The catalog's direct reductions also
supply higher orders of [125](../catalog/dx125.json) and [363](../catalog/dx363.json)
after exact agreement on the overlap. Rows [54](../catalog/dx54.json) and
[425](../catalog/dx425.json) match through ε³ including the change of
weight-eight basis for row 54.

The letters `b,c,d,e` in a symbol beginning with `g` mean \(-1,0,1,2\)
in a Goncharov polylogarithm at 1, in order. For example
\(\mathtt{gccedcb}=G(0,0,2,1,0,-1;1)\). These convergent constants occur
in the six projected rows. For \(0,\pm1\) letters the replay uses the
[Nikhef Euler-sum tables](https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/alldepth.html)
through weight nine. Here `ln2` is \(\log 2\), `z3` is \(\zeta(3)\), and
an `h` digit \(r\) encodes \(r-1\) zeros followed by \(-1\) at argument 1.
Thus \(h_{31}=G(0,0,-1,-1;1)\). Convert the catalog basis by

\[
 \zeta(5,3)=\frac{44638}{29925}\zeta(2)^4
 -\frac{500}{57}\zeta(3)\zeta(5)+\frac{1600}{171}h_{71}
 -\frac{320}{513}h_{53}.
\]

## Endpoint integration

For each rational factor use partial fractions. A simple pole prepends a
letter to the GPL. For every other integer power integrate by parts to
shorten the word. Evaluate the constant term at each cutoff, including
products of a rational pole with a positive Taylor order of a GPL.
This yields the finite part of the expanded table. The remaining contribution
comes from logarithmic primitives at finite ε. With \(t=x\) or \(1-x\),
the factored table supplies each local term. Its correction is

\[
 \int_0^1 t^{-1-a\epsilon}(\epsilon\log t)^j\,dt
 = -\frac{j!}{a^{j+1}\epsilon}.
\]

Taylor-expand the *opposite* endpoint power before extracting this residue.
For a potentially nonzero residue the calculator requires the factored
coefficients through one extra order.
The regularized GPL kernel is finite at \(x=1\), but a derivative can
produce \(\log(1-x)\). We therefore multiply by \((1-x)^k\) to ensure
that every such GPL multiplies at worst a simple pole. The replay rejects
any leftover logarithm in a residue or any uncancelled unregulated residue.

For rows 102, 106 and 157 the last residue is absent from the published
expansion. The [dotted triangle calculation](TRIANGLES.md) evaluates the
six required small-x coefficients separately through ε⁶. This completes
the inverse moment through ε⁵ for each row.

## Independent decay check of rows 99 and 100

Write \(a=-\epsilon,\ c=1+a,\ P=q-p_1\). The tag is 3.
The normalized decay \(q\to p_1+P\), \(P\to p_3+H\), \(H\to p_2+p_4\)
gives independent \(y=P^2\sim B(2c,2c)\) and
\(t=2P\cdot p_3/y\sim B(2c,c)\). The two rest-frame decay angles give
independent \(z,u\sim B(c,c)\), with
\[
x_3=t[y+(1-y)z],\qquad s_{12}=(1-y)(1-tz)u .
\]
Row 100 is the mean of \(1/(yx_3)\). The inverse power of y shifts
the distribution of \(1-y\) to \(B(2c,2c-1)\), so
\((1-y)(1-z)\sim B(c,3c-1)\) in the shifted measure. The result is
\(2(3c-1)(4c-1)/[(2c-1)(3c-2)]\), checked through ε⁵.

Row 99 is the mean of \(s_{12}^a/(y^2x_3)\). Integrating out
\(y,t,u\) leaves a density proportional to
\[
[z(1-z)]^a\,
{}_2F_1(-a,2c-1;3c-1;z)\,
{}_2F_1(1,2+3a;2+5a;1-z).
\]
The [numerical integration](../../../../scripts/lean/n4lo_x31/check_bubble_tags.py)
continues the Gauss functions to the nearer endpoint and integrates both
series on their respective half intervals. A Fourier projection on
\(|\epsilon|=1/32\) reproduces the six Laurent coefficients through ε³
within \(5\times10^{-56}\).

## Endpoint bounds for rows 42, 50, 101 and 104

These four-particle rows use the last recorded bulk orders, ε⁷ for
42 and 50 and ε⁵ for 101 and 104. The following bounds hold for real
\(-1/4<\epsilon<0\). Group the particles into a pair \(K\) containing
the tag and a pair \(J=q-K\). If \(u,v\) are the ordered light-cone
components of \(K\), then \(U=K^2=uv\), \(V=J^2=(1-u)(1-v)\).
The angular variables of the pair decays are independent beta variables
with parameters \((1-\epsilon,1-\epsilon)\). The tagged energy fraction
is \(v+(u-v)t\), so the phase density in \(du\,dv\,dx\) is proportional to

\[
 (u-v)[UV(x-v)(u-x)]^{-\epsilon},\qquad 0<v<x<u<1 .
\]

For 42 take \(K=p_1+p_2\), for 101 and 104 take \(K=p_3+p_4\),
and for 50 take \(K=p_1+p_3\) in the catalog routing. Except in 50 there
is one additional denominator \((q-p_j)^2\) for a particle in \(J\).
It is distributed as \(v+(u-v)t'\) for the other beta variable, so its
inverse mean is bounded by \(C/u\).

The virtual factor in 42 is a bounded bubble power \(V^{-\epsilon}\).
For 50 and 101 the triangle polynomial on \(a+b+c=1\) is
\(F=ab+acU+bcV\). Its power \(F^{-1-\epsilon}\) is at most
\((ab)^{-1-\epsilon}\), integrable on the simplex. Row 104 doubles
the propagator with parameter \(b\), giving \(bF^{-2-\epsilon}\).
The integral is bounded by \(C/V\). For \(b\ge1/2\) use
\(F\ge(a+cV)/2\) and rescale \(c\) by \(V\). For \(b<1/2\) use
\(F\ge b(a+cV)\ge b(a+V)/4\) and integrate over \(b,a\).

At \(x\to0\) use \(u-v\le u\) to absorb the inverse angular mean,
and integrate the remaining \((1-u)^{-1-\epsilon}\). The range of
\(v\) then gives \(I_i(x)=O(x)\). At \(x\to1\) use \(u-v\le1-v\)
to cancel one factor in \(1/V\). The \(u\) integral yields
\(I_i(x)=O((1-x)^{-\epsilon})\). Both bounds exclude a logarithmic
residue for the inverse moment uniformly in powers near ε zero.

## Endpoint bound for row 82

The scalar is \(1/(s_{245}s_{123}s_{1235})\) with tag 1. Its differential
table ends at ε³. To use that order, work in the rest frame of the four
spectators after rescaling them to unit total mass. Write \(U_S\) for a
subset mass squared in this frame and \(R_S=n\cdot P_S\) for its null
projection, with \(n^0=1\). The light-cone components of \(P_S\) are in
\([0,1]\) and their product is at least \(U_S\). Therefore
\(s_{1S}=(1-x)U_S+xR_S\ge U_S\), while \(s_{245}=(1-x)U_{245}\).

Cluster particles 235 into mass squared \(m=U_{235}\). In the cluster
frame the internal three-body fractions \(a=U_{23}/m\), \(b=U_{25}/m\),
\(1-a-b\) are Dirichlet with parameters \(1-\epsilon\). In the
spectator frame the energy fraction of particle 3 is at most its internal
fraction \(1-b\) because the cluster has maximal light-cone component
one. This gives \(U_{245}\ge b\). The scalar is thus bounded by
\(1/[(1-x)m^2ab]\). Its spectator integral converges at fixed real
\(\epsilon<0\) close to zero, since the cluster measure is proportional
to \(m^{1-2\epsilon}(1-m)^{1-2\epsilon}dm\).

Including the tagged phase space and inverse weight gives a bound
proportional to \(x^{-2\epsilon}(1-x)^{1-3\epsilon}\). Neither endpoint
has a logarithmic residue. Hence the expanded bulk determines the moment
through ε³. The replay checks the absence of a residue through every
available order in the factored table.

## Small-x projection and its checks

Six input rows contain a standalone branch with zero coefficient of ε
in its exponent at \(x=0\). Here is the physical reason to exclude that branch.
In the rest frame of the spectators take \(p_j=\sqrt{1-x}\,u_j\) and
\(p_{\rm tag}=x n/(2\sqrt{1-x})\), with the \(u_j\) summing to a unit timelike
vector and \(n=(1,\boldsymbol n)\) null. Every subset invariant then equals
\((1-x)U\) or \((1-x)U+xR\), with \(U,R\ge0\). The tagged measure
supplies \(x^{1-2\epsilon}\) times an analytic power of \(1-x\).
For a one-loop scalar with \(N\) propagators the Feynman simplex supplies
\(\mathcal F^{2-N-\epsilon}\) after the common timelike phase is removed.
Here \(\mathcal F\) is a positive sum of these invariants times products of
simplex coordinates. The massless spectator angular Jacobians also have
nonpositive ε slopes on vanishing Gram factors.

In a simultaneous resolution of the boundaries, let a local coordinate
have positive order \(m\) in \(x\). The tagged phase alone gives slope
\(-2\) in the resulting x power. The other dimension-dependent factors
subtract their nonnegative orders divided by \(m\), including
\(\operatorname{ord}\mathcal F/m\) for the virtual cut. Equivalently, at
large real dimension every positive denominator invariant is bounded below
by \(x\) times its value at \(x=1/2\) for small \(x\). The remaining
massless angular integrals converge at sufficiently large dimension and
the virtual simplex power becomes positive. After analytic continuation of
the overall loop gamma factor the small-x function therefore vanishes to
arbitrarily high order as the dimension increases. No fixed integer power
with zero ε slope is admissible.

In the factored representation the GPLs have no trailing zeros. At zero
they are analytic, so the separate powers \(x^{-a\epsilon}\), with possible
explicit logarithms, give distinct local monodromy eigenvalues at generic ε.
Integer Taylor shifts cannot mix them. The implementation checks that the
*whole* \(a=0\) sector at the required depth is a constant series times
\((1-x)^{-1-2\epsilon}\) for 383, 386 and 653 or
\((1-x)^{-2-4\epsilon}\) for 398, 408 and 462. It removes the same sector
from both the unexpanded endpoint terms and the expanded bulk. It then
integrates with \(k=1\), except for 398, 408 and 462 where \(k=2\) simplifies
the GPL basis. Those three rows restore \(2M_0-M_1\) using
[398](../catalog/x398.json), [408](../catalog/x408.json) and
[462](../tangent/462.json) for the new numerator.
The other three restore \(M_0\). This
projection assumes the remaining nonzero-slope sectors of the published
solution are correct. It does not refit any coefficient to a physical
observable. Rows with more complicated unresolved branches remain flagged.

Three additional checks probe that assumption.

* Reintegrating the projected functions for 383, 386 and 653 with weight
  one gives the independent tags 250, 330 and 445 through the stored
  orders. A second evaluation splits GPL paths at \(1/2\) and sums both
  convergent series with 240-bit arithmetic. Absolute differences are below
  \(10^{-55}\). This is a numerical consistency check of the projection.
* The four virtual rows also pass a separate comparison of
  \(\int(1-x)I_i(x)\,dx\) with \(M_0-M_1\), using direct Kira reductions for
  the first moments of [383](../catalog/x383.json), [386](../catalog/x386.json),
  [398](../catalog/x398.json) and [408](../catalog/x408.json). Differences
  are below \(10^{-55}\) through ε². The five-body row 462 passes the same check
  through ε¹ against its separate [IBP reduction](../tangent/462.json).
  These are checks of the differential
  solution before using the polynomial moments to assemble the inverse weight.
* For 398 and 408 let \(y=1-x\) and use the tag-first routing in the
  [catalog](../catalog/README.md). Write \(s_{ij}=yU_{ij}\) for spectator
  pairs and \(s_{1ij}\ge xR_{ij}\). Here \(R_{23}+R_{24}\ge1\).
  At fixed pair mass the angular variable in
  \(R_{ij}=U_{ij}+(1-U_{ij})t\) has a beta density with both parameters
  \(1-\epsilon\), giving a uniform bound on the mean inverse for
  \(-1/3<\epsilon<0\). Row 408 has external denominators
  \(s_{23}s_{24}s_{124}\) and the remaining triangle integral is bounded by
  \(\int_0^1 a^{-1-\epsilon} da\). For row 398 the external factors are
  \(s_{23}s_{124}\). The box polynomial divided by \(u(1-u)\) is
  \((1-b)y[a+(1-a)U_{23}]+b[a+(1-a)s_{123}]\).
  Integrating in \(b\) bounds the box by a constant times
  \(y^{-1-\epsilon}a^{-1-\epsilon}/s_{123}\) before the remaining
  \(a\) integration. Use
  \(1/(R_{23}R_{24})\le 1/R_{23}+1/R_{24}\).
  With the phase space this gives at most \(y^{-1-3\epsilon}\) for 398
  and \(y^{-1-2\epsilon}\) for 408. In both rows the rejected branch
  alone has coefficient \(96h_{31}\simeq8.42742447\) at ε⁰ multiplying
  \(y^{-2-4\epsilon}\). Grouping the retained terms by their large-x
  exponent gives double-pole coefficients below \(10^{-60}\) through ε³
  in the numerical check.

## Five-body cross-check independent of GPL integration

Row 70 is \(1/(s_{123}x_1)\) with a relabeling of the external momenta.
Cluster the first three particles into \(K\). Let \(U,V\) be its ordered
light-cone components in the source frame. The masses of the two clusters
are \(UV\) and \((1-U)(1-V)\) in squared units. Put \(c=1-\epsilon\).
The outer density is proportional to

\[
 (UV)^{a-1}[(1-U)(1-V)]^{b-1}(U-V)^{2c},\qquad
 a=2c-1,\quad b=c .
\]

The ratio of its Selberg normalization to the unweighted one with \(a+1\)
is \((3-4\epsilon)(4-5\epsilon)/[(1-2\epsilon)(2-3\epsilon)]\).
The energy fraction is the internal three-body fraction times
\(s=V+(U-V)z\), where \(z\) has beta parameters \((c,c)\).
Changing variables to \(UV/s\) and \((1-U)(1-V)/(1-s)\) gives a Dirichlet
density independent of \(s\), which has beta parameters \((a+c,b+c)\).
The internal fraction has beta parameters \((2c,c)\). Taking both inverse
means yields

\[
 \langle 1/(s_{123}x_1)\rangle
 =\frac{(3-4\epsilon)(4-5\epsilon)(3-5\epsilon)}
 {(1-2\epsilon)^2(1-3\epsilon)}
 =36+99\epsilon+O(\epsilon^2).
\]

## Replay

From the repository root run
`python3 -IB scripts/lean/n4lo_x31/tagged/check.py` for the stored controls.
To regenerate, first fetch the inputs described in [catalog](../catalog/README.md)
and have its ordinary and first-moment reductions and the row 462
first moment in place. Then use Python 3.11+ with SymPy and
python-flint and a C++20 compiler with GMP.

```sh
base=$PWD/scripts/lean/n4lo_x31/tagged
mkdir -p /tmp/x31-tagged
cd /tmp/x31-tagged
for file in values-4l.m factored-values-4l.m
do
  curl -fsSL "https://zenodo.org/api/records/15079434/files/$file.bz2/content" -o "$file.bz2"
  bzip2 -dk "$file.bz2"
done
for file in altlow.h alt7.prc.bz2 alt8.prc.bz2 alt9.prc.bz2
do
  curl -fsSL "https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/$file" -o "$file"
done
g++ -O3 -std=c++20 "$base/terms.cpp" -lgmpxx -lgmp -o terms
python3 -IB "$base/build.py"
```
