# Two virtual loops against one in the three-parton cut

The [exact Laurent coefficients](../../../../results/lean/n4lo_x40/vvvr21/series.wl)
and [numerical evaluation](../../../../results/lean/n4lo_x40/vvvr21/series.numeric.wl)
give the complete bare \(C_F^4\) interference \(2\operatorname{Re}(M^{(2)}M^{(1)*})\)
in the three-parton contribution to \(B_4\). The files are keyed by powers
of \(e=\epsilon\) with no overall color or coupling factor. The
\(e^{-8},e^{-7}\) terms cancel exactly among the four integrated families.
The result begins with
\[
 -\frac{24}{e^6}-\frac{296}{e^5}
 +\frac{-1822+56\pi^2-576\zeta_3}{e^4}
 +\frac{-6155+1724\pi^2/3-268\pi^4/3-16\zeta_3}{e^3}.
\]
The first three nonzero coefficients pass the separate infrared check
below. The finite coefficient is approximately
\(-303704.73103079317745850844890326149050801683357\).
In the exact file \(H[a_1,\ldots,a_n]=G(a_1,\ldots,a_n;1)\) uses the
kernel \(dt/(t-a)\). The expression contains 1,441 distinct convergent
words after reduction through weight seven, including 1,426 words of
weight eight. The numerical check in `verify.wls` rereads the saved
result and moves the split point from \(1/2\) to \(9/20\), increasing
the Taylor depth from 200 to 290. All coefficients agree to better than
\(10^{-42}\) in absolute error.

The [bare source](../../../../results/lean/n4lo_x40/vvvr21/source.json.gz)
and [one-loop weights](../../../../results/lean/n4lo_x40/vvvr21/one.wl)
together give a signed generic-d integrand for the \(C_F^4\) coefficient
of the two-loop times one-loop contribution to \(B_4\).
The [finite vertex subset](../../../../results/lean/n4lo_x40/vvvr21/vertex.wl)
includes 20 of the 60 two-loop orderings. The subset is already contained
in the full integrand.

## Spin basis and detector

Use massless outgoing \(p_1,p_2,p_3\) for quark, antiquark and gluon, with
\(q=p_1+p_2+p_3\), \(q^2=1\), \((x,y,z)=(s_{12},s_{13},s_{23})\) and
\(t=(x+y,x+z,y+z)\). Use CDR, \(d=4-2e\), \(e=\epsilon\),
\(a=\alpha_s^{\overline{\rm MS}}(Q)/(4\pi)\) and the full Born rate.
Each virtual photon-like exchange contributes \(-ig_0^2\) times
\(d^d k/(2\pi)^d\). The two-loop amplitude is on the Feynman side.
The conjugate one-loop amplitude contributes the opposite phase.
An extra noncommuting generator brings a Casimir \(C_A\), a fermion
polarization insertion brings \(T_Fn_f\), and a closed vector current
has its own singlet charge. The pure color retains the full open-line
source with commuting generators.

Let \(M_i\) be the amplitude contracted with \(p_i\) in the current index.
The tree vectors \(M_1^{(0)},M_2^{(0)}\) between on-shell spinors are
\[
 E_1^\mu=\gamma^\mu-2p_1^\mu\not p_3/y,
 \qquad E_2^\mu=-\gamma^\mu+2p_2^\mu\not p_3/z.
\]
Both are gluon transverse. Their spin Gram matrix in the \(-g\) sum is
\(2x\bigl(\begin{smallmatrix}d-2&4-d\\4-d&d-2\end{smallmatrix}\bigr)\).
For one loop write \(M_i^{(1)}=R_{i1}E_1+R_{i2}E_2\).
Directly contracting [Garland et al., Eqs. (2.12)–(2.14)](https://arxiv.org/pdf/hep-ph/0206067)
gives the two rows in `garland.wls` for tags 1 and 2. Current conservation
sets \(M_3=-M_1-M_2\) for each **complete** amplitude.
The script reconstructs each of the three original seven-tensor CDR Gram
matrices and verifies the full weighted one-loop square. The color
coefficient of \(1/N_c\) converts to \(C_F\) by \(-2\), and changing
the expansion from \(\alpha_s/(2\pi)\) to \(a\) supplies 2. Thus
the one-loop abelian coefficient is \(-4\) times the inverse-color row.
The [one-loop square](../../n4lo_x31/vvstar/) includes this last factor
as 4 in its squared prefactor.

For the two-loop amplitude compute only
\(T_{1j}=\langle M_1^{(2)},E_j\rangle\), \(j=1,2\).
After summing tags, the terms containing \(M_2^{(2)}\) give an identical
integral under quark-antiquark exchange. Thus the amplitude product is
\[
 2\sum_{j=1}^2\frac{T_{1j}}{t_1}\,
 \left(R_{1j}-\frac{t_1}{t_3}R_{3j}\right)^*
\]
under the full simplex integral. The factor 2 here is distinct from the
twice-real-part interference. This reduction removes the need for a
two-loop tensor inversion or a four-dimensional helicity assumption.

## Literal source and common multiplier

`source21.py` enumerates all [60 abelian orderings](../../n4lo_x31/vvr/README.md)
and projects against GJ with tree tag 1 and JG with tree tag 2.
The current on the two-loop side always has tag 1. GJ and JG in `id`
tell which of the two projections is taken. The `colors` key carries
T11 or T12 with integer 8 denoting unit weight in the shared reduction
interface. Each projection has 50 nonzero rows. The ten vanishing words
start in J and have adjacent on-shell slashes. `traces.py` checks both
sets of 50 traces directly with explicit Clifford matrices and \(E_1,E_2\)
at integer complex null kinematics in both four and six dimensions.

In `source.json.gz`, integrate `num` divided by \(t_1\) and all eight
positive squares in `den`. Their momentum basis is \((p_1,p_2,p_3,k,l)\).
The first five denominators are the open-line fermions, the sixth is
the tree denominator already needed for \(E_j\), and the last two are
the exchanged gluons. Use \(+i0\) for the two-loop amplitude. The
polynomial variables \(h_1,h_2,h_{12}\) are \(k^2,l^2,2k\cdot l\) and
\(a_i,b_i,c_i\) denote \(2(p_1,p_2,p_3)\cdot(k,l)_i\).
Multiply by row \(j\) of `one.wl` acting on the vector
\[
 U=(1,x^{-e},y^{-e},z^{-e},F_x,F_y,F_z),\qquad
 F_x=y^{-e}L(-x/z)+z^{-e}L(-x/y)-L(-x/(yz)),
 \quad L(t)=\sum_{n\ge1}e^n\operatorname{Li}_n(t)
\]
and its cyclic images. `one.wl` includes the relative \(t_1/t_3\)
weight from the preceding formula. External permutations during the
two-loop reduction act on this row and on \(U\) together.

In the [two-loop scalar convention](../../n4lo_x31/vvr/README.md#two-loop-reduction-of-all-40-remaining-current-positions)
of the [Magerya and Pikelner tables](https://arxiv.org/pdf/1910.07522),
the common multiplier including both factors of 2 is
\[
 -\frac{4 e^{4\gamma_E e}\cos(\pi e)}
 {(d-2)\,\Gamma(1-e)^4\,e^2(1-2e)}
 \left[\frac{\Gamma(1+e)\Gamma(1-e)^3}{\Gamma(1-2e)}\right]^3
 (xyz)^{-e}\,dx\,dy .
\]
The minus sign comes from stripping \((-i)^2\) on the two-loop side.
The one-loop weight already includes the one-loop sign. The cosine is
the real part of \(\exp(2i\pi e)\exp(-i\pi e)\).

## First integrated subset

For J last the [projected vertex](../../n4lo_x31/vvr/README.md#one-scale-vertex)
is proportional to \(\gamma^\mu\not p_3/y\) up to a longitudinal gluon term,
with scalar coefficient \(C(e)y^{-2e}\) in the one-scale convention.
Only tag 1 survives. The conjugate ordering J first doubles the result.
For this subset evaluate the physical tags directly. The interference uses
\(2x(R_{11}+e R_{12}/(1-e))/t_1\).
In the canonical system this adds \(-2\) times the identity to the
\(d\log y\) residue. The one-scale masters used in `vertex.wls` include
the two-loop sign and leave one power of the bracket in the preceding
formula. Their required orders for \(C(e)\) through \(e^2\) are
\(2,4,3,0\), respectively, in the abelian vertex ordering.

The integrated poles start at \(-8/e^4-(128+2\pi^2)/e^3\).
As a separate check, multiply the earlier two-loop-times-tree poles
\(4/e^2+(54+\pi^2)/e\) by the abelian one-loop pole operator
\(-2/e^2+(-3+2\log x)/e\). The vertex tree-weighted mean of
\(\log x\) is \(-1\), giving the same two leading poles. The finite
coefficient of this subset is
\[
 -\frac{64527}2+\frac{5225}{12}\pi^2-\frac{2527}{45}\pi^4
 -\frac{229}{45}\pi^6+\frac{14621}3\zeta_3+1076\pi^2\zeta_3
 -192\zeta_3^2-24612\zeta_5.
\]

## Replay of the source and vertex subset

The following runs FORM and Wolfram 15, with the same Garland export and
alternating-sum relations as the three-loop calculation.

```sh
d=scripts/lean/n4lo_x40/vvvr21
w=local/cache/n4lo_x40/vvvr21
bash "$d/replay-subset.sh" "$w/replay"
```

The decompressed source SHA-256 is
`2000f8584cfd3e52d438791aee159f8555e20c6107c30d02fcec1e73c1f8c73f`.

## Full interference through scalar masters

`ibp.sh` reuses the [abelian](../../n4lo_x31/vvr/) and
[remaining-color](../../n4lo_x31/vvr_color/) two-loop Kira reductions.
It requests 3 new targets among 3,147 and closes 2 further right-hand
sides. The finite-field routing test covers every source row. The twelve
blocks in `two.wl` correspond to the six permutations of \(p_1,p_2,p_3\)
and the two projections, with \(T_{1j}/t_1\) in the order PA1–18, NA1–22,
NB1–29, then the two factorized PE entries. Each block is transformed
to the published scalar basis with an exact inverse check. The tensor has
515 nonzero coefficients before the one-loop weights are applied.
`project.wls` changes each two-loop family to its canonical basis, with
the conjugate master vector as the fast index. `merge.wls` combines
14 shared PA and NA entries after checking both their differential
equations and boundary constants.

The [independent helicity test](../../n4lo_x31/vvr_color_integration/)
uses the vector amplitudes of [Gehrmann et al.](https://arxiv.org/abs/2306.10170).
With their UV subtraction removed, take \(-2\) times the \(1/N_c\) coefficient
at one loop and 4 times the \(1/N_c^2\) coefficient at two loops, both in
the \(a\) convention. `check.wls` contracts the two complex helicity
components with the CDR Gram matrix and sums all tags. At six permutations
of \((9,10,11)/30\), the sum agrees with the Kira construction to over
48 decimal places at each power from \(e^{-6}\) through \(e^{-2}\).
This is the common expansion range given the one-loop helicities through
\(e^2\). The check omits the Born denominator, the overall interference
factor 2 and the phase-space measure on both sides.

## Scalar boundary at weight eight

The canonical change of basis lowers the available order of six constants
in the ancillary expansions. They occur in the regularized origin value
\(C\) of the two-loop systems in canonical slots PA17, NA18, NA19, NA22,
NB22 and NB27. They are recovered from the absence of discontinuities
at \(x,y,z=1\), as in [Magerya and Pikelner, §4.2](https://arxiv.org/pdf/1910.07522).
No projected coefficient enters these equations.

Let \(M_v\) be the scalar residue of \(d\log v\), and let \(A(a,b)\)
transport a tangential value from 0 to 1 with residues \(a,b\) at 0 and
1. Use regularized GPLs over \(\{0,1\}\). Write \(R(m)=\exp(i\pi e m)\).
At \(x\to1\), take \(y=-u z\) with small \(z\). The logarithm at
\(u=1\) must vanish, giving
\[
 M_{1-x} A(M_y,M_{1-x}) R(M_y) C=0.
\]
For \(z\to1\) use the successive coordinates \(z\), \(y/(1-z)\), and
\((1-z)/y\), continuing across \(x=0\). The second equation is
\[
 M_{1-z} A(M_x,M_{1-z}) R(M_x)
 A(M_y,M_x) A(M_z+M_{1-x},M_x+M_{1-z}) C=0.
\]
Interchange \(y,z\) and replace \(C\) by \(A(M_y,M_z) C\) for the third.
The difference of the two continuation directions divided by \(2i\pi e\)
gives the same equations with \(R(m)\) replaced by
\(\sin(\pi e m)/(\pi e)\). This avoids any unknown weight-nine real
part. `consistency.wls` verifies the full ranks 1, 3 and 2 and all
residuals in the three systems. As a separate check, solving for these
constants from the allowed collinear exponents at the two endpoints and
the soft corner gave the same six values.

`product.wls` forms a Kronecker sum of the canonical residues. The
dimensions are 126, 154, 203 and 28. The one-loop factor at the
regularized origin is
\((1,1,1,1,1-\pi e/\sin(\pi e),0,0)\).
The definition of \(U\) leaves \(1/[e^2(1-2e)]\) outside this factor.
The [phase integration](../../n4lo_x31/vvr_integration/) first uses
\(r=y+z\) and \(0<y<r\) with the four poles \(0,1,r,r-1\), then integrates
over \(0<r<1\) with alphabet \(0,1,2\). The product residue spectrum
requires a larger annihilating polynomial for the endpoint test.
`boundary.sh` checks the product against
\(\prod_{k=1}^9(M+kI)^4\), which excludes every nonnegative exponent.
The same test with the smaller three-loop polynomial fails in this system.

## Full replay

The four input caches are the abelian and colored two-loop reductions,
the canonical systems produced by `n4lo_x31/vvr_integration` and the
helicity checks from `n4lo_x31/vvr_color_integration`. The first cache
also supplies the ancillary `anc/1to3` directory.

```sh
bash "$d/replay.sh" "$w/full" "$abelian" "$colored" "$canonical" "$helicity"
```

## Reduction of the two phase variables

For a canonical vector \(U\) with
\(\partial_s U=e\sum_i M_i U/(s-a_i)\), write \(f_k\) for each
Laurent coefficient of the rational integrand row after removing its
leading power. Start with \(P_{-1}=0\) and decompose
\[
 f_k(s)-\sum_i \frac{P_{k-1}(s)M_i}{s-a_i}
   =P'_k(s)+\sum_i\frac{J_{ik}}{s-a_i}.
\]
Ordinary partial fractions give \(P_k\) by integrating polynomial terms
and poles of order at least two. The total derivatives
\(\partial_s(P_k U)\) integrate to zero by dimensional continuation.
At fixed \(r=y+z\) the first application gives the four \(y\) residues
as rational rows in \(r\). A second application to the stacked rows gives
three constant rows for each Laurent power. Both applications preserve
the expansion depth. The one factor of \(e^{-1}\) from each endpoint
and \(e^{-2}\) from the conjugate one-loop amplitude require
\(4-p-\ell\) orders beyond the leading product, with \(p\) the initial
rational valuation and \(\ell\) the two-loop scalar valuation. All four
families need eight orders.

`fast.wls` uses a sparse product basis of principal parts and polynomials
to perform this recurrence with rational matrices. It checks the images
of all monomials at two rational points. The outer basis contains extra
powers, and the script verifies that coefficients at the truncation edge
are zero. In PE the original rational primitive method in `reduce.wls`,
which keeps \(e\) exact during the inner reduction, reproduces every one
of the \(9\times3\times112\) entries. `evaluate.wls` then integrates the
logarithmic forms by the outer differential equation. In `sum.wls`,
\(H[a_1,\dots,a_n]\) means \(G(a_1,\dots,a_n;1)\) with kernel
\(dt/(t-a)\). Any surviving words have neither initial 1 nor final 0.
The script independently evaluates the unreduced and reduced GPL
expressions by splitting the integration path at \(1/2\).

## Independent pole prediction

In the abelian color the pole operator is
\(f=-2/e^2+(-3+2\log x)/e\), with the timelike phase stripped.
Let \(V\) denote the bare three-loop VVR coefficient. Through order
\(e^{-4}\), the combination of the new interference and \(3V/e^2\)
is the integral against the exact tree weight of
\[
  \cos(\pi e)f^3+\frac3{e^2}\cos(2\pi e)f^2 .
\]
Indeed, a finite one-loop hard term enters the two products with
coefficients \(3 f^2\) and \(6 f/e^2\), whose leading terms cancel.
The finite two-loop term first contributes at \(e^{-2}\). The tree
weight integrates to
\(3+35e/2+(293-7\pi^2)e^2/4+O(e^3)\). Its leading moments with
\(\log x\) and \(\log^2 x\) are \(-2\) and \(5/2\), respectively.
The coefficient of \(\log x\) in the combination starts only at
\(e^{-4}\), so these moments suffice. Subtracting the independently
computed \(3V/e^2\), `poles.wls` predicts
\[
 -\frac{24}{e^6}-\frac{296}{e^5}
 +\frac{-1822+56\pi^2-576\zeta_3}{e^4}+O(e^{-3}).
\]
