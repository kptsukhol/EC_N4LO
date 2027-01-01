# Six-particle groups with five distinct invariant masses

The [signed sources](../trace/README.md) have 54 groups with this pattern,
three squared masses and two simple masses in addition to \(x_1\).
The [maps](maps.json) use the original [gluon](../gluon/README.md)
and [exchange](../exchange/README.md) conventions. Eight groups vanish
in the trace. The [combined result](axis.json) for 40 of the 46 nonzero
groups, including the common \(V_6/(d-2)\), is
\[
 [B_4^{6,\mathrm{partial}}]_{C_F^4}
 =-\frac6{\epsilon^3}-\frac{425}{3\epsilon^2}
 +\frac{74\pi^2/3-5800/3}{\epsilon}
 -\frac{60791}{3}+566\zeta_3+\frac{5293}{9}\pi^2+O(\epsilon).
\]
This is a gauge-dependent subset of the bare cut. It excludes both the
[four-gluon diagonals](../diagonal/README.md) and the seven-term check in
the [eight-mass pilot](../README.md). The six conditional integrals below
are evaluated in the [completed 54-group sum](../cross/README.md).

## Nested moments and inclusive masters

The [first split](status.json) records the method and number of nested
pieces. Seven groups admit a tag-to-singleton edge. Nine others allow
the exact identity \(N=s_L P+s_R Q\) with \(s_L,s_R\) the two simple
propagators. Both pinches have nested or disjoint denominators. Apply the
[five-body recursion](../../../n4lo_x31/rrr/README.md) to these 16 groups
with a sixth leaf. The [remaining partition](plan.json) separates the
three ways to remove spectator particles and seven root crossings.

For \(q=P+R\), with \(P\) containing the tag, set \(t=P^2\), \(u=R^2\),
\(z=P\cdot p_1/(q\cdot p_1)\), and \(q^2=1\). The following factors
multiply normalized inclusive phase averages. The particle counts of
\(P,R\) determine the joint beta moments of \(t,u,z\).

| Label | Count | Split | Factor | Source simplification |
|---|---:|---|---|---|
| five | 17 | 5+1 | \(\langle t^{-3}(1-z)\rangle\) | The numerator is \(s_{16}\) times an inner polynomial, so \(s_{16}/x_1=1-z\). |
| four | 4 | 4+2 | \(\langle t^{-2}u^{-1}(1-z)\rangle/2\) | Divide out \(s_{16}s_{56}\) and average 6 over 56. |
| pair | 2 | 2+4 | \(\langle u^{-3}(1-z)\rangle/2\) | Cancel \(s_{12}^2\). Each remaining term has one \(s_{1i}\), which averages to \(x_1(1-z)\sum_{j\in R}s_{ij}/(2u)\). |

For either four-body inner average insert a fifth massless spectator.
A function homogeneous of degree \(j\) in the inner invariants acquires
a factor \((3h)_j/(5h)_j\), \(h=1-\epsilon\). Divide this factor out
at \(j=-2,-3\), respectively. The same five-particle tangent IBP now
reduces all three sums. [Generic-d coefficients](integrated.json)
multiply the [normalized inclusive masters](../../../n4lo_x31/catalog/README.md)
before multiplication by \(V_6/(d-2)\). The required expansion depth
follows from the coefficient of each master. The 39-group sum is already
included in the 40-group result above.

## Tag at the common leg

Index 39 in the sorted, zero-based list of 54 keys has \(A=23\),
\(B=1\), \(C=456\), and \(q=A+B+C\). Along the null direction \(B\) let
\[
 R=2q\cdot B,\quad \eta=\frac{A\cdot B}{q\cdot B},\quad
 U=A^2/\eta,\quad V=C^2/(1-\eta),\quad W=1-R-U-V .
\]
Indeed \(1-R=(A+C)^2\) has the beta distribution with parameters
\(4h,2h\). Splitting \(A+C\) along \(B\) gives independent
\(\eta\sim\mathrm{Beta}(2h,3h)\) and
\((U,V,W)/(1-R)\sim\mathrm{Dirichlet}(h,2h,h)\).
Consequently \((U,V,W,R)\sim\mathrm{Dirichlet}(h,2h,h,2h)\).
The simple masses are \(\eta(U+R)\) and \((1-\eta)(V+R)\).
Averaging the internal decays and \(s_{45}/C^2\) gives the normalized
integral before the Born divisor
\[
 \frac{8(d-3)(d-2)^3}{d-4}
 \left\langle\frac{RW}{\eta(1-\eta)^2 UV^2(U+R)(V+R)}\right\rangle .
\]
Shift the Dirichlet indices by \((-1,-2,1,1)\), remove the scale
\(S=U+V+R\), and expand both simple factors on the unit simplex.
With \(a=h-1\), \(b=2h-2\), \(c=2h+1\), \(D=a+b+c\), summing the
second index by Gauss gives
\[
 F=\sum_{i,j\ge0}\frac{(a)_i(b)_j}{(D)_{i+j}}
 =\frac{D-1}{a+c-1}\,{}_3F_2(1,a,a+c-1;D-1,a+c;1).
\]
The [calculation](../../../../../scripts/lean/n4lo_x40/six/near/axis.py)
expands the summand through cubic order. For \(i\ge1\) the leading
weight is \(-2\epsilon/[i(i+1)(i+2)]\). Shifting partial fractions
leaves telescoping sums and \(\sum H_i/i^2=2\zeta_3\). The rational
factor multiplying \(F\), its series and the individual bare result
are in [axis.json](axis.json).

## Six remaining groups

The [conditional numerators](central.json) retain the direction of the
tag in \(A\). Write \(X_A=2p_1\cdot A/A^2\), \(n=p_1/X_A\).
The code labels each cluster by \(\sum_{i\in A}2^{i-1}\).

| Sorted indices | A | B | C | Masks |
|---|---|---|---|---|
| 0, 30, 41 | 1234 | 5 | 6 | 15, 16, 32 |
| 3, 33 | 123 | 4 | 56 | 7, 8, 48 |
| 11 | 12 | 3 | 456 | 3, 4, 56 |

Here \(m[i]\) is the cluster mass squared, \(s[i,j]\) twice the
scalar product, and mask 1 denotes \(n\). At a tagged split \(q'=a+b\)
put \(u=a^2/q'^2,\ v=b^2/q'^2,\ z=a\cdot p_1/(q'\cdot p_1)\).
Then \(n_a=(u/z)n_{q'}\) and
\(a=zq'+(1+u-v-2z)n_{q'}+t_\perp\), with \(t_\perp\) transverse to
\(q'\) and \(n_{q'}\). Average this vector in \(d-2\) transverse
dimensions and perform the nested moments. The result already
includes all squared propagators and \(1/X_A\). It must still be
divided by
\[
 (2q\cdot n)(A+B)^2(B+C)^2
\]
and averaged over \(A,B,C\) and the isotropic direction of \(n\) in
the rest frame of \(A\), then multiplied by \(V_6/(d-2)\).

## Verification and replay

The [direct sample](sample.json) uses 98,304 unweighted events in
\(d=12\). All five integrated blocks agree with the reductions within
1.93 estimated standard errors. The [paired check](central_sample.json)
compares each of the six conditional projections to its original
numerator with all denominators on the same number of events. Each
difference is below 0.40 estimated standard errors. These tests use
the original FORM traces and omit the common Born and volume factor.

Run from the checkout root with the existing x31 catalog files.
The direct FORM replay uses small batches of three groups and takes
about ten seconds for the source. The [full trace check](../trace/README.md)
compares those polynomials to the shared fast generator.

~~~bash
bash scripts/lean/n4lo_x40/six/near/replay.sh "$(mktemp -d)/near"
~~~
