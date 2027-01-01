# Conditional projections for all 15 three-child roots

[conditional.json](conditional.json) gives the generic-dimensional integral
over the internal decays at fixed root momenta for each nonzero group with six
distinct invariant masses and three children at the root. The original signed
key is retained. Indices below are zero based in the sorted list of 237 keys.

Write the two simple root factors as \((A+B)^2\) and \((B+C)^2\). For a tag
inside \(A\) use \(X_A=2p_1\cdot A/A^2\), \(n=p_1/X_A\). When \(B=p_1\)
take \(n=B\). As in the [five-mass calculation](../../near/README.md),
a cluster label is the sum of \(2^{i-1}\) over its legs. The symbol `m` denotes
squared mass and `s` twice the scalar product, with label 1 reserved for \(n\).
Each expression already includes both squared masses, both internal simple
masses and the inverse tag fraction when applicable. Divide it by
\[
 (2q\cdot n)(A+B)^2(B+C)^2
\]
before averaging over the root and the remaining tag direction. Multiply by
\(V_6/(d-2)\) once. These files omit the root integration and common factor.

| Indices | A | B | C |
|---|---|---|---|
| 11, 12, 56, 57, 112, 113, 166, 194 | 1234 | 5 | 6 |
| 62, 63 | 123 | 4 | 56 |
| 40 | 12 | 3 | 456 |
| 146, 147, 148 | 2 | 1 | 3456 |
| 192 | 23 | 1 | 456 |

## Derivation

For indices 40, 56, 57, 62, 63, 148, 192 and 194 the signed numerator is
exactly \(s_L P+s_R Q\), with \(s_L,s_R\) the two internal simple masses.
After cancellation each term has a binary tree of internal propagators.
[nested.json](nested.json) uses the tagged and untagged angular projections
and joint beta moments from the five-mass calculation, with one internal
propagator to power one.

For the other seven groups a single four-particle cluster \(H\) contains all
the internal propagators. Fix its mass to unity and hold every internal
scalar product fixed. For vectors \(p_i\) write
\(S_i=2H\cdot p_i\), \(a_i=2n\cdot p_i\) for the tagged cluster. Twice the
scalar product of their parallel projections is
\[
 D_{ij}=a_iS_j+a_jS_i-2a_i a_j
\]
for a tagged cluster, and \(D_{ij}=S_iS_j/2\) when the tag lies outside.
For internal indices \(i,j\) and external indices \(b,c\) rotational averaging
gives
\[
 \langle s_{ib}\rangle=D_{ib},\qquad
 \operatorname{Cov}(s_{ib},s_{jc})=
 (s_{ij}-D_{ij})(s_{bc}-D_{bc})/N,
\]
where \(N=d-2\) or \(d-1\), respectively. Odd transverse moments vanish.
The [projection](../../../../../../scripts/lean/n4lo_x40/six/m6/ternary/project.wls)
checks the maximum rank of three and the polynomial factorization for each
full signed numerator after averaging. In particular, inverse powers of
\(X_A\) cancel before the scalar reduction.

[scalar.json](scalar.json) contains the seven coefficients. For the tagged
cluster each multiplies the common numerator of the five-mass calculation
with \(C^2=0\), normalized to coefficient \(-4\) for
\(A^2(2n\cdot B)(2n\cdot C)\), divided by \((A^2)^3\).
For 146 and 147 each multiplies
\[
 \frac{s_{12}(C^2s_{12}-s_{1C}s_{2C})}{(C^2)^3}.
\]
Restore the inner scalar numerator to degree four in invariants. Its ratio
to the four powers of internal propagators inside \(H\) is then homogeneous
of degree zero. Adding a fifth massless spectator preserves this normalized
average exactly. The five-body tangent IBP reduces to the unit average and
one [inclusive master](../../../../n4lo_x31/catalog/README.md),
\(R7=\mathrm{RRRR}[7]=\langle1/(s_{123}s_{124})\rangle_5\).
Only entries 146 and 166 contain this master and their coefficients carry
\(d-4\). In the catalog convention its leading term is \(72(\zeta_2-1)\).

## Checks and replay

The [paired check](sample.json) uses 131,072 uniform events in \(d=12\).
It compares each complete signed six-body integrand with the projected
expression divided by its remaining three factors. The largest discrepancy
is 2.11 standard errors or less. The five-body sample gives
\(R7=13.2484\pm0.0186\). Independently, removing momentum 5 contributes
\(24\cdot23/(14\cdot13)\). In the remaining four-body decay use
\(s_{12}=uv\), \(s_{34}=(1-u)(1-v)\) with \(0<v<u<1\), and
\(s_{123}=v+(u-v)t\), \(s_{124}=u-(u-v)t\). The normalized density is
proportional to \([uv(1-u)(1-v)t(1-t)]^4(u-v)^{10}\). Gauss quadrature
with 32 and 48 points per axis gives \(R7=13.265320302918\).

Run after generating `m6/source.json` from the four signed shards. Choose
an unused sibling directory for the intermediate files.

~~~bash
bash scripts/lean/n4lo_x40/six/m6/ternary/replay.sh local/cache/n4lo_x40/m6/test-ternary
~~~
