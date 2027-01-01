# Physical detector slope X31

The calculation follows [the task](../../../tasks/lean/N4LO_X31.md). Use
CDR, tr 1 = 4, q² = μ² = 1, a = αs/(4π) in MS-bar, f = TF nf, and the
full d-dimensional Born rate throughout. In the JSON, e denotes ε and zn
denotes ζ(n).

## Complete analytic result

The [seven color coefficients](X31.json) give the physical slope in
$X=1-(3-2\epsilon)L/R$. Read each column as the sum of the listed
constants times the rational entries. Multiply the column by its color
monomial and sum the columns. Here $F=C_F$, $A=C_A$, $f=T_F n_f$, and
the vector singlet is

$$S=\frac{d^{abc}d^{abc}}{N_c}
\frac{(\operatorname{tr}Q)^2}{\operatorname{tr}(Q^2)}.$$

For the convention $D_F=d^{abc}d^{abc}/(16N_c)$ multiply the S
coefficient by 16 and keep the same flavor ratio.

| Term | FFF | FFA | FAA |
|---|---:|---:|---:|
| $1$ | -136649/450 | 7918123/225 | -410916323/4500 |
| $\zeta_{2}$ | 42204/5 | 527739/50 | -8145/2 |
| $\zeta_{3}$ | 112078/75 | 43544/75 | 4714222/375 |
| $\zeta_{2}^{2}$ | -349292/25 | 512968/75 | 55579/15 |
| $\zeta_{2} \zeta_{3}$ | 22608/5 | -546976/25 | 40112/5 |
| $\zeta_{5}$ | 28036/5 | -140508/5 | 75688/5 |
| $\zeta_{2}^{3}$ | 12288/7 | 415504/175 | -133928/175 |
| $\zeta_{3}^{2}$ | -912 | 17592/5 | -4824/5 |
| Decimal sum | -1177.21851989082 | 15008.8285163728 | -46117.6465853222 |

| Term | FFf | FAf | Fff | S |
|---|---:|---:|---:|---:|
| $1$ | -1794943/225 | 144585371/2250 | -2266256/225 | -74698/225 |
| $\zeta_{2}$ | -31748/5 | -5324/3 | 4936/3 | -3332/5 |
| $\zeta_{3}$ | -200576/75 | 18104/125 | -19648/25 | -56939/75 |
| $\zeta_{2}^{2}$ | 45752/15 | -211366/75 | -1728/5 | -74/25 |
| $\zeta_{2} \zeta_{3}$ | 21376/5 | -6256/5 | 0 | 312/5 |
| $\zeta_{5}$ | 32816/5 | -32532/5 | 0 | -312/5 |
| $\zeta_{2}^{3}$ | -223808/175 | -2176/175 | 0 | 72616/175 |
| $\zeta_{3}^{2}$ | -864 | -288 | 0 | 354 |
| Decimal sum | -5065.57018526788 | 44197.3507547567 | -9245.63187282555 | 68.3031982680603 |

The [assembly file](X31.json) gives the individual bare cuts, their sum,
the coupling counterterm, the renormalized numerator, the rate correction,
the normalized longitudinal fraction and both $X_{30}$ and $X_{31}$.
Each column is pole-free after coupling renormalization. The finite terms
agree with [the previous calculation](../../../docs/one_point_ec_n3lo_complete.tex#L947-L962).
The endpoint projection for [six tagged rows](tagged/README.md#small-x-projection-and-its-checks)
assumes the other branches of those tables are correct.

Use Python with python-flint, SymPy and mpmath. To repeat the assembly
from the seven stored sets of bare cuts, run the following from the
checkout root. This needs no external data.

~~~sh
python3 -B scripts/lean/n4lo_x31/colors.py
~~~

To recompute all master sums and load the three-parton integrations,
first obtain the inclusive RRRR.d4 and VRRR.d4 tables from the
[Magerya and Pikelner archive](https://arxiv.org/src/1910.07522v1)
under `/tmp/x31-catalog/anc` as in [the catalog](catalog/README.md).
Then run the following without launching Kira.

~~~sh
python3 -B scripts/lean/n4lo_x31/colors.py all | diff - results/lean/n4lo_x31/X31.json
~~~

An independent Wolfram 15 calculation re-expanded the saved four- and
five-body weights, checked the virtual subtotals, substituted the bare
coupling and divided the series by the rate. It reproduced all poles,
finite coefficients and slopes exactly. This check shares the scalar
reductions and endpoint identities. It did not regenerate the amplitudes.

## Pure CF³ result

The [four cut sums and assembly](CF3.json) give

\[
\begin{aligned}
[X_{31}]_{C_F^3}={}&
-\frac{136649}{450}+\frac{42204}{5}\zeta_2
+\frac{112078}{75}\zeta_3-\frac{349292}{25}\zeta_2^2\\
&+\frac{22608}{5}\zeta_2\zeta_3+\frac{28036}{5}\zeta_5
+\frac{12288}{7}\zeta_2^3-912\zeta_3^2\\
={}&-1177.21851989082313033839644402937718\ldots .
\end{aligned}
\]

The leading pole coefficients at ε⁻⁴ in RRR, VRR, VVR and VV*R are
24, −48, 12 and 12. The [replay](../../../scripts/lean/n4lo_x31/finish.py)
sums every Laurent coefficient including all deeper poles introduced
by reduction. Every pole cancels identically before rate division.
The finite terms are

\[
[L_{3,0}]_{C_F^3}=-541/10-2864\zeta_3/5+736\zeta_5,\qquad
[X_{30}]_{C_F^3}=3/10+8592\zeta_3/5-2208\zeta_5.
\]

They agree with [Riembau and Son, eqs. 9–10](https://arxiv.org/pdf/2509.02669)
after converting their coupling to 2a and with the
[earlier computation](../../../docs/NNNLO_CF3_COMPLETE.md).
No pole or finite benchmark fixes a master or amplitude. At order ε¹
the mixed GPLs in RRR and VRR cancel exactly. The complete sum also
eliminates log 2 and alternating Euler sums. The result uses the
[documented endpoint projection](tagged/README.md) for six rows and
assumes the remaining branches of those scalar tables are correct.

### Lightweight replay

Use the four-loop data in [catalog](catalog/README.md) with Python,
SymPy, mpmath and python-flint. The local interpreter is
/home/anjie/programs/venvs/top-eeec-v3/bin/python. From the repository
root the following recomputes the five- and four-parton master sums,
loads the independent three-parton integrations and checks the poles,
finite terms and rate division.

~~~sh
python3 -B scripts/lean/n4lo_x31/finish.py | diff - results/lean/n4lo_x31/CF3.json
~~~

## N³LO cut coverage

| Cut | Analytic coverage for the first color |
| --- | --- |
| [RRR](rrr/README.md) | [Complete bare cut](tangent/README.md) through ε¹ from all 705 groups. |
| [VRR](vrr/README.md) | All 1,280 tagged products projected. 199 groups integrated directly and 629 integrated through 132 scalar masters. |
| [VVR](../../../scripts/lean/n4lo_x31/vvr/README.md) | [Complete bare cut](vvr_integration/README.md) through ε¹ for all 60 virtual orderings. |
| [VV*R](vvstar/README.md) | Complete bare cut through ε¹, including the two other colors. |

The spin and diagonal checks overlap these entries. Keep the check terms
out of the sum. The two-parton longitudinal projection vanishes.

The five-parton result starts at 24/ε⁴ + 244/ε³. Its slope is approximately
−21392.07234157047388. For 99 groups the reduction agrees identically in d
with the independent sum of beta integrals. A separate check used 20 cases
where x₁ cancels and its numerator follows the original tag. This tests
the transport that removed erroneous deeper poles in a preliminary run.
The [tagged endpoint treatment](tagged/README.md) affects rows 462
and 653 here. A separate expansion of [row 71](rrr/tag71.json) reaches ε⁷.

For an independent check on the square, the one-loop amplitude divided
by the tree has pole coefficients −2 and 2 log x − 3 for CF, and −1 and
log(yz/x) for CA. At ε = 0 the tree integrals against 1, log x and
log(yz/x) are 3, −2 and −23/2. The first tree correction is 35/2.
Squaring gives the ε⁻⁴ and ε⁻³ coefficients (12,122), (12,142),
(3,81/2) in the order used in the square table.

The [two-loop reduction](../../../scripts/lean/n4lo_x31/vvr/README.md)
uses 3,148 scalar targets and checks 138 derivative rows. In the
[common constant basis](constants/README.md), the three-parton slopes
are −21833.32778250189533… for VVR and +31173.39210745643314… for
VV*R. Their pole difference agrees through ε⁻¹ with infrared
factorization, including the relative timelike phase. This compares
two independently integrated cuts before the other final states enter.

### From contractions to scalar integrals

Run the following with SymPy and python-flint, from the repository root.

~~~sh
src=scripts/lean/n4lo_x31
res=results/lean/n4lo_x31
work=$(mktemp -d)
python3 -B "$src/sectors.py" 5 "$work/rrr.json" "$res/rrr/exchange.json.gz" "$res/rrr/ggg.json.gz"
python3 -B "$src/sectors.py" 4 "$work/vrr.json" "$res/vrr/projected.json.xz"
sha256sum "$work/rrr.json" "$work/vrr.json"
~~~

The two SHA256 digests, in order, are

~~~
68e1c327bfaca23a4a2bc5354a7d258535020030d33625c0d6a3755830b533f4
f27a9bcbed4a9bf3a556925be6e2ddd70816303973e60e38d0dc3cbff978a3ae
~~~

Group numbers are zero based. A five-vector denotes a squared linear
combination of the outgoing momenta and, for VRR, the loop momentum in
the last slot. The zero vector denotes x₁. In each group the denominator
powers are positive and the monomial exponents on the extra invariants
are numerator powers. Each coefficient is a polynomial in d keyed by
degree. The 7,726 RRR and 8,777 VRR terms retain generic dimension.

Permutations fix p₁ whenever x₁ occurs. Shifts and reversals of the
virtual momentum act on the numerator and the denominators together.
Tadpoles and bubbles with lightlike external momentum vanish. Linear
dependencies between squared momenta and q² give partial fractions,
including repeated powers of x₁. At every independent support the
script checks the inverse scalar-product map and reconstructs the
numerator from the retained terms and all pinches. No four-dimensional
Gram identity is used.

The [scalar tables and maps](catalog/README.md) specify both timelike
normalizations and an independent hypergeometric test of a tagged
two-loop vertex through ε¹.

## Lower-order inputs

Replay from the repository root with SymPy.

```sh
python3 -IB scripts/lean/n4lo_x31/normalization.py
python3 -IB scripts/lean/n4lo_x31/inputs.py | diff - results/lean/n4lo_x31/inputs.json
```

For x,y,z = s12,s13,s23 the two emission diagrams give the three entries
of `tag_weights` after dividing by the Born trace 2(d−2) and including
1/(q·pi). The script contracts the diagrams in generic d and checks the
current Ward identity. The three-body simplex has Dirichlet parameters
(1−ε,1−ε,1−ε). Averaging the tags gives 1, 1, 4/(1−2ε) respectively.
The coupling times Φ₃/Φ₂ is exp(γE ε) Γ(1−ε)²/Γ(3−3ε). Thus

\[
 B_1/C_F = 3 + \tfrac{35}{2}\epsilon
 + (\tfrac{293}{4}-\tfrac{21}{2}\zeta_2)\epsilon^2
 + (\tfrac{2135}{8}-\tfrac{245}{4}\zeta_2-25\zeta_3)\epsilon^3+O(\epsilon^4).
\]

The inclusive trace on the same simplex plus the timelike quark form
factor [Gehrmann, Huber and Maître, eqs. 8 and 12–13](https://arxiv.org/pdf/hep-ph/0507061)
cancels both poles and agrees through ε² with the independent discontinuity
from the repository's two-loop current traces.

For R₂ write Aₖ for the bare scalar polarization multiplying
exp[(k+1)ε L] with L = log(μ²/(−q²−i0)). Using the
[MS polarization and anomalous dimension](https://arxiv.org/pdf/1206.1284)
in units of dR/(16π²), with coupling converted by 4ᵏ, gives

\[
 A_2=\frac{2\beta_0 A_{1,-1}}{3\epsilon^2}
 +\frac{\gamma_2+3\beta_0 A_{1,0}}{3\epsilon}
 +\Pi_{2,0}+\beta_0 A_{1,1}+O(\epsilon).
\]

This follows by taking the L derivative of the renormalized polarization
at L=0 and matching its finite constant. The local source has no cut.
With Dₙ = sin(nπε)/sin(πε), R₂ = (D₃ A₂ − β₀ D₂ A₁/ε)/A₀.
The sine expansion through ε² matters for CA and f. The resulting
[all-color rates](inputs.json) include
[R₂,₁]FF = −69 − 222 ζ₃ + 360 ζ₅. These are lower-order inputs only.

## Coupling replacement and rate division

[The assembly coefficients](assembly.json) use the [bare NNLO
integrals](lower/README.md) through ε². The entry X2 at power 2 is
the corresponding all-color NNLO coefficient X₂₂. Reproduce the
coefficients, including checks of all three published X₂₁ values
and the tree through ε³, with

~~~sh
python3 -B scripts/lean/n4lo_x31/assemble.py | diff - results/lean/n4lo_x31/assembly.json
~~~

Here L3_minus_B3 is the coupling counterterm and ell3_minus_L3 is the
separate rate correction −ℓ₂ R₁ − B₁ R₂. B30 and B31 denote the
independent ε⁰ and ε¹ coefficients of the *sum* of bare cuts. In X31_FFF
both have been projected onto CF³. The coupling counterterm vanishes
in this color and the rate contributes

\[
 [X_{31}]_{C_F^3} = 2 B_{30} -3 B_{31}
 -\frac{37167}{10}-1080\zeta_2-\frac{1962}{5}\zeta_3
 +1980\zeta_4+3240\zeta_5 .
\]

This identity leaves both cut inputs free. No predicted pole or finite
value enters the assembly coefficients.

### Independent checks on the CF³ assembly

A separate Wolfram 15 calculation expanded all 132 four-parton weights
against the inclusive VRRR.d4 file and the stored tagged moments. It
reproduced both the weighted subtotal and the full VRR series after adding
the 199 direct terms. A separate reading of the Kira conversions reproduced
all 132 rational weights at d = 25/8, 67/19, 103/23 and 177/37. Direct
division by the rate derived from the polarization constants reproduced
the pole-free sum and X₃₁ exactly. These checks share the source amplitudes
and scalar tables with the production calculation. Independent integrations
of individual slopes are documented in the cut directories.

## Leading fermion multiplicity

For \(f=T_F n_f\) the [four-fermion cut with a vacuum polarization](fff_flavor/README.md)
and the coupling counterterm give
\[
 [X_{31}]_{C_F f^2}=-\frac{2266256}{225}+\frac{4936}{3}\zeta_2
 -\frac{19648}{25}\zeta_3-864\zeta_4
 =-9245.63187282555206\ldots .
\]
The bare double and single poles are 16/3 and 872/9. Both cancel in
the [renormalized sum](fff_flavor/Fff.json). In this color the rate
correction vanishes. The finite term passes the independent project
benchmark. Direct quadrature of the shifted master and gamma factors
checks the two tag contributions to the slope separately.

~~~sh
python3 -B scripts/lean/n4lo_x31/fff_flavor/compute.py | diff - results/lean/n4lo_x31/fff_flavor/Fff.json
python3 -B scripts/lean/n4lo_x31/fff_flavor/check.py
python3 -B scripts/lean/n4lo_x31/colors.py
~~~

## Additional color inputs

The [four-fermion plus gluon trees](rrr_pairs/README.md) include both
current placements and the identical-flavor exchange. The exchange
control recovers the pure CF³ source. The [closed-loop three-gluon
square](singlet_square/README.md) is finite and contributes
0.1809589048923740 + 2.3626425329257921 ε to the singlet numerator.
Here S denotes \(d^{abc}d^{abc}/N_c\) times the flavor charge ratio
\((\operatorname{tr} Q)^2/\operatorname{tr}(Q^2)\), with
\(\operatorname{tr}(T^aT^bT^c)=(d^{abc}+i f^{abc})/4\).
It equals 16 times the invariant including the charge ratio in
[the earlier calculation](../../../docs/one_point_ec_n3lo_complete.tex).

The [three-gluon tree](rrr_gluon/README.md) completes the five-body
source. The physical polarization and ordered Ward sums agree at
\(d=4,6\). The [four-quark one-loop source](vrr_pairs/README.md)
includes 448 tagged interferences with the full color and current maps.
Both generators recover the Abelian projections exactly.
The [quark pair plus two gluons](vrr_gluon/README.md) completes the
four-body sources. Its 170 Abelian groups agree with the original tables.
The [tagged moments](tagged/README.md) now include row 82 through
\(\epsilon^3\), including the weight-nine terms.

The [two-loop current](../../../scripts/lean/n4lo_x31/vvr_color/README.md)
includes current insertions at the ends of the fermion line. Its
[integrated terms](vvr_color_integration/README.md) in \(C_F^2 f\) and
\(C_F C_A f\) pass the fixed-kinematics helicity comparison through
\(\epsilon^1\). The two-loop singlet interference is separately finite
and gives \(-1.36267030126658-16.8532415788578\epsilon\) in this convention.

## Vector singlet

With the convention for S above, the [assembled singlet](X31.json) gives
\[
\begin{aligned}
[X_{31}]_S={}&-\frac{74698}{225}-\frac{3332}{5}\zeta_2
-\frac{56939}{75}\zeta_3-\frac{74}{25}\zeta_2^2
+\frac{312}{5}(\zeta_2\zeta_3-\zeta_5)\\
&+\frac{72616}{175}\zeta_2^3+354\zeta_3^2
=68.3031982680603302\ldots .
\end{aligned}
\]
The simple poles in RRR and VRR are opposite, and the three-body cuts
are separately finite. The sum gives \(L_{3,0}=23/5+112\zeta_3/5-32\zeta_5\)
in this color. There is no coupling or rate correction. A second
expansion in Wolfram 15 using the saved weights checked the 117 four-body
coefficients, the five-body master sum and the complete singlet result.
Replay the assembly with `python3 -B scripts/lean/n4lo_x31/colors.py S`.

## Shared reductions

The [five-parton integration](tangent_color/README.md) is complete.
The shared reduction reproduces all 114 original CF³ coefficients at generic d. The additional bare RRR slopes are

| Color | Coefficient of ε in RRR |
|---|---:|
| \(C_F^2 C_A\) | 162696.27561418835 |
| \(C_F C_A^2\) | 422791.51903693186 |
| \(C_F^2 f\) | −107277.78419666813 |
| \(C_F C_A f\) | −60956.87735588030 |
| \(S\) | −33.61076622125383 |

The [four-parton reduction](vrr_color/README.md) has 4000 new scalar
targets. The [triangle endpoint calculation](tagged/TRIANGLES.md)
extends three dotted integrals through ε⁵. The final sums require at
most ε⁴ for those three rows. Independent numerical
extraction of the six residues at ε⁶ agrees to better than \(10^{-61}\).
All 661 additional primary projects exported. Nine projects required
more memory and were rerun separately. The [additional Kira
dictionary](catalog/extra.md) supplies 61 targets in 18 projects.
All 172 independent secondary orbits including the original set replay
exactly. Using the shared reduction for \(C_F f^2\) gives two master
coefficients and reproduces the separate bubble calculation.
