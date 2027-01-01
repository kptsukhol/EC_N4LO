# Spin-two DIS with sea quarks and separate current traces

[The calculation](../../../../../../scripts/lean/n4lo_x40/dis/colors/mixing/flavor.py)
uses the [dimensional projectors](../../assembly/README.md) and
[ordered MS-bar subtraction](higher.md). The gluon operator and its Wilson
coefficient must be rescaled together. Set
\[
 x=\frac{\alpha_s C_F}{4\pi},\quad y=\frac{C_A}{C_F},\quad
 h=\frac{f}{C_F},\quad f=T_F n_f,\quad
 D=\operatorname{diag}(1,1/h).
\]

## Flavor normalization

Average the incoming quark flavor and divide both targets by
\(\langle e^2\rangle=\operatorname{tr}(Q^2)/n_f\).
Write \(r_Q=(\operatorname{tr}Q)^2/\operatorname{tr}(Q^2)\).
The factors below count only lines carrying currents, before multiplying
the gluon column by \(1/h\). Each additional closed quark line gives
\(n_f\) and its own color trace.

| Current placement | Quark | Gluon |
|---|---:|---:|
| Both on the external line | 1 | — |
| Both on one closed line | \(n_f\) | \(n_f\) |
| One on the external line and one on a closed line | \(r_Q\) | — |
| On different closed lines | \(n_f r_Q\) | \(n_f r_Q\) |

The singlet flavor factors in
[Larin et al., Table 2](https://arxiv.org/pdf/hep-ph/9605317#page=28)
are \(fl_{02}=1\), \(fl_{11}=fl_{11}^g=r_Q/n_f\). The first includes
the pure-singlet quark coefficient. The latter terms have
\(S=d^{abc}d^{abc}r_Q/N_F\), using
\(C_F^2-3C_F C_A/8=d^{abc}d^{abc}/(16N_F)\) in the published
\(T_F=1/2\) convention. The program uses \(sg=S/C_F^3\),
\(qa=QFA/C_F^4\), \(qf=QFF/C_F^4\), where
\(QFA=d_F^{abcd}d_A^{abcd}/N_F\) and
\(QFF=n_f d_F^{abcd}d_F^{abcd}/N_F\).

## Operator mixing

Use \(dO_R/d\ln\mu^2=-\gamma O_R\). With the original momentum sum rule,
\[
 G=D^{-1}\gamma D=
 \begin{pmatrix}A&B\\-h A&-h B\end{pmatrix},\quad
 A=\gamma_{qq},\quad B=\gamma_{qg}/h.
\]
Thus \((h,1)G=0\), and the right null column remains \((1,\rho)^t\)
with \(A+B\rho=0\). [The table](flavor.json) stores the coefficients
of \(A,B\) starting at \(x\), and \(\rho,Z,Z^{-1}\) starting at one
in the power series. The \(h\)-dependent part of \(\rho\) begins at
\(-52 h x/9\). Both quartic contributions to \(\rho\) cancel because
their coefficients satisfy \(A_4+2 B_4=0\).

* Use the [ordinary terms](higher.json) and the full spin-two matrix
  of [Tanaka, Eqs. (71)–(74)](https://arxiv.org/pdf/1811.07879#page=12)
  through three loops. Divide the anomalous dimensions by two for the
  change from \(\ln\mu\) to \(\ln\mu^2\).
* At four loops add the [nonsinglet quark moment, Eq. (B.1)](https://arxiv.org/pdf/1707.08315#page=40)
  and [pure-singlet quark moment, Eq. (5)](https://arxiv.org/pdf/2111.15561#page=3).
  The [gluon column, Eq. (8)](https://arxiv.org/pdf/2111.15561#page=4)
  contains ordinary terms with up to three factors of \(n_f\). Use
  \(n_f\to 2f\) on ordinary color structures. For quartics preserve
  the trace normalization and use \(N_F C_F=N_A T_F\), so that
  \(n_f d_F d_A/N_A\) rescales to \(QFA\), and
  \(n_f^2 d_F d_F/N_A\) to \(QFF\).
* In \(dx/d\ln\mu^2=-\epsilon x-\sum_i b_i x^{i+2}\),
  [van Ritbergen et al., Eq. (8)](https://arxiv.org/pdf/hep-ph/9701390#page=5) give
  \[
  \begin{aligned}
  b_0&=(11y-4h)/3,\\
  b_1&=34y^2/3-(20y/3+4)h,\\
  b_2&=2857y^3/54+(2-205y/9-1415y^2/27)h+(44/9+158y/27)h^2 .
  \end{aligned}
  \]

The script checks the complete three-loop flavor residues in
[Tanaka, Eqs. (75), (76)](https://arxiv.org/pdf/1811.07879#page=13),
both columns at \(n_f=3,4\) against the
[published QCD expansions, Eqs. (21), (25)](https://arxiv.org/pdf/2111.15561#page=8),
and momentum conservation through \(Z_4\). It also inverts the bare
coupling series, tests synthetic dimensional rows including independent
sea, separate-current and quartic terms, and rejects a perturbed gluon pole.

## Checks on measured rows

Starting with the [bare graph sums](../lower/flavor.json), replace the
coupling and right-multiply by \(Z^{-1}\). All 20 [Wilson entries](flavor_lower.json)
for \(Ff,FFf,FAf,Fff,S\) are pole-free and match the finite moments
of [Larin et al., pp. 34, 36, 38, 41](https://arxiv.org/pdf/hep-ph/9605317#page=34).
For example,
\[
 [Ff] C_L=(-344/27,0),\qquad [Ff] C_2=(-914/81,0).
\]
After contracting with \((1,\rho)^t\), use the
[dimensional tensor ratio](higher.md#matching-and-checks) at
\(\epsilon_*=-b_0 x-b_1 x^2-b_2 x^3\). The code independently
substitutes this dimension into both sides of the tensor identity.
The [conversion terms](../../../SHIFTS.md) for all 15 fourth-order
colors agree exactly with the expansion using these \(b_i\).
The physical detector coefficients match the [lower cut results](../../../../n4lo_x31/X31.json),
including
\[
 [Ff]X_{20}=74,\qquad
 [S]X_{30}=-69/5-336\zeta_3/5+96\zeta_5 .
\]
Only the fourth-order physical conversion uses \(X_{31}\) and inherits
its endpoint assumption in the affected colors. A lower-order check
alone does not evaluate any missing fourth-order graph.

## Replay

The argument files map color names to pairs of Laurent polynomials,
e.g. `{"Ff":{"2q":"...","2g":"0"}}`. Keep the rescaled gluon entries
and use an explicit string `"0"` for the absent maximal-flavor gluon
rows. In the [bare contractions](../../assembly/README.md), retain
the longitudinal part through \(\epsilon^{4-i}\) and the `lab` term
through \(\epsilon^{3-i}\) at order \(i\). Only the longitudinal part
enters at fourth order. Pass a saved color map as a positional argument. Use `--channel` only for an unwrapped pair. The output lists only the supplied channels.

| Fourth order | Required lower flavor rows |
|---|---|
| FFFf | Ff, FFf |
| FFAf | Ff, FFf, FAf |
| FAAf | Ff, FAf |
| FFff | Ff, FFf, Fff |
| FAff | Ff, FAf, Fff |
| Ffff | Ff, Fff |
| FS, AS, fS | S |
| QFF | none |

~~~bash
set -eo pipefail
s=scripts/lean/n4lo_x40/dis/colors/mixing
c=results/lean/n4lo_x40/dis/colors
python3 -B "$s/flavor.py" | cmp - "$c/mixing/flavor.json"
python3 -B "$s/flavor.py" "$c/lower/flavor.json" | cmp - "$c/mixing/flavor_lower.json"
python3 -B "$s/flavor.py" "$c/lower/flavor.json" "$c/full/Ffff/raw.json"
~~~
