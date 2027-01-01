# Spin-two DIS through three powers of the adjoint Casimir

[The Wolfram 15 calculation](../../../../../../scripts/lean/n4lo_x40/dis/colors/mixing/higher.py)
uses \(x=C_F\alpha_s/(4\pi)\), \(y=C_A/C_F\), \(f=T_F n_f\).
Scale the gluon column by \(C_F/f\) before extracting \(f^0\).
This keeps the ordinary Casimirs \(x^4 y^2\) and \(x^4 y^3\) separate
from the [quartic traces](quartic.md).

The complete inputs are now available for [FFAA](../full/FFAA/coefficient.json)
and [FAAA](../full/FAAA/coefficient.json). Both agree with the combined
15-color calculation, including the two pole tests in each channel.
The symbolic formulae below describe the earlier lower-order check.

## Inputs and mixing

In the [spin-two conventions](../../mixing/README.md),
\(dO_R/d\ln\mu^2=-\gamma O_R\). Conservation fixes the bottom row of
the original matrix to minus its top row. After similarity transformation
and projection, the bottom row vanishes and the top row of \(G\) is
\((A,B)=(\gamma_{qq},C_F\gamma_{qg}/f)\).
The [combined table](higher.json) reuses the [pure](../../mixing/mixing.json)
and [single-adjoint](mixing.json) coefficients. The extra terms come from

* [Moch et al., Eq. (B.1)](https://arxiv.org/pdf/1707.08315#page=40)
  for the nonsinglet quark moment at three and four loops.
* [Tanaka, Eqs. (73)–(76)](https://arxiv.org/pdf/1811.07879#page=13)
  for the gluon moment at three loops and a check of both columns of
  \([y^2]Z_3\). Divide anomalous dimensions in the \(\ln\mu\) convention
  by two.
* [Moch et al., Eq. (8)](https://arxiv.org/pdf/2111.15561#page=4)
  and [Falcioni et al., Eq. (A.3)](https://arxiv.org/pdf/2307.04158#page=11)
  for the gluon moment at four loops. Both gluon orders require
  \(n_f\to 2f\) for the tabulated \(T_F=1/2\).
* [van Ritbergen et al., p. 5](https://arxiv.org/pdf/hep-ph/9701390#page=5)
  for the flavor-independent coefficients
  \((b_0,b_1,b_2)=(11y/3,34y^2/3,2857y^3/54)\)
  of \(d x/d\ln\mu^2=-\epsilon x-\sum_{i\ge0} b_i x^{i+2}\).

Solve \(A+B\rho=0\) through \(x^4\). The new coefficients of the right null vector are
\[
\begin{aligned}
[y^2]\rho={}&\left(-\frac{1186}{81}+88\zeta_3\right)x^2
 +\left(\frac{1535149}{4374}-\frac{8860}{3}\zeta_3
   +\frac{2860}{3}\zeta_4+\frac{1160}{3}\zeta_5\right)x^3,\\
[y^3]\rho={}&\left(\frac{116669}{2916}+\frac{4622}{3}\zeta_3
 -484\zeta_4-\frac{2200}{3}\zeta_5\right)x^3 .
\end{aligned}
\]
All series are truncated to the required order. With \(G_j=[x^j]G\),
\(Z_0=I\), the ordered MS-bar recurrence follows from
\((\epsilon x+\sum b_i x^{i+2})\partial_x Z=G Z\),
\[
 n\epsilon Z_n=\sum_{j=1}^n (G_j-(n-j)b_{j-1}I)Z_{n-j}.
\]
The table includes \(Z\) and its inverse through \(x^4\). Only the terms
through \(x^3\) enter this calculation since the longitudinal tree row
vanishes. With the scale and MS-bar measure absorbed, substitute
\[
 x_B=x-\frac{b_0}{\epsilon}x^2
 +\left(\frac{b_0^2}{\epsilon^2}-\frac{b_1}{2\epsilon}\right)x^3
 +\left(-\frac{b_0^3}{\epsilon^3}+\frac{7b_0b_1}{6\epsilon^2}
 -\frac{b_2}{3\epsilon}\right)x^4
\]
in the [dimensionally projected](../../assembly/README.md) bare rows
before right multiplication by \(Z^{-1}\). Each quark and gluon Wilson
coefficient must be pole-free separately. The calculation retains
\(C_{L,i}\) through \(\epsilon^{4-i}\) and \(C_{2,i}\) through
\(\epsilon^{3-i}\) for the fourth-order match.

## Matching and checks

Contract with \((1,\rho)^t\) and form
\[
 D=1-\frac{(d-1)^2 C_L^T}{2(d-2) C_2^T-(d-3)C_L^T},\qquad
 d=4-2\epsilon,\qquad
 \epsilon_*=-b_0x-b_1x^2-b_2x^3.
\]
The output separates \(D(0)\), the change to \(D(\epsilon_*)\), and
the [conversion](../../../SHIFTS.md) to the four-dimensional coefficient
\[
 [x^n]D(\epsilon_*)-
 [x^n]\sum_{i=1}^{n-1}\sum_{j=1}^{n-i} x^i\epsilon_*^j
 [X_{ij}]_{C_F=1,C_A=y,f=0}.
\]
Only this conversion uses the lower [cut slopes](../../../../n4lo_x31/README.md).
Fourth-order physical results inherit the endpoint assumption in \(X_{31}\).
No pole or bare coefficient is fitted. The script checks the shifted tensor
identity directly and tests synthetic dimensional Wilson rows by inverting
the coupling substitution, truncating, subtracting, and perturbing one gluon pole.

With no arguments the script reproduces the pure and single-adjoint results
through four loops and prints the combined mixing table. For the measured
[three-loop pair](../lower/FAA.json), all four [Wilson entries](higher3.json)
are pole-free and agree at \(\epsilon=0\) with
[Larin et al., pp. 34, 36, 38, 41](https://arxiv.org/pdf/hep-ph/9605317#page=34).
The physical coefficient agrees with the [lower cut calculation](../../../../n4lo_x31/X31.json),
\[
 [C_F C_A^2]X_{30}=-\frac{2599751}{450}-638\zeta_2+
 \frac{13376}{25}\zeta_2^2+\frac{39296}{25}\zeta_3-696\zeta_5.
\]

In [higher3.json](higher3.json) the pole test applies through order three.
The separate `symbolic_order4` entries give the matching formulae for
\(C_F^2 C_A^2\) and \(C_F C_A^3\) with the unknown finite longitudinal
Wilson entries denoted by `L4q` and `L4g` **in each respective channel**.
They enter linearly as \(-9(L_{4q}+2L_{4g})/4\). This follows from
\(\rho(0)=2\) and the absence of a tree longitudinal term. No other
four-loop Wilson entry contributes to either channel.

## Replay

The lower file
needs `3q`, `3g` through \(\epsilon^1\) in the longitudinal contraction
and through \(\epsilon^0\) in the coefficient of `lab`. The fourth-order
files need `4q`, `4g` through the finite longitudinal term. Use the last
command only once the complete gauge-interaction sums are included under
`full/`. The [exchange files](../README.md#four-loop-inputs) alone lack
those terms. If the full FFAA file contains the lower pair already,
omit `--lower` and its argument.

~~~bash
set -eo pipefail
s=scripts/lean/n4lo_x40/dis/colors/mixing
c=results/lean/n4lo_x40/dis/colors
python3 -B "$s/higher.py" | cmp - "$c/mixing/higher.json"
python3 -B "$s/higher.py" "$c/lower/FAA.json" | cmp - "$c/mixing/higher3.json"
python3 -B "$s/higher.py" --lower "$c/lower/FAA.json" "$c/full/FFAA/raw.json" "$c/full/FAAA/raw.json"
~~~
