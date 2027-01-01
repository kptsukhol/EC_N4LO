# Spin-two mixing with one adjoint Casimir

Use the [pure-color spin-two conventions](../../mixing/README.md),
\(x=C_F\alpha_s/(4\pi)\), \(y=C_A/C_F\), \(f=T_F n_f\).
Multiply the gluon column by \(C_F/f\) **before** taking the flavor-independent
term. Work in the ordinary Casimir basis, keeping quartic traces separate.
The [table](mixing.json) supplies the coefficient of \(y\) in every entry
of the [pure table](../../mixing/mixing.json). Thus \(A,B\) run from \(x^1\)
to \(x^4\), and \(\rho,Z,Z^{-1}\) run from \(x^0\) to \(x^3\). The two projected
columns are \(A=\gamma_{qq}\) and \(B=(C_F/f)\gamma_{qg}\) with
\(dO_R/d\ln\mu^2=-\gamma O_R\).

The no-flavor quark column follows from the nonsinglet moment of
[Moch et al., Eq. (B.1)](https://arxiv.org/pdf/1707.08315#page=40).
For the gluon column through three loops, use
[Tanaka, Eqs. (71)–(74)](https://arxiv.org/pdf/1811.07879#page=12),
dividing by two to convert the derivative in \(\ln\mu\) to \(\ln\mu^2\).
At four loops [Moch et al., Eq. (8)](https://arxiv.org/pdf/2111.15561#page=4)
and the [off-shell computation, Eq. (A.3)](https://arxiv.org/pdf/2307.04158#page=11)
agree on the \(n_f C_A C_F^2\) coefficient. Both gluon inputs use
\(T_F=1/2\), hence each retained \(n_f\) becomes \(2f\).

For the right null column \((1,\rho)^t\), solve \(A+B\rho=0\) through \(x^4\).
The new contribution is
\[
 [y]\rho=\frac{59}{9}x+
 \left(\frac{1223}{81}-152\zeta_3\right)x^2+
 \left(-\frac{2752367}{4374}+\frac{5236}{3}\zeta_3
 -\frac{1664}{3}\zeta_4+\frac{2960}{3}\zeta_5\right)x^3+O(x^4).
\]

## Subtractions

Write \(Z=Z^{(0)}+y Z^{(1)}+O(y^2)\), and similarly for \(G=\widehat\gamma\)
with top row \((A,B)\) and zero bottom row. In this projection
\(\beta_0/C_F=11y/3\) and the higher beta coefficients start beyond
the retained color order. With \(d=4-2\epsilon\), the ordered recurrence is
\[
 n\epsilon Z_n^{(1)}
 =\sum_{j=1}^n\left(G_j^{(1)}Z_{n-j}^{(0)}+
                    G_j^{(0)}Z_{n-j}^{(1)}\right)
 -\frac{11}{3}(n-1) Z_{n-1}^{(0)} .
\]
For a dimensionally normalized bare forward row \(T_n\), separately
replace \(T_n^{(1)}\) by
\(T_n^{(1)}-11(n-1)T_{n-1}^{(0)}/(3\epsilon)\) to express the row in
the renormalized coupling. Then multiply the full row by \(Z^{-1}\)
on the right, retaining cross terms through \(y^1\). Keep the required
positive powers of \(\epsilon\) through subtraction and fixed-point evaluation.

The [calculation](../../../../../../scripts/lean/n4lo_x40/dis/colors/mixing/spin2.py)
checks the stationary condition, both orders of the matrix inverse
and the retained poles in [Tanaka, Eqs. (75), (76)](https://arxiv.org/pdf/1811.07879#page=13).
Replay from the repository root with SymPy.

~~~bash
python3 -B scripts/lean/n4lo_x40/dis/colors/mixing/spin2.py |
    cmp - results/lean/n4lo_x40/dis/colors/mixing/mixing.json
~~~

## Forward amplitudes and matching

[assemble.py](../../../../../../scripts/lean/n4lo_x40/dis/colors/mixing/assemble.py)
accepts two dictionaries of [bare DIS contractions](../../assembly/README.md).
The first supplies pure powers of \(C_F\). The second starts at order two
and supplies the coefficient of \(y\), with keys `2q`, `2g`, `3q`, `3g`, `4q`, `4g`
in pairs through the requested order. Both columns must retain the
following highest powers of \(\epsilon\) for the finite fourth-order result.

| Bare contraction | 1 loop | 2 loops | 3 loops | 4 loops |
| --- | --- | --- | --- | --- |
| pure \(L\) | 3 | 2 | 1 | — |
| pure \(A\) | 2 | 1 | — | — |
| \([y]L\) | — | 2 | 1 | 0 |
| \([y]A\) | — | 1 | 0 | — |

At order \(m\), retain \(L_i\) through \(m-i\) and \(A_i\) through
\(m-i-1\). A pure row of either type ends one loop earlier than its
single-adjoint counterpart. To additionally test \(C_{2,m}\) at \(m=2,3\),
include the angular contraction in the last pair and extend each earlier
angular depth by one. The input check requires a nonzero term at or above
each requested depth. An exact zero at the truncation boundary needs
one more term to establish the available depth.

The script applies the [dimensional projector](../../assembly/README.md#projectors)
including \(b_q=1/8\), \(b_g=-1/[4(d-2)]\), then the coupling replacement
and ordered operator subtraction above. Each quark and gluon coefficient
must be pole-free. Contract the rows with \((1,\rho)^t\) before applying
the [stress-tensor projection](../../review/README.md).
Define
\[
D(x,\epsilon,y)=1-\frac{(d-1)^2 C_L^T}{2(d-2)C_2^T-(d-3)C_L^T}.
\]
At first order in \(y\), \(\epsilon_*=-11xy/3\). Thus
\[
\begin{aligned}
[x^ny]X_* &= [x^ny]D(x,0,y)
 -\frac{11}{3}[x^{n-1}\epsilon]D(x,\epsilon,0),\\
{}[C_F^{n-1}C_A]X_{n0} &= [x^ny]X_*
 +\frac{11}{3}[C_F^{n-1}]X_{n-1,1}.
\end{aligned}
\]

The first derivative here is a DIS calculation. The last term uses
the [physical cut slopes](../../../../n4lo_x31/README.md), including their
endpoint assumption at third order. The code checks the fourth-order
conversion against [the stored critical shift](../../../SHIFTS.md).

## Checks

[raw2.json](raw2.json) preserves the two-loop exchange plus gauge
calculation, dividing each signed sum by two once. The source file
`/tmp/dis-ca-gauge-7_wciu12/raw.json` had SHA-256
`963bbb73dca06287cc199bafd2446905c8df09862f7375675528c84f5537fef5`.
All [four Wilson entries](assembled2.json) agree with the spin-two
moments of [Larin et al., pp. 34, 36, 38 and 41](https://arxiv.org/pdf/hep-ph/9605317#page=34).
The [new bare calculation](../lower/raw.json) reproduces both two-loop
entries identically and adds both three-loop targets. At three loops,
all [four Wilson entries](assembled3.json) again have zero residual poles
and agree separately with the same published moments. The gluon
conversion is \(n_f\to 2f\) in both orders. All bare rows through three
loops reach the required depth for fourth-order subtraction.

[check.py](../../../../../../scripts/lean/n4lo_x40/dis/colors/mixing/check.py)
subtracts both these and the [pure bare rows](../../raw.json) through
three loops by direct multiplication by \(Z^{-1}\). The resulting
physical coefficients agree with the [cut calculation](../../../../n4lo_x31/README.md),
\[
\begin{aligned}
[C_F C_A]X_{20}&=\frac{72}{5}\zeta_3-\frac{2023}{10},\\
{}[C_F^2 C_A]X_{30}&=-968\zeta_2^2+1320\zeta_2-\frac{15212}{5}\zeta_3
+3696\zeta_5+\frac{29474}{15}.
\end{aligned}
\]
The [matching expression](matching.json) was obtained with symbolic
fourth-order longitudinal Wilson entries \(L_{4q},L_{4g}\). Both
are now [computed](../adjoint/coefficient.json) and checked by direct
multiplication with the inverse mixing matrix. They enter
as \(-9(L_{4q}+2L_{4g})/4\). A separate synthetic test uses arbitrary
dimensional Wilson rows, checks exact recovery at the minimum expansion
depth, substitutes \(\epsilon_*\) directly in the tensor identity and
verifies rejection of a perturbed fourth-order gluon pole.

~~~bash
set -eo pipefail
s=scripts/lean/n4lo_x40/dis/colors/mixing
r=results/lean/n4lo_x40/dis
m=$r/colors/mixing
python3 -B "$s/assemble.py" "$r/raw.json" "$m/raw2.json" | cmp - "$m/assembled2.json"
python3 -B "$s/assemble.py" "$r/raw.json" "$r/colors/lower/raw.json" | cmp - "$m/assembled3.json"
python3 -B "$s/check.py" | cmp - "$m/matching.json"
~~~
