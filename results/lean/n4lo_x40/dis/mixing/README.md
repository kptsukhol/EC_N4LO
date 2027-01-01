# Spin-two singlet mixing in the pure \(C_F\) projection

Use \(a=\alpha_s/(4\pi)\), \(x=a C_F\), \(f=n_f T_F\), \(d=4-2\epsilon\).
With the operator column \((q_s,g)^t\) ordered as the quark plus antiquark
flavor sum and gluon, take
\[
 \frac{dO_R}{d\ln\mu^2}=-\gamma O_R,\qquad
 \gamma_{ij}=-\int_0^1 dz\,z P_{ij}(z),\qquad
 \gamma=\begin{pmatrix}\gamma_{qq}&\gamma_{qg}\\-\gamma_{qq}&-\gamma_{qg}\end{pmatrix}.
\]
The last equality follows from momentum conservation. The stationary
column is proportional to \((1,r)^t\) with \(r=-\gamma_{qq}/\gamma_{qg}\).
Its overall normalization cancels in ratios of contractions with the same
column.

## Inputs and ratio

At each loop order \(n\), retain \(C_F^n\) in the first column and
\(f C_F^{n-1}\) in the second. Pure-singlet corrections to \(\gamma_{qq}\)
carry an extra flavor trace. Terms involving \(C_A\), further powers of
\(f\), and independent quartic invariants lie outside the projection.
The two series in [mixing.json](mixing.json) start at \(x^1\) and obey
\(\gamma_{qq}\mapsto A(x)\), \(\gamma_{qg}\mapsto (f/C_F) B(x)\).
Thus \(\gamma_{gq}\mapsto-A(x)\), including the four-loop term.

* [Moch et al., App. B, N = 2](https://arxiv.org/pdf/1707.08315#page=40)
  give the non-singlet contribution to \(A\) through four loops.
* [Tanaka, Eqs. (71)–(74)](https://arxiv.org/pdf/1811.07879#page=12)
  gives the first three loops of \(B\). Divide that anomalous dimension
  by two to convert from \(\ln\mu\) to \(\ln\mu^2\), then replace
  \(n_f\) in the selected structures by \(2f\) to restore the trace convention.
* [Moch et al., Eqs. (3), (4), (8), (11)](https://arxiv.org/pdf/2111.15561#page=4)
  give the four-loop \(qg\) moment and the momentum sum rule. Their
  \(n_f C_F^3\) coefficient enters \(B_4\) with factor two.
  The [off-shell calculation](https://arxiv.org/pdf/2307.04158#page=11)
  has the same coefficient.

Solving \(A+B\rho=0\) gives \(r=(C_F/f)\rho\), equivalently
\(n_f r=(C_F/T_F)\rho\), with
\[
 \rho=2-\frac{34}3 x+\left(\frac{493}{27}+64\zeta_3\right)x^2
 +\left(\frac{153247}{729}-\frac{2848}{9}\zeta_3+
 \frac{256}{3}\zeta_4-640\zeta_5\right)x^3+O(x^4).
\]

## Forward row to Wilson coefficients

Use the spin-two moment and dimensional projectors of
[Vermaseren, Vogt and Moch, Eqs. (2.17)–(2.23)](https://arxiv.org/pdf/hep-ph/0504242#page=6).
At \(Q^2=\mu^2\), express the forward amplitude in the renormalized coupling,
with the conventional \(S_\epsilon\) factors removed. Divide each column
by its full dimensional tree operator matrix element and the common
charge factor \(\langle e^2\rangle\). For example, a gluon term
proportional to \(\sum_i e_i^2\) acquires a factor \(n_f\) on division.
The resulting row \(T\) satisfies \(T=C Z\) for \(O_R=Z O_B\). The spin
projection sets all loop corrections to bare partonic operator matrix
elements to scaleless tadpoles. The tree rows are \((1,0)\) for \(F_2\)
and \((0,0)\) for \(F_L\).

With \(D=\operatorname{diag}(1,C_F/f)\), transform rows by
\(\widehat T=T D\), \(\widehat C=C D\), and matrices by
\(\widehat Z=D^{-1} Z D\). The projected \(\widehat\gamma\) is
\(\left(\begin{smallmatrix}A&B\\0&0\end{smallmatrix}\right)\).
The lower row drops out only **after** the rescaling and projection.
Contract \(\widehat C\) with \((1,\rho)^t\).

Before projection the renormalization group gives
\[
 (\epsilon a+\beta_0a^2+\beta_1a^3+\cdots)\partial_a Z=\gamma Z.
\]
Every four-dimensional coupling counterterm needed through three loops
carries \(C_A\) or \(f\). In the projected series the only surviving
coupling derivative is \(\epsilon x\partial_x\). For
\(G_j=[x^j]\widehat\gamma\) the ordered recurrence is
\[
 Z_0=I,\qquad Z_n=\frac{1}{n\epsilon}\sum_{j=1}^n G_j Z_{n-j},\qquad
 U_0=I,\qquad U_n=-\sum_{j=1}^n Z_j U_{n-j},
 \quad \widehat C_n=\sum_{j=0}^n\widehat T_{n-j} U_j .
\]
Here \(Z_n,U_n\) denote the coefficients of \(\widehat Z,\widehat Z^{-1}\).
The inverse multiplies the forward row on the right. For the finite
three-loop coefficient keep the one-loop row through \(\epsilon^2\)
and the two-loop row through \(\epsilon\). Verify the negative powers
cancel before extracting the finite part.

## Use and checks

The [Wolfram module](../../../../../scripts/lean/n4lo_x40/dis/mixing/spin2.wl)
exposes `SpinTwoData[eps]` and `SpinTwoWilson[rows,eps]`. Supply up to four
rows in ascending powers of \(x\), including the tree term. The latter
returns the dimensional coefficients before taking finite parts.
In the JSON export, `rho`, `Z`, and `Zinv` start at power zero.
Entries use `eps`, `z3`, `z4`, `z5` and Python exponentiation.

The check verifies the exact stationary condition, the change of basis,
a round trip with arbitrary Wilson rows, and every retained pole of
[Tanaka's explicit renormalization constants, Eqs. (75), (76)](https://arxiv.org/pdf/1811.07879#page=13).
It does not supply any forward amplitudes or infer coefficients from
an energy-flow observable. Replay from the checkout root as follows.

~~~bash
s=$PWD/scripts/lean/n4lo_x40/dis/mixing
cd results/lean/n4lo_x40/dis/mixing
/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$s/check.wls"
~~~
