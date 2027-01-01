# Spin-two projection of the quartic invariant

The [complete calculation](../full/QFA/coefficient.json) combines the
22 exchange and 56 interaction families. Both bare columns are finite
separately and give
\[
 [QFA]X_{40}=[QFA]\rho_4=\frac{12848}{5}-\frac{276288}{5}\zeta_3+
 \frac{54144}{5}\zeta_3^2+20832\zeta_5+26880\zeta_7 .
\]

Let \(Q=d_F^{abcd}d_A^{abcd}/N_F\), \(x=a C_F\),
\(a=\alpha_s/(4\pi)\), \(u=Q/C_F^4\), and \(f=n_fT_F\).
Use the [DIS operator conventions](../../mixing/README.md) and keep
\(Q\) independent of the ordinary Casimir monomials. The desired
coefficient multiplies \(x^4u=a^4Q\).

## Stationary column

For \(A=\gamma_{qq}\) and \(B=(C_F/f)\gamma_{qg}\) in the
flavor-independent projection, the spin-two moments give
\[
 [x^4u]A=\frac{-736+1984\zeta_3+5120\zeta_5}{9},\qquad
 [x^4u]B=\frac{368-992\zeta_3-2560\zeta_5}{9}.
\]
The first entry follows from [Moch et al., Eq. (B.1)](https://arxiv.org/pdf/1707.08315#page=40).
The second appears in [Moch et al., Eq. (8)](https://arxiv.org/pdf/2111.15561#page=4)
and in the [off-shell result, Eqs. (A.1)–(A.3)](https://arxiv.org/pdf/2307.04158#page=11).
Their gluon term carries \(n_f d_F^{abcd}d_A^{abcd}/N_A\). The
identity \(C_FN_F=T_FN_A\) gives
\[
 \frac{C_F}{f}\frac{n_f d_F^{abcd}d_A^{abcd}}{N_A}=Q .
\]
This accounts for the entire color conversion, including \(T_F\).

In \(A+B\rho=0\), the one-loop inputs \(A_1=8/3\) and \(B_1=-4/3\)
fix \(\rho_0=2\). The first possible quartic term is
\[
 [x^3u]\rho=-\frac{[x^4u]\, (A+2B)}{B_1}=0.
\]
Thus multiplying the one-loop gluon Wilson coefficient by the
stationary-column correction gives zero. This cancellation uses the
two independently published anomalous dimensions.

## Complete bare input and detector

Let \(R_q,R_g\) be the two raw longitudinal rows with all color
divisors already applied. Each row must include exchange and interaction
graphs. The quartic invariant first occurs at four loops. Products of
lower-order coupling and operator counterterms cannot generate it.
The fourth-order operator counterterm multiplies the vanishing
longitudinal Born row. Consequently **all poles must cancel separately**
in each raw column. With the [dimensional projectors](../../assembly/README.md),
\[
 (L_q,L_g)=\left.
 \frac{1}{d^2-1}\left(\frac{R_q}{8},-\frac{R_g}{4(d-2)}\right)
 \right|_{\epsilon=0}
 =\frac{1}{120}\left(R_q(0),-R_g(0)\right).
\]
The stress projection gives \(L_T=L_q+2L_g\). In the detector ratio
the quartic part of \(C_2^T\) multiplies the zero longitudinal Born
term. A quartic term in \(\epsilon_*\) could only act on the
dimension-independent Born detector. Therefore no dimensional shift
or cut slope enters this color coefficient, in agreement with the
[conversion table](../../../SHIFTS.md). The result is
\[
 [x^4u]X_*=[Q]X_{40}
 =-\frac94 L_T
 =-\frac{3}{160}\left(R_q(0)-2R_g(0)\right),
 \qquad [Q]A_4=-[Q]X_{40}/2 .
\]

The [assembler](../../../../../../scripts/lean/n4lo_x40/dis/colors/mixing/quartic.py)
accepts one JSON object with keys `4q` and `4g` in the same conventions
as [the single-adjoint input](README.md). Coverage must be established
by the graph collector before assembly. Without arguments it tests
synthetic finite inputs and rejects a simple pole in either column.
The 22 exchange families alone retain nonzero simple poles in both columns.

~~~bash
s=scripts/lean/n4lo_x40/dis/colors/mixing
python3 -B "$s/quartic.py"
python3 -B "$s/quartic.py" results/lean/n4lo_x40/dis/colors/full/QFA/raw.json
~~~
