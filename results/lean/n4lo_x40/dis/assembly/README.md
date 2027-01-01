# From forward DIS amplitudes to the spin-two ratio

The [assembly](../../../../../scripts/lean/n4lo_x40/dis/assemble.wls) takes
a JSON dictionary of signed FORCER sums. Keys are `1q`, `1g`, and so on
in complete pairs through the requested order. At orders one to three the
values are the Laurent polynomials \(L+\mathrm{lab}\,A\) with `ep` for
\(\epsilon\). Order four needs only \(L\). To reach the finite four-loop
ratio, retain \(L_n\) through \(\epsilon^{4-n}\) and \(A_n\) through
\(\epsilon^{3-n}\). The signs and averages below assume the source
conventions in [forward.py](../../../../../scripts/lean/n4lo_x40/dis/forward.py)
and [compact.py](../../../../../scripts/lean/n4lo_x40/dis/compact.py).

## Projectors

Set \(Q^2=1\), \(P_{\mu\nu}=g_{\mu\nu}-Q_\mu Q_\nu\)
and \(p_\perp=P p\). Write the degree-two part of the conserved forward
tensor as
\[
 T_{\mu\nu}=P_{\mu\nu}[U(p\cdot Q)^2+W p^2]+V p_{\perp\mu}p_{\perp\nu}.
\]
On the coefficient of \(p_\alpha p_\beta\), the two trace contractions are
\[
 \begin{aligned}
 L &: g^{\mu\alpha}g^{\nu\beta}+g^{\mu\beta}g^{\nu\alpha}
     +g^{\mu\nu}(g^{\alpha\beta}-(d+2)Q^\alpha Q^\beta),\\
 A &: g^{\mu\nu}(dQ^\alpha Q^\beta-g^{\alpha\beta}).
 \end{aligned}
\]
Both remove \(W\). They give \(L=(d^2-1)(V-U)\) and
\(A=(d-1)[(d-1)U-V]\). With \(b_q=1/8\) and
\(b_g=-1/[4(d-2)]\), the pre-factorization rows are therefore
\[
 T_{L,k}=b_k L_k/(d^2-1),\qquad
 T_{2,k}=[b_k A_k/(d-1)+(d-1)T_{L,k}]/(d-2).
\]
The dimensional gluon average stays inside the Laurent expansion. The
tree rows are \((0,0)\) and \((1,0)\), respectively.

## Subtraction and controls

Use \(x=C_F\alpha_s/(4\pi)\) and the [mixing convention](../mixing/README.md)
where the gluon column is multiplied by \(C_F/(n_f T_F)\). The Wilson rows
are \(T Z^{-1}\). Since the longitudinal tree term vanishes, the inverse
through \(x^3\) suffices for \(C_L\) through \(x^4\). All negative powers of
\(\epsilon\) must cancel separately for each target before evaluation at
\(\epsilon=0\). Contract the finite rows with \((1,\rho)^t\) to obtain
\(C_L^T,C_2^T\). The [spin-two projection](../review/README.md) gives
\[
 X=1-\frac{9 C_L^T}{4 C_2^T-C_L^T}.
\]

After computing this ratio, the script checks all individual Wilson
entries available through three loops against the
[exact FORM tables](https://www.liverpool.ac.uk/~avogt/hepres3.h)
of [Vermaseren, Vogt and Moch](https://arxiv.org/abs/hep-ph/0504242).
At \(N=2\) include both the delta terms and the unshifted contributions
outside the step functions. In particular the \(C_F^3\) quark terms
outside the delta in \(C_2\) contribute
\(-1920\zeta_5/3-1152\zeta_3/27\), with two thirds of those terms in
\(C_L\). The gluon \(n_f C_F^{n-1}\) terms have a factor of two after the
trace and column conversion. The code also checks \(X\) against the
[lower-order series](../review/moments.txt).

## Replay

[sample.json](sample.json) holds the one- and two-loop FORCER sums from
`local/cache/n4lo_x40/dis/forcer/sample/answer.txt`, in order
\(1q,1g,2q,2g\). The [result](test.json) uses arrays starting at order
zero. Paired entries are ordered quark then gluon. The combined terms give
\(X=1-9x+99x^2/2+O(x^3)\).

~~~bash
s=$PWD/scripts/lean/n4lo_x40/dis
cd results/lean/n4lo_x40/dis/assembly
/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$s/assemble.wls" sample.json test.json
~~~
