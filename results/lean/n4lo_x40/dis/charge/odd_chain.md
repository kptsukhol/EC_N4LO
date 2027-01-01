# Connected parity-odd charge dipole at leading flavor

Write \(a=\alpha_s/(4\pi)\), \(f=T_F n_f\), \(d=4-2\epsilon\), \(\mu=Q\).
For the nonsinglet VA charge dipole \(X=F_A/F_{A,\mathrm{Born}}\), normalized
by the full dimensional Born trace \(4(d-2)Q^2\) without inclusive \(R\)
division, the direct cut calculation gives

\[
[a^4 C_F f^3]X(a,0)=
\frac{25984}{27}\zeta_3-\frac{512}{3}\zeta_2\zeta_3+
\frac{1280}{3}\zeta_5=1261.786513510391812982\ldots .
\]

The next lower dimensional coefficient in the three-form prescription is

\[
[a^3 C_F f^2\epsilon]X =
\frac{379088}{729}-\frac{2080}{27}\zeta_2-\frac{42688}{27}\zeta_3
-\frac{608}{3}\zeta_4+\frac{1216}{3}\zeta_2\zeta_3-\frac{2560}{3}\zeta_5.
\]

The log includes the lower coefficients through total degree four in
\(a,\epsilon\). For comparison the formal substitution
\(\epsilon_*=(4/3)fa+\cdots\) gives the leading-flavor fourth-order
coefficient \(-49120/2187+160\pi^2/243+64\pi^4/81-1280\zeta_3/81-512\zeta_5/9\).
This substitution plays no role in the four-dimensional coefficient.

## Inputs and cuts

Run Wolfram 15 with `WolframKernel -noprompt -script scripts/lean/n4lo_x40/dis/charge/odd_chain.wls > odd.txt`.
The script is self-contained. Its raw inputs come from
`one-point-ec-conformal-bridge/results/lean/charge_flow_detector_nf/`.
The twelve primary monomials, rational remainder and virtual traces are from
`sources.json` (SHA256 `2e847d6f4d6c3cdc7e4e6a75a7d69bd23bd75502e5d4000c3a68c3ffca15ba62`),
and the massless NLO real Gamma map from `result.json`
(SHA256 `bf4dc727a5c46d191bfb72b29417d187c5d0c84d7f14728b59b4dcdef5a10ae2`).
The unintegrated projector is
\(\sum_i Q_i\Gamma^{[q,\mu,p_i]}/(q\cdot p_i)\) with unit-weight
antisymmetrization. Both primary charges are included.

At \(a^{m+1}C_F f^m\) only a single gluon with \(m\) fermion bubbles can
saturate the flavor count. Current matrices are commuting and traceless.
A detector on a sea loop or a single current on a separate loop gives a
zero flavor trace. External on-shell self energies are scaleless. The two
terms are the virtual two-body interference and the discontinuity of the
dressed gluon radiated from the primary pair. The two-body term includes
one vector and one three-form correction, each contracted with the other
Born current. Define
\[
 B=-\frac{4(1-\epsilon)}{3-2\epsilon}
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)}.
\]
For each power \(D_0^j\) of the gluon virtuality in the trace, set
\(u_0=1+m\epsilon-j\). Terms canceling either massless quark denominator
are scaleless, including the longitudinal term. The remaining triangle gives
\[
 V_{m,j}=e^{(m+1)\gamma_E\epsilon} B^m\cos[(m+1)\pi\epsilon]
 \frac{\Gamma(u_0+\epsilon)\Gamma(1-\epsilon-u_0)^2}
 {\Gamma(2-2\epsilon-u_0)} .
\]

For \(m\ge1\), \(t=K^2\), \(u=(p_1+K)^2\), \(v=(p_2+K)^2\),
\(c=1+t-u-v\) in \(Q^2=1\) units. The discontinuity of
\((-t-i0)^{-m\epsilon}\) sums the possible positions of the cut bubble.
Relative to one bubble it contributes \(B^{m-1}t^{-(m-1)\epsilon}
\sin(m\pi\epsilon)/\sin(\pi\epsilon)\). Thus
\[
 R_m=
 \frac{e^{(m+1)\gamma_E\epsilon}B^{m-1}}{\Gamma(2-2\epsilon)}
 \frac{\sin(m\pi\epsilon)}{\sin(\pi\epsilon)}
 \int dt\,du\,dv\, t^{-m\epsilon}[(uv-t)c]^{-\epsilon}
 \frac{W_q}{(3-2\epsilon)t}.
\]
The cube \(t=uy,\ v=y+(1-u)(1-y)w\) yields beta products for monomials
with at least one nonnegative \(u,v\) power, and Gauss summation gives
the remainder integrals `rem`. The exceptional \(t^l/(uv)\) terms with
\(l=-1,0,1\) integrate to
\[
 \mathrm B(x,b)\mathrm B(h,h)\mathrm B(y_0,b)
 {}_3F_2(1,b,x+h;y_0+b,x+b;1),
\quad x=l+1-(m+1)\epsilon,\ y_0=x+\epsilon,\ b=2h=2-2\epsilon.
\]
Because \(x+h=y_0+b-1\), partial fractions reduce these to Gamma products
and a single Euler sum. For \(r=m+3,\ s=m+2\) it is
\[
 {\cal E}_m=\sum_{k\ge1}
 \frac{\prod_{j<k}(1-2\epsilon/j)/(1-r\epsilon/j)}
 {(k-r\epsilon)(k-s\epsilon)}.
\]
Expand each product factor as \(1+\sum_{p\ge1}(r-2)r^{p-1}(\epsilon/j)^p\).
Ordered compositions enumerate strictly nested zeta values. Through
\(\epsilon^3\) only weights up to five occur. The code checks that after
multiplication by \(\epsilon^{m+2}\) the Euler coefficient starts at least
at degree two, and retains the Gamma and phase expansions through degree five.
All nine exceptional reductions are compared with their original
hypergeometric integrals at \(\epsilon=-1/8\) to relative tolerance \(10^{-23}\).

## Renormalization and checks

For \(n=1,\ldots,4\) the renormalized coefficient is
\[
 X_n=\sum_{m=0}^{n-1}\binom{n-1}{m}
 \left(\frac4{3\epsilon}\right)^{n-1-m}(R_m+V_m)+Z_{\mathrm{ns},n}.
\]
The axial current appears once. Products of its counterterm with a QCD
correction carry an extra \(C_F\). Both MS and finite factors come from
[Chen and Czakon, Eqs. (4.1) and (4.2)](https://arxiv.org/pdf/2112.03795),
with their \(n_f\) replaced by \(2f\). A separate check uses the spacelike
vector minus axial projected form factors after coupling renormalization.
Their difference through the constant term reproduces all four counterterms,
including
\[
 Z_{\mathrm{ns},4}=8\left[-\frac8{27\epsilon^3}+
 \frac4{81\epsilon^2}+\frac{26}{81\epsilon}+\frac59-\frac{16}{27}\zeta_3\right].
\]
All poles cancel. After assembly the script checks the lower finite values
\(0,\ 16\zeta_3,\ -1216\zeta_3/9\) and the first two orders' dimensional
coefficients. This computation covers the leading flavor invariant only.
