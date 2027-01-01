# Last-order endpoint terms for 102, 106 and 157

The [implementation](../../../../scripts/lean/n4lo_x31/tagged/soft.py)
supplies the residues through ε⁶ required to integrate the published
bulk expansion through ε⁵. Write \(c=1-\epsilon\). Use the pair variables
\((K,J,u,v,U,V)\) of the [endpoint bounds](README.md).
For 102 and 106 take \(K=p_3+p_4\) with tag 3. For 157 take
\(K=p_1+p_4\) with tag 1. The extra invariant \(D=(K+p)^2\)
uses \(p=p_2\) in the first two rows and \(p=p_3\) in the last row.
Route the triangle as \(k,k-q,k-K\) after a shift, with Feynman
parameters \(a,b,r\) summing to one. Its polynomial is

\[
 F=ab+arU+brV.
\]

| row | factor outside triangle | numerator on simplex | power of \(F\) |
|---|---|---|---|
| 102 | \(D^{-2}\) | 1 | \(-1-\epsilon\) |
| 106 | \(D^{-1}\) | \(r\) | \(-2-\epsilon\) |
| 157 | \(D^{-1}\) | \(a\) | \(-2-\epsilon\) |

## Leading regions

At \(x\to1\), the ordinary triangle is bounded as in the README.
The dotted triangles are bounded by \(C/(UV)\). For example on
\(r\ge1/3\) rescale \(a,b\) by \(U,V\) respectively and use
\(F\ge(aU+bV)/3\). On \(a\ge1/3\) or \(b\ge1/3\) the analogous bound
only needs one of these inverse masses. The mean inverse square of \(D\)
is bounded by \(C/(uv)\) because its beta density in \(t'\) is bounded
and \(D=v+(u-v)t'\). With \(u>x\), \(u-v\le1-v\), the phase-space
integral is at most \(O((1-x)^{-\epsilon})\) for fixed small negative ε.
There is no large-x residue.

At small x take \(v=O(x)\) and initially keep \(u\) fixed. Strip the
normalization

\[
 N=\frac{\Gamma(3c)\Gamma(4c)}
 {\Gamma(c)\Gamma(2c)^3 B(c,c)^3}.
\]

The gamma ratio is the reciprocal ordered two-pair Selberg integral.
The three beta factors normalize the tagged decay angle, the angle in
\(D\), and the timelike virtual bubble. The leading phase density
after conditioning on x is
\(u^{1-2\epsilon}(1-u)^{-\epsilon}[v(x-v)]^{-\epsilon}\,du\,dv\).
For the angular integral of \(D^{-d}\), the two leading terms are

\[
 u^{-d}B(c-d,c),\qquad
 v^{c-d}u^{-c} B(c,d-c).
\]

They arise from fixed \(t'\) and \(t'=O(v/u)\). For 102 only the
second can contribute at integer power zero in x.

Write \(r=(1-b)t\), \(a=(1-b)(1-t)\). Then
\(F=(1-b)[bA+(1-b)t(1-t)U]\), where
\(A=1-t+tV\). The ratio \(t(1-t)U/A\le U\) permits the small-U
expansion even near \(V=0\). In leading terms replace \(A\) by
\(1-ut\) with a relative error bounded by \(O(v)\).
The fixed-b contribution needed for 102 is

\[
 \epsilon B(-\epsilon,c)\int_0^1 (1-ut)^{-1-\epsilon}dt .
\]

At small b integrate its leading form on the half-line. The triangle
gives

\[
 \frac{\Gamma(\delta+\epsilon)}{\Gamma(\epsilon)}
 U^{-\delta-\epsilon}
 \int_0^1 \frac{t^{\alpha-1}(1-t)^{\beta-1}}{1-ut}\,dt ,
\]
where \((\delta,\alpha,\beta)=(0,c,c),(1,c,-\epsilon),(1,-\epsilon,c)\)
for 102, 106, 157, respectively. Fixed b in the latter two is suppressed
by an integer power of x. Region integrals here and below are understood
by meromorphic continuation.

The corner \(u,v=O(x)\) makes the untagged \(p_4\) soft as well.
For 102 this region is power suppressed. For the other two rows the
potential \(x^{-6\epsilon}\) term vanishes. In the leading integrand
the two hard legs are back to back. Write
\(p_4=\rho p+\sigma p_{\rm tag}+p_\perp\) with transverse
\(p_\perp\). The on-shell measure supplies
\((\rho\sigma)^{-\epsilon}d\rho\,d\sigma\),
\(U=2\rho p\cdot p_{\rm tag}\), and
\(D\simeq 2(1+\sigma)p\cdot p_{\rm tag}\).
The triangle contributes \(U^{-1-\epsilon}\) times a constant because
\(V\to1\). The integral of \(\rho^{-1-2\epsilon}\) from zero to infinity
is scaleless and vanishes.

## Residue formula and evaluation

Define

\[
 J(\lambda,\alpha,\beta)=B(\lambda,c)B(\alpha,\beta)
 \,{}_3F_2(1,\lambda,\alpha;\lambda+c,\alpha+\beta;1).
\]

This integrates \((1-ut)^{-1}\) against the u and t beta densities
without dividing by their norms. Write \(C_{i,m}\) for the coefficient
of \(x^{-m\epsilon}\) in row \(i\). The v integral supplies
\(B(-(m-1)\epsilon,c)\). Let \(N_m=N B(-(m-1)\epsilon,c)\).
For 102 the two results are

\[
\begin{aligned}
 C_{102,3}&=N_3 B(c,2-c)B(-\epsilon,c)
 [B(-\epsilon,1-2\epsilon)-B(-\epsilon,c)],\\
 C_{102,4}&=N_4 B(c,2-c)J(1-2\epsilon,c,c).
\end{aligned}
\]

For 106 and 157 take the corresponding \(\alpha,\beta\) above and
\(L=6-m\). The result is

\[
 C_{i,m}=N_m\epsilon J(-L\epsilon,\alpha,\beta)
 \begin{cases}
 B(-\epsilon,c),&m=3,\\
 B(c,\epsilon),&m=4.
 \end{cases}
\]

Only one hypergeometric family is needed,
\(H_L={}_3F_2(1,-L\epsilon,-\epsilon;1-(L+1)\epsilon,1-2\epsilon;1)\).
For 157 this is already the desired function. For 102 the hypergeometric
part of \(J\) equals \((1-3\epsilon)(1-2\epsilon)(H_2-1)/(2\epsilon^2)\)
by shifting the summation index. For 106 it equals
\(1+L-LH_L/2\). To see the last identity use

\[
 d(z)=[1-(L+1)z](1-2z),\quad
 R(z)=\frac{(1-Lz)(1-z)}{d(z)},\quad
 Q_n=\prod_{k=1}^n R(\epsilon/k).
\]

For \(z=\epsilon/n\), \(n\ge1\), the summand of \(H_L\) is
\(Q_{n-1}Lz^2/d(z)\). The summand for 106 is
\(-Q_{n-1}Lz(1-z)/d(z)\), which equals \(-L/2\) times the sum of
the first summand and \(Q_n-Q_{n-1}\). Use \(Q_0=1\) and
\(Q_n=O(n^{2\epsilon})\) for negative ε. Expanding the ordered product
through weight nine gives convergent multiple zeta values directly.

The build checks both modes separately against every available factored
coefficient through ε⁵ and checks that no other residue remains. It uses
the analytic correction \(-\sum_{m=3,4}C_{i,m}/(m\epsilon)\) at every order.

An [independent numerical check](../../../../scripts/lean/n4lo_x31/check_soft.py)
extracts the ε⁶ coefficients by a 64-point Fourier projection on
\(|\epsilon|=1/32\). It uses the original hypergeometric functions in
the Euler integrals, with 192 series terms and a tail recurrence through
40 terms. All six differences are below \(10^{-61}\).
