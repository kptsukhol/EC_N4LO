# Vector singlet from the three-gluon one-loop square

[The analytic series](series.wl) gives the contribution of
\(J\to ggg\) times its complex conjugate to the bare longitudinal
coefficient \(B_3\) at \(\mu=Q\). It multiplies
\[
 S=\frac{d^{abc}d^{abc}}{N_c}\,
    \frac{(\operatorname{Tr}Q_{\rm f})^2}{\operatorname{Tr} Q_{\rm f}^2},
 \qquad a=\frac{\alpha_s^{\overline{\rm MS}}}{4\pi}.
\]
Here \(Q_{\rm f}\) is the diagonal matrix of quark charges. The six entries
run from \(\epsilon^{-4}\) to \(\epsilon^1\) in the [VV*R convention](../vvstar/README.md).
Each \(H[a,\ldots]\) is a convergent \(G(a,\ldots;1)\) with kernel
\(dt/(t-a)\). All poles vanish and [the values](numeric.wl) give
\[
 B_3^{ggg}/S=0.18095890489237400592085
       +2.36264253292579211787801\,\epsilon+O(\epsilon^2).
\]
This cut contains all three-gluon final states at this order. The other
singlet cuts enter the detector sum separately.

## Loop source

The vector current with one gluon vanishes by the color trace. With two
gluons, reversing the fermion line reverses the sign and leaves the trace
unchanged. Thus lower-point loops with gluon splitting vanish. The six
boxes are indexed by the order of the three external gluons after the
current. Reversal now has positive sign. For each order \(abc=123,231,312\)
the corresponding color factor combined with its reverse is
\[
 \operatorname{tr}(T^aT^bT^c)+\operatorname{tr}(T^cT^bT^a)
 =d^{abc}/2 .
\]
We verify equality of each reversed kinematic amplitude after reduction,
then sum the three amplitudes before squaring. The overall closed-loop
sign and timelike phase cancel in the square.

Use \(q^2=1,\ x=s_{12},\ y=s_{13},\ z=s_{23}=1-x-y\), with \(s_{ij}=2p_i\cdot p_j\).
For an ordering \(abc\) use
\(K=(k,k+p_a,k+p_a+p_b,k+q)\) and denominators \(D_i=K_i^2+i0\).
With the current contracted against \(p_1\) the numerator is
\[
 {\rm tr}\big(\not p_1 \not K_0\not e_a\not K_1
               \not e_b\not K_2\not e_c\not K_3\big),
 \qquad {\rm tr}\,\mathbf 1=4 .
\]
Take the three in-plane polarizations to be
\(P=(yp_2-xp_3,zp_1-xp_3,zp_1-yp_2)\).
Each is orthogonal to its own momentum and has norm \(-n=-xyz\).
The remaining \(d-3\) polarizations are common transverse unit vectors
\(T\) with \(T^2=-1\). Transverse rotational invariance leaves four
amplitudes, in order \(PPP,PTT,TPT,TTP\). The two transverse indices
must agree. In a loop trace their contraction uses
\[
 (k\cdot T)^2\longmapsto
 -\frac{k^2-v^\top G^{-1}v}{d-3},\qquad
 v_i=k\cdot p_i,\quad G_{ij}=p_i\cdot p_j .
\]

Kira reduces all 70 monomials in \(D_i\) of total degree at most four
divided by the four propagators, keeping \(d,s=s_{ab},t=s_{bc}\)
symbolic. This includes pinches and numerators. The four masters are
three bubbles on \(1,s,t\) and the box. Strip
\(e^{i\pi\epsilon} r_\Gamma/[\epsilon^2(1-2\epsilon)]\)
with \(r_\Gamma=\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2/\Gamma(1-2\epsilon)\).
The bubble of virtuality \(u\) then gives \(\epsilon u^{-\epsilon}\).
For the box, Feynman-parameter integration by parts gives
\[
 I_4^{(d)}=\sum_i b_i I_3^{(d)}(i)
 +(1-2\epsilon)\Big(\sum_i b_i\Big)I_4^{(d+2)},
 \quad b=M^{-1}\mathbf 1,\quad M_{ij}=(K_i-K_j)^2.
\]
Here \(I_3(i)\) omits denominator \(i\). In the stripped convention
the result is
\(2(1-2\epsilon)(s^{-\epsilon}+t^{-\epsilon}-1-F_{1-s-t})/(st)\),
where \(F_{1-s-t}\) is the [six-dimensional box combination](../vvstar/README.md).
[The amplitude matrix](amplitude.wl) multiplies the scalar column
\(U=(1,x^{-\epsilon},y^{-\epsilon},z^{-\epsilon},F_x,F_y,F_z)^\top\).
Current and gluon Ward identities are checked on every independent
polarization. The coefficients of the two possible loop poles vanish
after summing the three orders.

## Normalization and integration

Write \(A\) for the stripped four-component result. The three identical
tags and the symmetry factor give \(3/3!\). The color trace supplies
\(1/4\) relative to \(S\). The measurement \(2/(x+y)\) and the Born
spin trace \(2(d-2)\) give \(1/[(x+y)(d-2)]\). The resulting integral is
\[
 \frac{B_3^{ggg}}{S}=
 \frac{e^{3\gamma_E\epsilon}r_\Gamma^2}
      {\Gamma(1-\epsilon)\epsilon^4(1-2\epsilon)^2}
 \int_\Delta dx\,dy\, (xyz)^{-\epsilon}
 \frac{A_1^2/n^3+(d-3)\sum_{i=2}^{4}A_i^2/n}
      {8(d-2)(x+y)} .
\]
The triangle \(\Delta\) has \(x,y,z>0\). The source is computed directly
with the coupling \(g_s^3\). [The 28 upper-triangle coefficients](Singlet.wl)
therefore divide out the additional factor four in the shared integration
routine for amplitudes expressed in \(\alpha_s/(2\pi)\).

We use the [three-body differential equations](../vvstar/README.md)
for \(V=(xyz)^{-\epsilon}U_i U_j\) and the four vectors of inner
logarithmic integrals \(J_k\). For this square the \(r=1\) residue
also requires the exact relation \(\sum_k A_k J_k=0\), obtained by
integrating \(\partial_y V\). Here \(A_k\) are the inner residue matrices.
The boundary terms vanish by continuation from sufficiently negative
\(\epsilon\). In that region the parameter integral for the shifted box
is bounded and phase-space factors suppress the finite-order endpoint
poles. The code checks the inner relation at the tangential boundary and
checks invariance of its row space under all outer residues. The reduction
keeps the terms through order seven before the explicit and endpoint poles.
No pole cancellation is supplied as a constraint.

As a separate integration check, expand the four amplitudes through
\(\epsilon^3\) using logarithms, dilogarithms and trilogarithms and apply
two-dimensional tanh–sinh quadrature directly. The cut is integrable
at four dimensions because the leading soft and collinear factorizations
multiply either a tree current to gluons or the vanishing two-gluon vector
loop. At step \(1/9\), the absolute differences from the analytic result
are below \(8\times10^{-32}\) for the finite term and \(8\times10^{-31}\)
for the slope. This check shares the loop source and uses no phase-space
IBP reduction.

## Replay

Run the following command from the repository root with Kira 3.1, Fermat,
Wolfram Engine 15 and Python 3 available at the paths in the script.
It writes fresh scratch and checks the two rational source files and
the analytic result byte for byte before performing quadrature.

~~~sh
bash scripts/lean/n4lo_x31/singlet_square/replay.sh
~~~
