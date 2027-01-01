# Connected parity-odd VA charge dipole at order a³ ε

Use \(a=\alpha_s/(4\pi)\), \(d=4-2\epsilon\), \(\mu=Q\),
\(F=C_F,\ A=C_A,\ f=T_F n_f\), \(z_j=\zeta(j)\).
The normalization is the full dimensional VA Born value, without
inclusive rate division. The three-form current receives the local
nonsinglet axial factor once. All four particle multiplicities are
included where applicable.

## Fermionic results

Direct integration of the vector and transverse detector vertices gives
[the exact coefficients](odd_x31.json). With \(z_j=\zeta(j)\), they are
\[
\begin{aligned}
 X_{31,FFf}={}&\frac{51275}{81}-
 2048 z_2+\frac{19472}{15}z_2^2-\frac{1280}{7}z_2^3
 +\frac{27496}{9}z_3+\frac{4160}3 z_2 z_3-1088z_3^2-4000z_5,\\
 X_{31,FAf}={}&-\frac{3258602}{729}+
 \frac{51424}{27}z_2-\frac{944}5z_2^2-\frac{7712}{315}z_2^3
 +\frac{299608}{27}z_3-2784z_2 z_3-304z_3^2+4992z_5,\\
 X_{31,Fff}={}&\frac{379088}{729}-\frac{2080}{27}z_2
 -\frac{1216}{15}z_2^2-\frac{42688}{27}z_3
 +\frac{1216}3 z_2z_3-\frac{2560}3z_5.
\end{aligned}
\]

For the spacelike two-particle amplitude let \(V\) be the vector form
factor, \(L\) the axial form factor contracted against its tree Larin
vertex, and \(T\) the purely transverse three-form component. The detector
projects \(D=L+w(T-L)\), \(w=-\epsilon(1-2\epsilon)/3\). Each projection
is divided by its dimensional tree value. The symbols hFFf and hFAf are
the constant terms at order \(a^3\) in the respective colors of the
finite ratio \(H=Z_{\rm ns}(T-L)/V\) after coupling replacement.
The hard ratio enters the detector multiplied by \(w\). Hence neither
the pole checks nor the finite \(X_{30}\) comparisons determine \(h_c\).
The two-particle derivation and published amplitude inputs are detailed
in `scripts/lean/n4lo_x31/charge/odd-vertex/q31.md`.

## Two-particle results without a fermion loop

The [direct vertex calculation](vertex/README.md#pure-quadratic-casimirs)
gives all three pure-color VVV series through $\epsilon^1$. Its finite
transverse hard coefficients in the convention above are
$$
\begin{aligned}
 h_{FFF}&=131/3+16z_2+80z_2^2+128z_3-96z_2z_3-960z_5,\\
 h_{FFA}&=-2092/9-4556z_2/9-96z_2^2/5+264z_3+96z_2z_3+960z_5,\\
 h_{FAA}&=55940/81+2528z_2/9-52z_2^2/5-716z_3/3-24z_2z_3-240z_5.
\end{aligned}
$$
The coefficients of the first two poles of the bare VVV cuts, in
the order $\epsilon^{-6},\epsilon^{-5}$, are $(-32/3,-48)$,
$(0,44/3)$ and $(0,0)$ respectively. The one-loop square and the
two-loop interference in the three-body cut enter separately.

## Assembly

Let \(B_n\) be the bare dimensional cuts with MS-bar measure, and
\(Z_{\rm ns}=1+\sum_i a^i Z_i\) in the
[Chen–Czakon prescription](https://arxiv.org/pdf/2112.03795).
Write \(\beta_0=(11A-4f)/3\) and
\(\beta_1=(34A^2-20Af)/3-4Ff\).
For the order-three coefficient use
\[
 X_3=B_3-\frac{2\beta_0}{\epsilon}B_2+
 \left(\frac{\beta_0^2}{\epsilon^2}-\frac{\beta_1}{2\epsilon}\right)B_1+
 Z_1\left(B_2-\frac{\beta_0}{\epsilon}B_1\right)+Z_2 B_1+Z_3 .
\]
The code checks this expression by direct coupling substitution.
\(B_1\) is read through power three from the one-gluon cuts in odd.txt.
\(B_2\) is reconstructed through power two by summing the separate RR,
RV and VV columns of odd_x22/x22.json. The mixed term
\(Z_1^{\rm f}Z_2^{\rm MS}\) is included in \(Z_3\).
For FFf its addition changes the simple-pole coefficient from
\(64/9\) to \(160/9\).

At order three the bare cut comprises VVV, VVR, VRR and RRR.
The Fff check uses the direct bubble chain for VRR and VVV.
FFf and FAf both contain the identical-exchange bubble in VRR.
FAf additionally contains the two-gluon and ghost correction to VRR.
The bare poles are \(104/(9\epsilon)\) for FFf and
\(-352/(27\epsilon^2)+(-18880/81+1408z_3/3)/\epsilon\) for FAf.
All pole coefficients through \(\epsilon^{-1}\) cancel after the coupling
and axial counterterms. The resulting finite coefficients
\[
 X_{30,FFf}=-352z_2/3+352z_2^2/3+192z_3-320z_5,\qquad
 X_{30,FAf}=64z_2-704z_2^2/15+7504z_3/9
\]
and \(X_{30,Fff}=-1216z_3/9\) reproduce both the earlier bridge and
DIS-based values. Both comparisons run after the cut assembly.
Changing the FFf VVR simple pole or constant by one triggers the
corresponding pole or finite check.

### Independent three-particle pole check

Split the three-particle contribution into the two-loop interference
(VVR) and the one-loop square (VVstarR). Let \(y,z\) be the quark–gluon
and antiquark–gluon invariants divided by \(Q^2\), and set
\(t=(yz)^{-\epsilon}\). The singular part of the Born three-particle
integral weighted by \(t^n\) is
\[
 I_n=F\left[\frac{4}{(n+1)^2\epsilon^2}
       +\frac{6}{(n+1)\epsilon}\right]+O(1).
\]
The soft term \(4/(yz)\) gives the double pole. On each collinear edge
the remaining splitting function \(2(-2+x_g)\) integrates to \(-3\)
in the gluon fraction. The charge of the collinear pair equals that of
the parent quark.

Through the first two poles, the one-loop amplitude multiplies the tree
by \(-(2F+A t+3F\epsilon)/\epsilon^2\). For the bare logarithm of a
factor with one-loop double pole \(-C/\epsilon^2\), the two-loop
triple pole is \(-\beta_0 C/(4\epsilon^3)\). Indeed, cancellation of
the scale-dependent \(L^2/\epsilon\) term after coupling renormalization
gives \(2b+\beta_0 C/2=0\) for that coefficient \(b\). Apply this to
the hard pair and the soft current separately. If \(I[t^n]=I_n\), then
\[
 B_{\rm VVstarR}=\epsilon^{-4} I[(2F+A t+3F\epsilon)^2]+O(\epsilon^{-4}),
 \qquad
 B_{\rm VVR}-B_{\rm VVstarR}=
 -\beta_0\epsilon^{-3}I[F+A t^2/2]+O(\epsilon^{-4}).
\]
Timelike phase corrections enter two powers later. The predicted
coefficients are checked against the integrated cuts before the sum over
multiplicities. They are never used to supply missing terms.

| Color | VVR ε⁻⁶ | VVR ε⁻⁵ | VVstarR ε⁻⁶ | VVstarR ε⁻⁵ |
|---|---:|---:|---:|---:|
| FFF | 16 | 72 | 16 | 72 |
| FFA | 4 | 10/3 | 4 | 18 |
| FAA | 4/9 | 32/27 | 4/9 | 2 |
| FFf | 0 | 16/3 | 0 | 0 |
| FAf | 0 | 8/27 | 0 | 0 |

## Pure-color slopes

The four-particle terms use the [tagged basis identity](../tagged/README.md)
for $\zeta(5,3)$ before combination with the other cuts.
The two-loop interference and one-loop square separately pass the
leading-pole tests above. After summing all multiplicities and adding
the coupling and axial counterterms, every pole from $\epsilon^{-6}$ to
$\epsilon^{-1}$ vanishes in each color. The finite terms reproduce the
independent DIS values. The [exact slopes](odd_x31.json) include
the following coefficients in $a=\alpha_s/(4\pi)$ units.

| Color | $X_{30}$ | $X_{31}$ |
|---|---:|---:|
| FFF | 0.000000000 | -368.693907470 |
| FFA | 94.173207918 | -462.172876793 |
| FAA | -1367.253871616 | -12707.414852152 |

The [endpoint assumption](README.md#endpoint-dependence) affects individual
coefficients. It cancels for the leading-color combination.

## Replay

Use Wolfram 15 with EC_HOME pointing to the checkout.

~~~sh
s=$EC_HOME/scripts/lean/n4lo_x31/charge
r=$EC_HOME/results/lean/n4lo_x31/charge
export Q31_ODD_CUTS=$r/odd_real.json
WolframKernel -noprompt -script "$s/odd_x31.wls" > replay.json
cmp replay.json "$r/odd_x31.json"
~~~

To regenerate the real-cut interface, supply the VVR.json path and the
directory containing the five odd VRR archives as positional arguments.
Set PYTHONPATH to include the n4lo_x31 scripts for the scalar reader.
The staging script checks the RRR and VRR scalar completeness and verifies
VRR group and term counts and hashes against the signed source sectors.
It uses the stored three-particle VVR results without changing any coefficients.

~~~sh
PYTHONPATH="$s/..:${PYTHONPATH:-}" python3 -B "$s/stage_odd.py" "$VVR_FILE" "$VRR_DIR" --pure "$s/odd_vvr" > real.json
~~~
