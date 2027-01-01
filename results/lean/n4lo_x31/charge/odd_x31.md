# Connected parity-odd VA charge dipole at order a³ ε

Use \(a=\alpha_s/(4\pi)\), \(d=4-2\epsilon\), \(\mu=Q\),
\(F=C_F,\ A=C_A,\ f=T_F n_f\), \(z_j=\zeta(j)\).
The normalization is the full dimensional VA Born value, without
inclusive rate division. The three-form current receives the local
nonsinglet axial factor once. All four particle multiplicities are
included where applicable.

## Result and remaining input

The coefficients of \(a^3\epsilon\) for the two colors with one flavor
factor each still contain an **unevaluated finite form factor**.
With \(h_c\) defined below, the forward assembly gives
\[
\begin{aligned}
 X_{31,FFf}={}&\frac{178349}{243}-\frac{h_{FFf}}3-
 \frac{53704} {27}z_2+\frac{19472}{15}z_2^2-\frac{1280}{7}z_2^3
 +\frac{82072}{27}z_3+\frac{4160}3 z_2 z_3-1088z_3^2-4000z_5,\\
 X_{31,FAf}={}&-\frac{3346610}{729}-\frac{h_{FAf}}3+
 \frac{50464}{27}z_2-\frac{944}5z_2^2-\frac{7712}{315}z_2^3
 +\frac{299512}{27}z_3-2784z_2 z_3-304z_3^2+4992z_5,\\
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
directory containing OFFf.json.xz and OFAf.json.xz as positional arguments.
The staging script checks the RRR and VRR scalar completeness and verifies
VRR group and term counts and hashes against the signed source sectors.
It uses the stored three-particle VVR results without changing any coefficients.

~~~sh
python3 -B "$s/stage_odd.py" "$VVR_FILE" "$VRR_DIR" > real.json
~~~
