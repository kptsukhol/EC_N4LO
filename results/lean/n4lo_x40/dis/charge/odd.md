# Connected parity-odd charge dipole from the first DIS moment

Let \(a=\alpha_s/(4\pi),\ f=T_F n_f,\ T_F=1/2,\ d=4-2\epsilon,\ \mu=Q\).
The observable is \(X=F_A/F_{A,\mathrm{Born}}\), with the full dimensional
Born projector \(4(d-2)Q^2\). There is no inclusive rate division. We keep
the single flavor trace \(\operatorname{tr}(Q\{R,T\})\) with vector detector
\(Q\), vector source \(R\) and antisymmetric three-form source \(T\).
A singlet axial current requires separate mixing. The disconnected flavor
traces are outside this calculation. The connected quartics QFA and QFF
mean \(d_F^{abcd}d_A^{abcd}/N_F\) and \(n_f d_F^{abcd}d_F^{abcd}/N_F\).

## Procedure

Run the [charge scripts](../../../../../scripts/lean/n4lo_x40/dis/charge/) with Python 3, FORM/FORCER and Wolfram 15.
The optional overrides are FORM, FORCER (the directory containing forcer.h)
and WOLFRAM_KERNEL.

```sh
v=$PWD/results/lean/n4lo_x40/dis/charge
cd scripts/lean/n4lo_x40/dis/charge
python3 -B vacuum.py
python3 -B odd.py
python3 -B odd.py "$v/V.json"
python3 -B odd.py --published "$v/V.json"
python3 -B odd.py "$v/V4.json"
```

The first command regenerates the compact JJ files. The second tests arbitrary
synthetic coefficients. V.json contains all ten measured bare spin-one DIS
rows through three loops with Laurent depth \(\epsilon^{4-n}\) at order \(n\).
The default uses only the measured orders. With --published the fourth-order
finite connected Wilson coefficient comes from the nonsinglet equality of
[GLS and Bjorken](https://arxiv.org/abs/1206.1288) and the inverse Bjorken
series in [Baikov et al., Eq. (11)](https://arxiv.org/abs/1001.3606). This
mode imports a DIS result. In the default mode with bare fourth-order rows
(V4.json), that published coefficient is only a comparison. The
program checks all required lower rows, axial RG, Laurent poles and the
previous charge coefficients after assembly.

The four physical coefficients fixed by the spin-one and leading-flavor inputs alone are
\[
 X_{FFFF}=X_{QFA}=X_{QFF}=0,\qquad
 X_{Ffff}=\frac{25984}{27}\zeta_3-\frac{512}{3}\zeta_2\zeta_3
                    +\frac{1280}{3}\zeta_5 .
\]
The zeros follow from the product below.
For those three colors no lower-order beta-function shift is possible.
The measured Ffff row independently agrees with the direct cut chain,
including its critical value
\[
 \rho_{Ffff}=-\frac{49120}{2187}+\frac{320}{81}\zeta_2+
 \frac{256}{9}\zeta_2^2-\frac{1280}{81}\zeta_3-\frac{512}{9}\zeta_5 .
\]
The intermediate DIS calculation uses X_formula for rows that need
additional timelike slopes. Writing
\(X(a,\epsilon)=1+\sum x_{ij}a^i\epsilon^j\), we use
\[
 x_{40}=\rho_4+\beta_0 x_{31}+\beta_1 x_{21}+\beta_2 x_{11}
 -\beta_0^2 x_{22}-2\beta_0\beta_1 x_{12}+\beta_0^3 x_{13}.
\]
The extra NNLO slopes FF and FA come from the [direct cuts](../../../../../scripts/lean/n4lo_x40/dis/charge/odd_x22/x22.md).
The intermediate DIS file retains x31FFF, x31FFA, x31FAA, x31FFf and
x31FAf as separate variables. The [timelike assembly](../../../n4lo_x31/charge/odd_x31.json)
supplies all five to match_cuts.py. The
[physical dipole](physical_odd.json) records the exact matching results.
The [ordered phase check](phase.md) explains the real projection.

For fundamental quarks in $SU(3)$ use $F=4/3$, $A=3$, $f=n_f/2$,
$QFA=5/2$ and $QFF=5n_f/36$. After dividing $X_{40}$ by $4^4$,
the fourth-order term of the connected Born-normalized dipole is
$$
 [ (\alpha_s/\pi)^4 ] X =
 -4385.08265255 +900.423795993 n_f -51.7029541726 n_f^2 +0.821475594733 n_f^3.
$$
At $n_f=5$ the coefficient is $-1072.85307756$. Individual colors retain
the [endpoint assumption](../../../n4lo_x31/charge/README.md#endpoint-dependence).
The leading-color combination cancels the corresponding weights.

The intermediate check physical_beta0_zero gives three four-dimensional
combinations independent of all third-order slopes. Set \(r=11/4\) and formally
substitute \(f=r C_A\) in the quadratic Casimir sector. Then the three entries
FFFA, FFAA and FAAA are respectively
\[
 X_{FFFA}+r X_{FFFf},\qquad
 X_{FFAA}+r X_{FFAf}+r^2 X_{FFff},\qquad
 X_{FAAA}+r X_{FAAf}+r^2 X_{FAff}+r^3 X_{Ffff}.
\]
All third-order slopes drop out because their coefficient is \(\beta_0\).
The \(\beta_1\) and \(\beta_2\) shifts remain.

## Critical matching

For the conserved vector in the leading vector/three-form OPE, the
[unique tensor](https://arxiv.org/abs/2012.05227) is the free tensor times
\((x_{12}^2/(x_{23}^2x_{31}^2))^t\) with \(\Delta_3=d-1+2t\), where
1 and 2 label the two vectors. In the hard OPE this changes the coefficient
to \(x_\mu/(x^2)^{d/2+t}\). Its Euclidean Fourier transform divided by the
Born transform gives
\[
 h_D=2^{-2t}\frac{\Gamma(1-t)\Gamma(d/2)}{\Gamma(d/2+t)}.
\]
Restoring the vector two-point coefficient and dividing the charge
light transform by \(h_D\) gives
\[
 X_* = C_{J,*}\, C_{3,\mathrm{DIS},*}
 \frac{\cos(\pi t)\Gamma(d/2)^2\Gamma(d-1)}
 {\Gamma(d/2-t)\Gamma(d/2+t)\Gamma(d-1+t)\Gamma(1-t)} .
\]
Here \(C_J\) is relative to the free vector two-point function. For the
phase-stripped light transform see the conformal bridge
`docs/CHARGE_BRIDGE_NLO_PILOT.md` §5. The phase matters at fourth order.
The two ordered null lines are proportional to
\((n\cdot x-u-i0)^{-A}(-u+i0)^{-B}\), with \(A=d/2-t,B=d/2+t\).
Positive-frequency representations give phases \(e^{i\pi A/2}\) and
\(e^{-i\pi B/2}\). The integral over \(u\) identifies their frequencies
and the remaining hard spectral transform is real. Reversing the order
conjugates the result, so Hermitian averaging gives \(\cos(\pi t)\).
This continuation affects the \(C_F^2\beta_0^2\) combination only through
fourth order. The leading-flavor test is insensitive to this quadratic term.

For the renormalization use \(C_3=Z_{\rm MS}^{\rm ns}Z_f^{\rm ns}
C_{3,B}(a_B)\) with [Chen and Czakon, Eqs. (4.1–3)](https://arxiv.org/abs/2112.03795).
The axial factor has no extra positive powers of epsilon.
With \(\gamma=\beta_d\partial_a\log Z\) defined via \(\mu^2\), compute
the finite polynomial before evaluating \(t=-\gamma(a,\epsilon_*)\) and
\(\epsilon_*=-\sum_{i\ge0}\beta_i a^{i+1}\). Thus
\(t=4C_F\beta_0a^2+O(a^3)\). The gamma-function kernel expands as
\[
 1+[-3/2+(2\zeta_2-5/2)\epsilon+(4\zeta_3-9/2)\epsilon^2]t
 +(11/4-5\zeta_2)t^2+O(a^5).
\]

## Independent vector normalization

Let \(p(a,\epsilon)\) be the MS-subtracted polarization at zero logarithm
and \(g(a)\) its additive anomalous dimension, both divided by the free
pole coefficient. The RG equation
\((\partial_L+\beta_d\partial_a-\epsilon)\Pi=g\),
\(L=\log(\mu^2/(-q^2))\), fixes the coefficient of the nonlocal exponential
at criticality. Relative to Born it is
\[
 C_{J,*}=\frac{g(a)+\epsilon_* p(a,\epsilon_*)}
 {1+\epsilon_* p(0,\epsilon_*)}.
\]
We evaluate \(p_0,p_1\) through epsilon squared and \(p_2\) through epsilon
using the new FORM graphs. Fix the first current and insert the second at
each position in aa (three terms), aabb, abba, abab (fifteen total) and abc
(four cubic terms). Distinct chord pairings carry \(C_F^2,C_F^2\) and
\(C_F(C_F-C_A/2)\), respectively. The incoming cubic momenta are the
negatives of the emitted momenta. With the tensor written using emitted
momenta the contracted weight is \(C_F C_A/2\). The inserted Feynman-gauge
polarization uses
\([(3d-2)C_A/2-2(d-2)f]/(d-1)\) times a unit bubble. The gluon and ghost
terms contribute \(3(d-1)/2\) and \(1/2\) in the numerator.
FORCER counts the ex insertion in the MS-bar conversion so the unit bubble
supplies only its G-scheme factor \(1/\epsilon\). The longitudinal sum
vanishes in a separate reduction. Massless tadpoles are scaleless.

The higher inputs \(p_3,g_3,g_4\) follow [Baikov et al., Eqs. (3.5),
(3.13–14)](https://arxiv.org/abs/1206.1284) with a factor
\(3\cdot4^n/4\). We check the finite three-loop polarization and all twelve
colors of the [fourth-order Adler coefficient](https://arxiv.org/abs/1001.3606)
using \(D_4=g_4+3\beta_0p_3+2\beta_1p_2+\beta_2p_1\) at zero epsilon.
