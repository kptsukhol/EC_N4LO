# Ordered phase of the connected VA charge dipole

Take a vector bra at $x$, the vector detector at $y=Rn+u e_0$ and the
three-form ket at zero. Use $n^2=0$, $n^0=1$, mostly minus signature,
$Q^2=\mu^2=1$ and $d=4-2\epsilon$. Strip the common Born tensor and
phase. The assumptions are the single-trace, massless nonsinglet
three-form prescription and the separated-point critical tensor in
`odd.md`. Disconnected axial and massive terms are outside this check.

## Wightman continuation

Order the imaginary time displacements as $x^0-i\eta_1,y^0-i\eta_2,0$
with $\eta_1>\eta_2>0$. Dividing the two continued Euclidean squared
distances by $2R$ leaves $s-u-i0$ and $-u+i0$, where $s=n\cdot x$.
Write $A=d/2-t$, $B=d/2+t$, $2t=\Delta_3-(d-1)$. Use
$$
(z\mp i0)^{-a}=\frac{e^{\pm i\pi a/2}}{\Gamma(a)}
\int_0^\infty d\omega\,\omega^{a-1} e^{\mp i\omega z}.
$$
The $u$ integral enforces equal frequencies. The ordered convolution is
$$
\frac{2\pi e^{-i\pi t}}{\Gamma(A)\Gamma(B)}
\int_0^\infty d\omega\,\omega^{d-2}e^{-i\omega s}.
$$
The hard Wightman line has real positive-energy spectral density
proportional to $(k^2)^t/[\Gamma(B)\Gamma(1+t)]$ with $k=q-\omega n$.
The remaining numerator derivative brings the same factor of $i$ as at
Born level. The spacelike DIS divisor is real. Thus no second timelike
phase enters. This uses the null limit and spectral integration of
`one-point-ec-conformal-bridge/docs/CHARGE_BRIDGE_NLO_PILOT.md` §5.

The reversed matrix element is the conjugate. The conventional $i$
relating the anti-Hermitian three-form to the physical axial insertion
is removed with the antisymmetric Born tensor. The real interference
therefore multiplies the phase-stripped kernel by $\cos(\pi t)$.
Changing which current is the bra conjugates the phase and preserves
the cosine. Taking the modulus instead would drop a physical term.

Since $t=4 C_F\beta_0a^2+O(a^3)$, the coefficient of $t^2$ requires
only $d=4$. Gamma reflection reduces the full kernel there to
$$
\frac{\cos(\pi t)}{(1-t^2)(1+t)(1+t/2)}
\left(\frac{\sin\pi t}{\pi t}\right)^2
=1-\frac32t+\left(\frac{11}4-5\zeta_2\right)t^2+O(t^3).
$$
The cosine alone contributes $-48\zeta_2 C_F^2\beta_0^2$ to both
$\rho_4$ and the matched $x_{40}$ at fixed cut inputs. This affects
FFAA, FFAf and FFff, including $-256\zeta_2/3$ in FFff.

## Absorptive check before Hermitian averaging

Use $a=\alpha_s/(4\pi)$ and $f=T_F n_f$. At $a^{m+1}C_F f^m$ the
single dressed gluon suffices. In real emission the placements of the
cut in its bubble chain occur in conjugate pairs. The axial counterterm
at this flavor power multiplies Born and is real. The ordered imaginary
part therefore tests the **difference** $\Delta_m=V_{m+1}-D_{m+1}$ of
spacelike virtual projections. Using the triangle numerators and bubble
of `scripts/lean/n4lo_x40/dis/charge/odd_chain.wls`, the leading terms
are $\Delta_0=-4+O(\epsilon)$ and $\Delta_1=8/(3\epsilon)+O(1)$.
With $p=4/3$, coupling subtraction gives
$$
 I_n=-\sum_{m=0}^{n-1}\binom{n-1}{m}(p/\epsilon)^{n-1-m}
 \sin[(m+1)\pi\epsilon]\Delta_m.
$$
The finite $I_n(0)$ vanish through fourth order. Substituting
$\epsilon_*=pfa$ at this flavor power gives
$$
\operatorname{Im}X_*=
\pi C_F\left(\frac{16}3fa^2-\frac{32}{27}f^2a^3-
\frac{832}{81}f^3a^4\right).
$$
This equals $-\pi t$ using $t=\beta_{4d}\partial_a\log Z_f^{\rm ns}$
from [Chen and Czakon, Eq. (4.2)](https://arxiv.org/pdf/2112.03795).
It checks the ordered phase at linear order in $t$ independently of the
DIS amplitude. The real quadratic term follows from the convolution
and Hermitian projection. A maximal-flavor cut alone cannot measure it.

Run `WolframKernel -noprompt -script scripts/lean/n4lo_x40/dis/charge/phase.wls` with Wolfram 15.
In `phase.txt` each $I_n$ omits $C_F f^{n-1}$.
