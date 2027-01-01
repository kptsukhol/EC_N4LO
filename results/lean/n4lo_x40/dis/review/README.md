# A spin-two DIS check through three loops

Use \(x=C_F\alpha_s(Q)/(4\pi)\) and \(f=2T_Fn_f/C_F\).
Project onto the ordinary vector-current color factors \(C_F^k\) at each order.
Keep singlet current insertions and independent quartic color tensors separate.
This check uses published DIS moments and free-field normalizations.

## Projection onto the stress tensor

At a conformal point in generic \(d\) near four, there are two parity-even
separated-point tensor structures for two conserved vector currents and the
stress tensor. See [Osborn and Petkou](https://arxiv.org/pdf/hep-th/9307010),
§3 and Eqs. (5.5)–(5.6). Use the free complex scalar and free Dirac field
as templates. Normalize each stress tensor by translations, so its forward
matrix element on a particle is \(2p_\mu p_\nu\).

With unit charge both templates have DIS \(C_2=1\) at spin two.
In the elastic tensor the scalar vertex gives
\((2p+q)_\mu(2p+q)_\nu\), whereas the spin-averaged Dirac trace gives
\(2[p_\mu(p+q)_\nu+p_\nu(p+q)_\mu-g_{\mu\nu}p\cdot q]\).
The \(p_\mu p_\nu\) terms coincide. Only the Dirac tensor has a transverse
response, exhausting its \(F_2\) at Bjorken \(x_B=1\).
The scalar and Dirac values of \(C_L\) are therefore 1 and 0.
In the timelike rest frame the scalar pair current points along the pair
axis, and the spin-summed Dirac tensor is transverse to it. Their values of
\(\ell=L/R\) are likewise 1 and 0.

For a unit sphere of area \(S_d\), the two-point coefficients count the fields as

| Field | \(S_d^2 C_J\) | \(S_d^2 C_T\) |
|---|---:|---:|
| One complex scalar, two real components | \(2/(d-2)\) | \(2d/(d-1)\) |
| One Dirac spinor, \(s=\mathrm{tr}\,\mathbf1\) | \(s\) | \(sd/2\) |

The scalar charge generator rotates the two real components and has
\(-\mathrm{tr}\,t^2=2\). The Dirac spin trace cancels for either \(s=4\)
or \(s=2^{d/2}\).
The forward OPE reads off the coefficients of each template **divided by**
its \(C_T\), since reconstructing the three-point function contracts the
OPE with the stress-tensor two-point function. Thus for DIS projections
\(C_2^T,C_L^T\) the scalar and Dirac weights in the detector rate are
proportional to \(C_L^T(C_J/C_T)_s\) and
\((C_2^T-C_L^T)(C_J/C_T)_D\). The integrated energy Ward identity fixes
each total rate proportional to \(C_J\) with a common kinematic factor.
Writing \(k=(C_J/C_T)_s/(C_J/C_T)_D=(d-1)/[2(d-2)]\) gives

\[
\ell=\frac{k C_L^T}{C_2^T-C_L^T+k C_L^T}
=\frac{(d-1) C_L^T}{2(d-2) C_2^T-(d-3) C_L^T}.
\]

Scalar improvement terms are total derivatives in the forward projection
and along the integrated null ray. The scalar seagull is spin zero.
Local current counterterms have no physical discontinuity. In particular a
local term proportional to \(T\) in the product of currents is excluded by
dimension, since \(2(d-1)-d=d-2<d\). These arguments use separated
correlators, the translation-normalized tensor and the absorptive DIS moment.

## Renormalized mixing and the flavor limit

Use the singlet quark and gluon twist-two operators in the convention
\(T=O_q+O_g\), modulo forward derivatives, traces and unphysical operators.
Momentum conservation gives \((1,1)\gamma=0\). At the fixed point the
other spin-two eigenoperator has a distinct scaling dimension at nonzero
coupling. Its two-point function with \(T\) vanishes at separated points.
Hence the column of stress tensor overlaps is the right null vector of
\(\gamma\), proportional to \((1,-\gamma_{qq}/\gamma_{qg})^t\).
The common normalization cancels in \(\ell\). Equivalently use

\[
 C_i=C_{i,q}+m\,C_{i,g}/f,\qquad
 m=-f\,\gamma_{qq}/\gamma_{qg}.
\]

Form the products at nonzero \(f\). In the ordinary abelian projection
both \(C_{i,g}\) and \(\gamma_{qg}\) carry one factor \(f\), so the reduced
expressions are regular as \(f\to0\). The fixed-point shift
\(\epsilon_*=-\beta_0 a-\beta_1a^2-\cdots\) carries a closed fermion
loop or a nonabelian color factor. After renormalization the shift and the
explicit \(d\)-dependence cannot contribute to the chosen pure powers.
For this projection \(d=4\) gives \(\ell=3 C_L/(4 C_2-C_L)\).
Keeping general colors would require the critical-dimension expansion.

## Exact test

[Larin et al.](https://arxiv.org/pdf/hep-ph/9605317), Table 2 and the
\(N=2\) entries on pp. 29, 30, 34, 36, 38 and 41, give the inputs in
the \(\overline{\mathrm{MS}}\) scheme at \(\mu=Q\). The gluon-column
factor \(n_f\) there includes \(T_F=1/2\). The
[replay](../../../../../scripts/lean/n4lo_x40/dis/review/moments.wls)
uses the anomalous dimensions and \(C_L\) through three loops and \(C_2\)
through two. The [expansion](moments.txt) gives

\[
 X=1-9x+\frac{99}{2}x^2+
 \left(\frac3{10}+\frac{8592}5\zeta_3-2208\zeta_5\right)x^3+O(x^4).
\]

Only after computing this series, the script compares its longitudinal
rate with [Riembau and Son](https://arxiv.org/pdf/2509.02669), Eqs. (9)–(10).
The check leaves the four-loop Wilson coefficients and mixing to be supplied.

~~~bash
set -eo pipefail
/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt \
    -script scripts/lean/n4lo_x40/dis/review/moments.wls \
    | cmp - results/lean/n4lo_x40/dis/review/moments.txt
~~~
