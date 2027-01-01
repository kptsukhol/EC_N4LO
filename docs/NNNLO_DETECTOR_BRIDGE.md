# From critical TJJ to the QCD one-point energy correlator at order a^3

Working baseline: `6f30ac50deb03e19f86460f61c82d3e31763ebfd` on
`physics-reset/lean-reproduction`. This note supplements, rather than changes,
the completed soft-stress numerator calculation and the ongoing QGRAF/FORCER
assignment. No previous QCD source or reduction table is modified.

## Result and qualification

The previously completed leading `CF (TF nf)^2` four-loop numerator is **not**
by itself the physical one-point energy correlator. The missing ingredients
are its current normalization and the lower-order, dimensionally continued
physical detector moments. The soft Euclidean epsilon coefficients cannot be
substituted for those detector moments.

This calculation supplies the leading-nf current normalization analytically,
the required NLO detector term analytically, and a **new independent numerical
calculation of the NNLO CF TF nf detector derivative**. The resulting coefficient
of `a^3 CF (TF nf)^2` in the four-dimensional angular parameter is

    aE3_Fff = 324.582770,  empirical numerical allowance 0.000005.

This allowance is a conservative refinement/map diagnostic, not a statistical
confidence interval or a rigorous error bound. The finest executed quadrature
gives 324.5827697410763. The independently published coefficient is

    14752/45 - 16 zeta(2) + (96/5) zeta(3)
      = 324.5827696933148095183385522569056590174... .

Thus the two agree numerically well inside the quoted allowance. **The finite
residual detector integrals have not been evaluated in closed form here.** This
is not a claim of an exact analytic reproduction of the physical coefficient,
nor of completion of all NNNLO colors.

## 1. The explicit third-order matching equation

Use `a=alpha_s/(4 pi)`, `d=4-2 epsilon`, `f=TF nf`, `TF=1/2`, `mu=Q`, and CDR
with `tr(1)=4`. In the current rest frame the four-dimensional distribution is

    <E(theta)>/[Q/(4 pi)] = 1 + a_E [3 sin(theta)^2/2 - 1].

At general d use the Born-normalized angular quantity

    X(a,epsilon) = -(d-2) a_E^(d) = 1-(d-1) ell_L,
    ell_L = H_L / [(d-2)H_T + H_L].

At the fixed point, the conformal reconstruction and detector operation give

    X(a,epsilon_*(a)) = R_*(a) = U_*(a)/V_*(a),
    U_* = C1/C1,free(d_*),     V_* = CJ/CJ,free(d_*).

This is the physical dimensional detector X, not the off-critical soft-momentum
projection. The critical curve is

    epsilon_* = -beta0 a - beta1 a^2 + O(a^3),
    beta0 = (11/3)CA-(4/3)f,
    beta1 = (34/3)CA^2-(20/3)CA f-4CF f.

Write Taylor COEFFICIENTS (so no additional factorial in x12):

    X = 1+a(x10+epsilon x11+epsilon^2 x12)
         +a^2(x20+epsilon x21)+a^3 x30+...,
    R_* = 1+a rho1+a^2 rho2+a^3 rho3+... .

Direct substitution gives

    rho1 = x10,
    rho2 = x20-beta0 x11,
    rho3 = x30-beta0 x21-beta1 x11+beta0^2 x12.

The required forward formula is therefore

    aE3 = -1/2 [rho3+beta0 x21+beta1 x11-beta0^2 x12].       (1)

State normalization is included by

    rho3 = u3,*-v3,*-v1,* rho2-v2,* rho1.                  (2)

Since X has Born value one at every d, no independent Born-dimensional term
appears in (1). Expanding a_E^(d) instead would introduce the corresponding
geometric terms; they must not be counted again after using X.

**What conformal symmetry does not determine.** Adding
`[epsilon-epsilon_*(a)] G(a,epsilon)` to an off-critical function leaves its
fixed-point restriction unchanged. Consequently critical `C1,CJ` alone do not
determine x21 or x12. The soft Euclidean derivatives used to obtain u3,* are
necessary but different data. This is a genuine matching step, not a change of
notation. At NNLO the analogous missing datum was x11; it was calculated from
the dimensionally regulated tree qqg detector in
`results/lean/nnlo_n1_detector_epsilon.md`.

## 2. The completed numerator and an independent current input

For the leading color, the stored four-loop result gives

    u3,Fff,* = -1424/135+(2464/45)zeta(3)-32zeta(4).

The input is read from `results/lean/soft_nnnlo_nf2/result.json`; its verified
Git blob is `43f27f62805be12497d91fc9b5513b8116ecbaf6`. It is not recomputed here.

The independent general-d large-flavor current result [1], Eqs. (1.5),(1.7), is

    CJ1(d) = eta(d) [3d(d-2)/(8(d-1))
                    (psi1(d/2)-psi1(1))+(d-2)/d],
    eta(d) = -2(d-1)Gamma(d)/
       [Gamma(d/2)^2 Gamma(d/2+1) Gamma(2-d/2)].

The leading fermion-bubble color has `CF/(4f) CJ1(d_*)`, with
`epsilon_*=(4/3)f a` at this leading flavor degree. This follows from the
single exchanged gauge line and its fermion-bubble factors; it is not a
substitution of the timelike R ratio for CJ. Expansion gives

    CJ1(4-2epsilon) = 9epsilon+(18-36zeta(3))epsilon^2
       +[-19/4-(3/5)pi^4+60zeta(3)]epsilon^3+...,
    v1,F,* = 3,
    v2,Ff,* = 8-16zeta(3),
    v3,Fff,* = -76/27+(320/9)zeta(3)-32zeta(4).

The first two entries agree with the earlier independent current data. The
third is new input for this bridge, obtained from [1], not a new four-loop JJ
diagram calculation. Products in (2) have at least CF^2 and cannot contribute
to the single-CF leading-flavor channel. Hence

    rho3,Fff = -116/15+(96/5)zeta(3).                       (3)

The zeta(4) cancels at this stage. Setting `aE3=-rho3/2` would give about
-7.67308, emphatically not the physical coefficient.

## 3. Exact lower-order detector information

The already source-derived NLO longitudinal fraction, with a CF stripped, is

    ell1(epsilon) = 2 exp(gammaE epsilon)
       Gamma(1-epsilon)^2/Gamma(3-3epsilon)
       (3-2epsilon)/(1-2epsilon).

It follows by integrating the dimensionally continued tree qqg current with
the energy detector on the quark, antiquark, and gluon. The Born longitudinal
numerator vanishes at every d. Re-expanding this exact expression gives

    X1 = -(3-2epsilon)ell1
       = -9-(93/2)epsilon
          +[-739/4+(63/2)zeta(2)]epsilon^2+... .           (4)

Thus x11,F=-93/2 and x12,F=-739/4+(63/2)zeta(2). With (3), equation (1) becomes

    aE3,Fff = (2/3)x21,Ff-7216/45
                          +28zeta(2)-(48/5)zeta(3).       (5)

The remaining ingredient is x21,Ff, a TWO-ADDED-LOOP detector coefficient,
not a new four-loop correlator or a four-loop IBP problem.

## 4. Independent NNLO detector calculation: original cut source

At a^2 CF f, two-parton virtual corrections have zero longitudinal response.
For the nonsinglet current, the one-loop qqg amplitude has no nonlocal
fermion-loop term in this color; the external on-shell bubble is scaleless.
The new source is the tree four-parton final state

    J -> q(p1) qbar(p2) q'(p3) qbar'(p4),

plus coupling renormalization `+4 ell1/(3epsilon)`. The flavor-summed piece is
understood here: identical-flavor exchange terms with other color structures
are not this coefficient. Radiative state normalization at this order in
ell_L contributes CF^2, not CF f. Both primary and both secondary detected
partons are included.

Set Q^2=1 and K=p3+p4. Define

    t=K^2, u=(p1+K)^2, v=(p2+K)^2, c=1+t-u-v=2p1.p2,
    A=p1+K, B=p2+K.

With the two powers of g_s and the color factors stripped, the current is

    M^mu = (1/t) [ubar1 (gamma^alpha A/ gamma^mu/u
                           -gamma^mu B/ gamma^alpha/v) v2]
                         [ubar3 gamma_alpha v4].         (6)

Here all scalar products are Minkowski products with positive timelike
invariants. The detector's longitudinal vector is `p_i/E_i-q/Q`; current
conservation removes the q term. Its energy weight leaves `S_i/E_i` where
S_i is the current squared after contraction by p_i. The normalization uses
`W_Born,trace=2(d-2)Q^2`, not its four-dimensional limit.

For the secondary detector w=p3, write

    Gamma_w^alpha = gamma^alpha A/ w//u - w/ B/ gamma^alpha/v.

The sea trace is `4(p3_alpha p4_beta+p4_alpha p3_beta-g_alpha beta t/2)`.
Using the gauge Ward identity gives the polynomial numerator

    S3 = -2t Tr[p1/ Gamma_w^alpha p2/ barGamma_w,alpha]
          -8*4[(w.A)/u-(w.B)/v]^2 Tr[p1/ w/ p2/ w/].     (7)

S3 excludes the common `1/t^2`. `derive.py` computes (7) by the generic-d
Clifford recurrence with tr(1)=4, including the d factors of contracted
indices. It does not read an integrated detector or energy-correlator value.

## 5. Phase space and analytic angular integration

After removing the couplings and the common Born phase volume, the scalar
phase measure is proportional to

    exp(2gammaE epsilon)/Gamma(2-2epsilon)
        * t^(-epsilon) [(uv-t)c]^(-epsilon) dt du dv,      (8)

times normalized two-body decay angles. The primary detector kernel in these
variables, including both q and qbar and the Born-trace normalization, is

    4(d-2)/(d-1) * c/t * [(u-t)^2/(u^2(1-v))
                                 +(v-t)^2/(v^2(1-u))].

Indeed the Dirac equations give
`p1_mu M^mu ~ ubar1[(u-t)gamma^alpha-2p1^alpha K/]v2/u`, and the
normalized sea decay tensor is
`2t(d-2)/(d-1)(-g_alpha beta+K_alpha K_beta/t)`.
The resulting primary trace is
`4t(d-2)^2 c (u-t)^2/[(d-1)u^2]`, before the common `1/t^2`.
The second primary follows by interchange. Direct integration gives P below.

The cube variables are

    0<u,y,w<1,
    t=uy,
    v=y+(1-u)(1-y)w,
    c=(1-u)(1-y)(1-w),
    dt du dv = u(1-u)(1-y) du dy dw.

Thus `uv-t=u(1-u)(1-y)w`. The fully integrated scalar measure reproduces the
standard four-particle phase-volume ratio; at epsilon=0 its dimensionless
integral in this normalization is 1/12.

For the secondary decay set

    h=(u+v)/2, b=sqrt(h^2-t), Y=(v-u)/(2b), z=cos(theta_decay).

The tagged energy fraction is `x3=h-bz`. At fixed z,

    a=2p1.p3 = m-C sqrt(1-z^2) xi,
    m=[h-t-bY-(b-(h-t)Y)z]/2,
    C^2=tc(1-Y^2)/4,
    2p2.p3=h-t-bz-a.

The transverse moments are `<xi^2>=1/(d-2)` and
`<xi^4>=3/[(d-2)d]`. Since (7) is quartic in a, its exact transverse average
is its value at m plus `C^2(1-z^2) S3''/[2(d-2)]` plus
`C^4(1-z^2)^2 S3''''/[8(d-2)d]`. The remaining polar weight is the normalized
`(1-z^2)^(-epsilon)` weight. The generator emits the five coefficients
Cn(epsilon) of `2<S3>_xi/[(d-2)t]` in powers of z.

Let `Jn=<z^n/(h-bz)>`. At epsilon=0, with r=t/(h+b)^2,

    J0=-log(r)/(2b),
    J0'=-2J0+[2Li2(1-r)+log(r)^2/2]/(2b),
    Jn=(h/b)J(n-1)-mu(n-1)/b,
    Jn'=(h/b)J(n-1)'-mu'(n-1)/b.

Here prime means the epsilon derivative at zero, not a momentum derivative;
`mu(2k)=1/(2k+1)` and
`mu'(2k)=mu(2k) sum_{j=0}^{k-1}1/(3/2+j)`, with odd moments zero.
These formulas include the derivative of the normalized decay measure.
They define `F=sum Cn Jn` and its epsilon derivative exactly. Small b/h is
evaluated with a convergent series to avoid cancellation; near the other
endpoint a different, algebraically equal coordinate form is used.

## 6. Explicit analytic collinear subtraction

The endpoint y=0 is the collinear sea-pair limit. Its exact function is

    F0(epsilon)=16/(3-2epsilon) * (1-u)(1-w)/(u+(1-u)w).

Its limiting logarithm coefficients cancel symbolically. The code verifies
F0 and F0' from the actual generated numerator. It is not imposed by pole
cancellation or by a known finite observable.

The integrated primary detectors and secondary reference are, respectively,

    P(e)=8(2-2e)/(3-2e) exp(2gammaE e)/Gamma(2-2e)
       * B(-e,4-2e) B(3-2e,1-2e) B(1-e,2-e)*(3-4e)/(2-3e),

    G(e)=16/(3-2e) exp(2gammaE e)/Gamma(2-2e)
       * B(-e,2-2e) B(3-2e,1-2e) B(2-e,1-e)*(3-4e)/(1-3e).

B is Euler's Beta function. Their first terms are

    P=-4/(3e)-40/3+e[-263/3+2pi^2]+...,
    G=-8/(3e)-280/9+e[-6248/27+4pi^2]+... .

Adding the independently specified coupling CT cancels the pole:

    P+G+4ell1/(3e) = -190/9+e[-5978/27+22zeta(2)]+... .  (9)

The remaining integrals are finite:

    I0=integral_cube (1-u)(1-y)/y * (F-F0),
    I1=integral_cube (1-u)(1-y)/y * [F'-F0'+L(F-F0)],
    L=2-2log(u)-2log(1-u)-log(w)-log(1-w)
                         -log(y)-2log(1-y).             (10)

The constant 2 in L is the normalization derivative in (8). No small-epsilon
numerical cancellation of divergent real and CT integrals is performed.
The desired detector coefficient is

    ell2,Ff(e)=-190/9+I0+e[-5978/27+22zeta(2)+I1]+...,
    x21,Ff=-3 ell21,Ff+2 ell20,Ff.                        (11)

Equations (6)-(11) specify the new calculation independently of the CFT data.

## 7. Executed quadrature and comparison

Use N Gauss-Legendre nodes per cube direction and the endpoint map
`x=s^p/[s^p+(1-s)^p]`, including its exact Jacobian. Executed values are:

| N | p | I0 | I1 | aE3,Fff after the forward bridge |
|---:|---:|---:|---:|---:|
| 64 | 3 | -3.555555725506667 | -56.435557447842044 | 324.58279369955 |
| 96 | 3 | -3.555555572323199 | -56.435546665901883 | 324.58277233991 |
| 128 | 3 | -3.555555558775549 | -56.435545606656277 | 324.58277023949 |
| 96 | 4 | -3.555555555824855 | -56.435545355484369 | 324.58276974108 |

The independent result is x21,Ff=675.62987654... at the finest executed
setting. The finite NNLO moment independently approaches -74/3; this value
was not inserted into (11). The quoted 5e-6 allowance conservatively covers
the differences between the refined node/map choices. It is not derived
from the discrepancy with the literature and is not a formal error bound.

Only AFTER this computation do we use [2], Eq. (7). Its coefficient of
`(alpha_s/pi)^3 CF nf^2` is

    461/360-zeta(2)/16+3zeta(3)/40.

The factor converting to our `a^3 CF (TF nf)^2` is `4^3/TF^2=256`.
This gives the exact benchmark stated at the start. The finest computed
value differs by +4.77615e-8, while the quoted empirical allowance is 5e-6.

One can infer a closed-form candidate for I1 by solving backward from [2].
That inference is NOT an analytic evaluation of (10), and is not used here
to label the forward result exact. Closing the analytic detector comparison
requires direct integration of these finite functions (or independent
matching to dimensionally expanded longitudinal coefficient functions).

## 8. Validation, scope, and reproduction

The original four-fermion current was checked with explicit Minkowski Clifford
matrices in d=4,6,8 at three phase-space points each. Its longitudinal
contraction and both Ward identities agree with the generated generic-d
polynomial. Independent decay-angle cubature agrees with the analytic angular
moments. Central differences of finite-d Jacobi integrals test their epsilon
slopes, with quadratic convergence. The collinear function and derivative
were checked symbolically. A separate connected Wolfram calculation reproduced
the current series, NLO detector expansion, and exact analytic subtraction/CT
terms, without assigning I0 or I1.

A fresh portable generation and N=96,p=4 integration reproduced the result;
its numerical stage took about 18 seconds here. The computation uses NumPy,
SciPy, SymPy and mpmath. It does not use FIRE, FORCER, QGRAF, user-local jobs,
a model audit subagent, or the three-loop energy coefficient as an input.
The quadrature was run with 63 explicit mantissa bits in np.longdouble;
platforms with only double precision should not assume identical accuracy.
This is not an independently authored full scientific review.

From the repository root, select a fresh RUN directory:

    python scripts/lean/nnnlo_detector_nf/derive.py --out RUN
    python scripts/lean/nnnlo_detector_nf/source_checks.py --work RUN --out RUN/checks
    python scripts/lean/nnnlo_detector_nf/collinear_check.py --work RUN --out RUN/checks/collinear.json
    python scripts/lean/nnnlo_detector_nf/integrate.py --work RUN --nodes 96 --map-power 4 --out RUN/quadrature.json
    python scripts/lean/nnnlo_detector_nf/bridge.py --quadrature RUN/quadrature.json --out RUN/bridge.json --compare-literature

The last option performs a posteriori comparison. Without it the bridge
produces its answer without reading or evaluating the energy-correlator
benchmark. Frozen four-loop numerator data are verified by Git blob hash.
The Wolfram file is an optional exact-algebra cross-check, not a requirement
for rerunning production or a second source-generation campaign.

## 9. Remaining NNNLO matching

The all-color return now has an explicit specification: (1)-(2). The NLO x12
is known exactly, and the NNLO Ff x21 is numerically calculated here. The NNLO
FF and FA detector derivatives still require calculation. Their cuts are
more involved than the leading-flavor tree channel (one-loop qqg and other
four-parton channels). The full third-order current normalization and the
remaining four-loop TJJ color coefficients must also be supplied. Neither
this numerical leading-flavor success nor knowing the beta function removes
those inputs. The ongoing QGRAF/FORCER assignment is unaffected.

## References

[1] S. Giombi, G. Tarnopolsky, I. R. Klebanov, *On CJ and CT in conformal QED*,
arXiv:1602.01076, Eqs. (1.5),(1.7). The leading-flavor current coefficient is
used as an independent scalar CFT input, not claimed as newly derived QCD graphs.
https://arxiv.org/abs/1602.01076

[2] M. Riembau and M. Son, *Flow between extremal one-point energy correlators in QCD*,
arXiv:2509.02669v2, Eqs. (7),(8). The benchmark is consulted only for the final
comparison and convention conversion.
https://arxiv.org/abs/2509.02669

[3] Repository, `results/lean/nnlo_n1_detector_epsilon.md`, for the independently
computed dimensional qqg detector, phase space, and distinction between the
spectral current ratio and critical CJ.

[4] Repository, `docs/NNNLO_LEADING_NF2.md` and
`results/lean/soft_nnnlo_nf2/result.json`, for the separately computed four-loop
soft numerator. No change to their source/IBP calculation is made here.
