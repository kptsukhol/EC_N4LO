# NNLO detector moment: analytic double-real result and fixed real–virtual integral

Branch: `physics-reset/lean-reproduction` in `kptsukhol/one-point-ec-conformal-bridge`.
Reduction reviewed: `5c7fcd990056c174596e32bcaf6157bc49db7597`.
This publication is additive. It does not change the concurrent four-loop calculation,
the completed `CF TF nf` detector result, or any Euclidean TJJ calculation.

## 1. Review decision and reproducibility boundary

The achieved reduction is suitable for continuing the calculation. Its published
JSONs contain 27 family-labelled masters, exact rational-d source vectors, and the
component/color separation requested in the original task. The agent reports all
693 queries, 19 specified identities, missing-cut controls, the inverse-energy
control, and the fixed input hashes passing. Those row-level tests are the agent's
reported results; they were **not independently rerun in this review**.

There is one concrete publication defect. At the reviewed commit the directory
`results/lean/nnlo_detector_moments/ibp/tables/` is absent, although the README lists
eight raw tables. A direct fetch of `tables/RR01.tables` returned 404. The repository
ignores `*.tables`. This explains a plausible mechanism, not a demonstrated history.
The existing files should be force-added individually, matching the eight hashes
already recorded in `ibp/check_report.json`. No new solve is needed to repair a
missing tracked artifact. Missing raw rows must never be treated as explicit zeros.

The independent scientific work performed here is:

* An explicit positive-energy final-particle permutation for every one of the 27
  masters, with unit absolute affine loop-map determinant.
* Exact summation of the achieved rational coefficients into six orbits, two of
  which cancel identically in both color combinations.
* Analytic evaluation of the two surviving detector-specific masters, with a
  separate convergent-dimensional numerical normalization check.
* A physical phase-space check of all 604 frozen scalar source terms against the
  achieved-vector transcription at d=8 and d=10. The total FF/FA residuals were
  respectively (-0.73,+0.75) and (+2.13,-0.98) estimated standard errors from zero.
  These Monte Carlo comparisons support, but do not prove, the reduction.

The original review used a compact transcription of the fetched master vectors.
`verify_handoff.py` instead reads the actual repository JSONs and tests their
component/color assembly and orbit sum against the analytic result. This direct
repository-file entrypoint is to be run locally with the publication repair.
It explicitly does not replace the unavailable row-by-row FIRE test.

## 2. Conventions

Use a=alpha_s/(4 pi), d=4-2 epsilon, CDR with tr(1)=4, mu=Q, a flavor-nonsinglet
vector current, and q^2=1. All final-state momenta have positive energy.
Write s_I=(sum_{i in I} p_i)^2 and e_i=2 q.p_i.

The kernels from `NNLO_DETECTOR_FIXED_MOMENT.md` already contain energy weights,
identical-particle factors, the identical-quark exchange factor -2, the physical
gluon-sum correction, and the Born divisor 1/(d-2). None is applied again.
The color assembly is RR_FF=qqgg_FF+ident_exchange and
RR_FA=qqgg_FA-ident_exchange/2.

For the analytic masters, hats denote division by the normalization of [1]:

    S_Gamma = Phi2 [(4 pi)^epsilon/(16 pi^2 Gamma(1-epsilon))]^2.

The conversion from a hatted four-particle master to the bare a^2 longitudinal
coefficient is the common factor

    F(epsilon)=exp(2 gamma_E epsilon)/Gamma(1-epsilon)^2
      =1-zeta2 epsilon^2-(2/3)zeta3 epsilon^3
       +(zeta2^2/2-zeta4/2)epsilon^4+... .

This factor is essential for the pole, finite, and epsilon-linear columns.
It is not the real–virtual phase-space prefactor in Section 6.

## 3. Twenty-seven labels become four surviving integrals

Define the six phase-space orbits before applying S_Gamma or F:

    B = integral dPhi4
    A = integral dPhi4/(s123 s124)
    C = integral dPhi4/(e1 s123 s24)
    E = integral dPhi4/(e1 s123 s124)
    X = integral dPhi4/(s12 s14 s123 s134)
    Z = integral dPhi4/(s12 s13 s24 s34).

`master_permutations.json` contains all 27 literal maps. They permute the complete
set of four outgoing massless particles, so the positive-energy support is
preserved, not merely the algebraic cut equations. Equal index tuples in different
families were not identified without these maps.

The coefficients of A and X sum to **exactly zero** in both FF and FA. Thus

    RR_c = b_c(d) B + c_c(d) C + e_c(d) E + z_c(d) Z.

All four coefficients, including the longer phase-volume polynomials, are in
`results/lean/nnlo_detector_rr_analytic/combined_vectors.json`. The shorter ones are

    c_FF=-4(d-4)(d^2-23d+62)/[(d-3)(d-2)]
    c_FA=-2(d-4)(2d^3+9d^2-120d+220)/[(d-3)(d-2)(2d-7)]
    e_FF=-16(2d-7)(d^3+3d^2-41d+67)/[3(d-3)(d-2)(3d-7)]
    e_FA=2(2d-5)(3d^3+5d^2-124d+236)/[3(d-3)(d-2)(3d-7)]
    z_FF=-(d-4)/(2d-7),      z_FA=(d-4)/[2(2d-7)].

The required depths are B through epsilon^4, C through epsilon^0, E through
epsilon^1, and Z through epsilon^0. These depths follow from the achieved rational
coefficients, not from demanding a finite answer.

### 3.1 Inclusive masters

Equations (4.14) and (4.18) of [1] give

    B_hat = Gamma(1-epsilon)^5 Gamma(2-2epsilon)
             /[Gamma(3-3epsilon) Gamma(4-4epsilon)],
    Z_hat = 5/epsilon^4 -40 zeta2/epsilon^2 -126 zeta3/epsilon +35 zeta4+... .

Our Z maps to the paper's R_8,a by the particle permutation
(old 1,2,3,4)->(new 1,3,4,2). Multiplying by F gives, at the needed depth,

    F Z_hat = 5/epsilon^4 -45 zeta2/epsilon^2
          -(388/3)zeta3/epsilon +(555/4)zeta4+... .

## 4. Analytic evaluation of the detector masters

The new evaluated expressions are

    C_hat = -2 zeta3/epsilon -21 zeta4 + O(epsilon),
    E_hat = 3 zeta3 +epsilon[18 zeta3+(51/2)zeta4]+O(epsilon^2).

F has no linear term; these same displayed coefficients apply in the physical
normalization. The C pole is positive when epsilon<0, as required for a positive
integrand in a convergent dimension.

### 4.1 Reduction to Euler integrals

For E cluster P=p1+p2 and use y=P^2, u=s123, v=s124. The domain is

    0<u,v<1,   max(0,u+v-1)<y<uv.

Put t=u+v and z=sqrt(t^2-4y). In the cluster rest frame

    e1=(t-z cos(theta))/2.

Sequential two-body phase-space factorization gives the normalized measure

    dPhi4/S_Gamma = N(epsilon)
       [y(uv-y)(1+y-u-v)]^(-epsilon) du dv dy
       (1-c^2)^(-epsilon) dc/Beta(1/2,1-epsilon),
    N(epsilon)=Beta(1-epsilon,1-epsilon),     c=cos(theta).

For C instead cluster P=p2+p4, with y=s24,u=s124,v=s234. Then e1=1-v and
s123=1-e4. The angular denominator uses 2-t in place of t. Both calculations reduce
to one-dimensional Euler/hypergeometric integrals. Define

    H_e(x)=2F1(1,1/2;3/2-epsilon;x^2),
    rho=(1-x)/(1+x),
    K_e(x)=x^(2-2epsilon)(1-x^2)^(-epsilon)(1+x)^(4epsilon) H_e(x)^2,
    A_e=Beta(1/2,1-epsilon).

The exact parameter representations are

    E_hat=4 N A_e Beta(1-4epsilon,1-epsilon)
      integral_0^1 dx K_e(x)/(1+x)
          2F1(epsilon,1-4epsilon;2-5epsilon;rho),

    C_hat=4 N A_e Beta(2-4epsilon,-epsilon)
      integral_0^1 dx K_e(x)/(1+x)^2
          2F1(1+epsilon,2-4epsilon;2-5epsilon;rho).

For C start in a convergent negative-epsilon domain and analytically continue.
`master_hypergeom.py` implements these representations. At d=8 the computed
E/B and C/B are 11.10444805288846 and 36.38607156305003; at d=10 they are
10.11953321880485 and 32.18121964601782. The independent phase-space samples agree
within their estimated uncertainties; see `master_convergent_checks.json` and
`numeric_review_d{8,10}.json`.

### 4.2 Explicit expansion and analytic constants

Changing to w=(1-x)/(1+x) reduces the required coefficients to

    E0=2 integral_0^1 dw log^2(w)/(1+w),

    E1=2 integral_0^1 dw log^2(w)/(1+w)
       [6-2log(w)+(1/w-3)log(1-w)-4Li2(1-w)/log(w)],

    C_-1=-integral_0^1 dw log^2(w)/(1-w),

    C0=integral_0^1 dw log^2(w)/(1-w)
       [2log(w)+(3+1/w)log(1-w)+4Li2(1-w)/log(w)].

Endpoint products are interpreted by continuity. These are not fitted constants.
For example, the two nontrivial nested sums needed after dilogarithm reflection are

    integral log(w) Li2(w)/(1-w) dw
       =-sum_{k>n>=1} 1/(k^2 n^2) =-3 zeta4/4,

    integral log(w) Li2(w)/(1+w) dw
       =sum_{k>n>=1} (-1)^(k+n)/(k^2 n^2) =-3 zeta4/16.

Both integrals run from 0 to 1. The second sum follows from
[(sum (-1)^n/n^2)^2-zeta4]/2, and zeta2^2=5 zeta4/2.
Together with Li2(1-w)=zeta2-Li2(w)-log(w)log(1-w),

    integral log^3(w)/(1-w) dw=-6 zeta4,
    integral log^3(w)/(1+w) dw=-(21/4)zeta4,
    integral log^2(w)log(1-w)/w dw=-2 zeta4,

these give E0=3 zeta3, E1=18 zeta3+51 zeta4/2,
C_-1=-2 zeta3, and C0=-21 zeta4 exactly.

## 5. Bare double-real result

Including F, but **not** real–virtual, coupling renormalization, or total-rate
normalization, the achieved result is

    L2_RR,FF = 12/epsilon^2 +96/epsilon
      +861/2-108 zeta2+96 zeta3
      +epsilon[22148/15-864 zeta2-(1208/5)zeta3+1032 zeta4]+O(epsilon^2),

    L2_RR,FA = 6/epsilon^2 +69/epsilon
      +2888/5-54 zeta2-(224/5)zeta3
      +epsilon[375957/100-621 zeta2-(3404/25)zeta3-(2364/5)zeta4]
      +O(epsilon^2).

The epsilon^-3 terms cancel between B and Z by substitution of independently
obtained master values. The remaining infrared poles are not discarded.
`derive.py` reproduces all coefficients and retains the separate B,C,E,Z pieces.
No real–virtual or known total-rate value enters that script.

## 6. The real–virtual problem is now a fixed integral, not an amplitude-design task

The exact-d one-loop current tensor coefficients in [2], Eqs. (2.21)–(2.24), provide
the missing qqg source. Crucially these are the CDR tensor coefficients, **not**
the four-dimensional helicity finite remainders. The latter would lose the
required evanescent terms.

`tensors.py` contracts Eqs. (2.12)–(2.14) with each detected momentum and the
literal tree amplitude. It keeps tr(1)=4 and d-dimensional gluon sums. Each basis
tensor obeys the current and gluon Ward identities in the supplied checks. The
squared tree contraction gives

    S1=2 s12(d-2),   S2=2 s12(d-2),   S3=8 s12.

Their energy-weighted integral independently reproduces

    L1=3+(35/2)epsilon+[293/4-(21/2)zeta2]epsilon^2+... .

The charge-conjugation identities for the six A tensors are checked. After
contraction, their pairs can be combined under the phase-space integral.
`source.py` transcribes the published rational-d coefficient functions, performs
this contraction and the exact final-particle relabelings, and uses

    1/N = CA-2CF

to return the two color sources with their overall Born CF understood.
The trace/Ward tests do not constitute a separate recalculation of the literature
one-loop coefficient functions. No new diagrams or arbitrary-N distributions are
needed in the next task.

### 6.1 Complete fixed scalar integrand

Set x=s12, y=s13, z=1-x-y=s23. There are only three scalar objects left:
Bub(1), Bub(x), and Box6(y,z,1). Their exact rational coefficients are in
`rv_scalar_coefficients.json` and `.wl`. Denote those coefficients by c1,cx,c6.
With all normalizations explicit, the bare contribution is

    L2_RV,c = P(epsilon) integral_Delta dx dy (xyz)^(-epsilon)
       { [c1,c(d,x,y)+cx,c(d,x,y) x^(-epsilon)]/[epsilon(1-2epsilon)]
           +c6,c(d,x,y) b6(y,z;epsilon) },

    P(epsilon)=4 exp(2 gamma_E epsilon)
       Gamma(1+epsilon)Gamma(1-epsilon)/Gamma(1-2epsilon) cos(pi epsilon)
      =4[1-4 zeta2 epsilon^2-(8/3)zeta3 epsilon^3+...],

    Delta: x>0, y>0, x+y<1.

The one-loop amplitude convention in [2] is alpha_s/(2pi). Its conversion to a,
together with 2 Re(tree*loop), gives the 4 in P. The time-like scalar phase gives
cos(pi epsilon). The common i/(16pi^2) and (4pi)^epsilon scalar-loop factors have
been stripped before this formula; their coupling/phase-space conversion is
included in P. No additional interference, color, Born, or S_epsilon factor is due.
The bubble's remaining r_Gamma factor is already in P.

### 6.2 Independently checked box through epsilon

A direct Feynman-parameter representation of the normalized one-mass box is

    b6(y,z;epsilon)=-1/(1-2epsilon) integral_0^1 dt du
      [y t u+z(1-t)(1-u)+t(1-u)]^(-1-epsilon)

    =-1/[epsilon(1-2epsilon)] integral_0^1 dt
       [(y t)^(-epsilon)-(z+(1-z)t)^(-epsilon)]/(z+x t).

Define a=-x/z, b=-x/y, c=-x/(yz), and

    F2=Li2(a)+Li2(b)-Li2(c)-log(y)Li1(a)-log(z)Li1(b),
    F3=Li3(a)+Li3(b)-Li3(c)-log(y)Li2(a)-log(z)Li2(b)
         +[log^2(y)Li1(a)+log^2(z)Li1(b)]/2.

Then

    b6=F2/x+epsilon(F3+2F2)/x+O(epsilon^2).

The parameter integral and the classical-polylogarithm expression were compared
at three nonsingular kinematic points at 45-digit working precision. Their finite
and epsilon coefficients agree to about 10^-44 or better; the actual residuals are
recorded in `box6_parameter_checks.json`. This checks the scalar epsilon derivative
independently of the final NNLO rate.

### 6.3 Preliminary integration and what is not established

The epsilon expansion is taken at the integrand level; there is **no Laurent fit
to an assumed pole structure**. Endpoint-clustered Gauss–Legendre quadrature on
x=1-r, y=rt gives the following epsilon-linear values:

| Nodes per coordinate | RV_FF,1 | RV_FA,1 |
|---:|---:|---:|
| 200 | -975.3712289520954 | -1344.5399976842737 |
| 400 | -975.3712289558439 | -1344.5399956652357 |

The exact expected pole/finite checks, not used to construct the integrand, are

    RV_FF = -12/epsilon^2-96/epsilon
              -438+108 zeta2-96 zeta3+epsilon*rho_FF+...,
    RV_FA = -6/epsilon^2-58/epsilon
              -446+54 zeta2+40 zeta3+epsilon*rho_FA+... .

The numerical pole/finite columns agree with these checks. The finite references
follow from the independently known longitudinal rate [3], Eq. (27), after the
specified RR and normalization columns are separated. They are not substituted
for a missing computation of rho_FF or rho_FA.

**The displayed rho values are numerical previews, not certified enclosures or
proven rational-zeta expressions.** The code uses finite-precision quadrature and
a truncated convergent series for Li3 at negative arguments. Node variation is
useful evidence of convergence but is not an error proof. Improving this point is
the remaining local symbolic/high-precision task, rather than another cut-IBP solve.

## 7. Conversion to the detector coefficients

The original convention is

    ell2,FF=L2_RR,FF+L2_RV,FF-L1 R1,
    ell2,FA=L2_RR,FA+L2_RV,FA-(11/(3epsilon))L1,
    X=1-(3-2epsilon)ell_L,
    x21,c=-3 ell2,c;1+2 ell2,c;0.

The known columns, counted once, are

    -L1 R1=-9+epsilon[-120+72 zeta3]+...,
    -(11/(3epsilon))L1=-11/epsilon-385/6
          +epsilon[-3223/12+(77/2)zeta2]+... .

Consequently the finite longitudinal fractions are -33/2 in FF and
2023/30-(24/5)zeta3 in FA, agreeing with [3]. Combining the *preliminary* RV slopes
with the exact RR and known columns gives

    x21,FF approximately 347.91661,
    x21,FA approximately -1415.30733.

These should not yet replace a finalized analytic detector result or be promoted
to a full-color conformal-to-four-dimensional continuation. The completed nf result
is not recomputed in this publication.

## 8. Reproduction and next local task

Exact RR substitution, without a solver:

    python scripts/lean/nnlo_detector_rr_analytic/derive.py --out SCRATCH/rr.json

Direct achieved-vector/orbit verification, after recovering the already existing
raw tables and identifying the original immutable PREP directory:

    python scripts/lean/nnlo_detector_rr_analytic/verify_handoff.py \
      --prepared PREP --require-tables --out SCRATCH/rr_handoff_check.json

The supplied optional `phase_check.py` is the convergent-dimensional physical
check; repeating it is not required by the next task. It reads actual repo vectors.

The fixed real–virtual assignment is
`tasks/lean/NNLO_DETECTOR_RV_FIXED_MOMENT_INTEGRALS.md`.
For Wolfram, load `scripts/lean/nnlo_detector_rv_moment/rv_integrands.wl` and use
`RVIntegrand["FF",1]` or `RVSquareIntegrand["FA",1]`. The latter includes the unit
square Jacobian. This Wolfram entrypoint is supplied but was not run by the lead;
the Python source generation, tensor checks, scalar checks and quadrature were run.
The relocated `source.py` and expansion scripts reproduced their published
coefficient JSONs byte-for-byte in the final packaging check.

Python regeneration uses `tensors.py`, `source.py`, `integrand_checks.py`,
`numeric_moment.py --build`, and `stable_numeric.py --make`. The default data
directory is `results/lean/nnlo_detector_rv_moment`; set `DETECTOR_RV_RESULT_DIR`
to a task-owned copy for scratch. `stable_numeric.py 200 3` reproduces the first
preview. It is not the acceptance criterion for the high-precision task.

`assemble.py` derives and checks the final two x21 formulas from the separate
columns. It accepts symbolic or decimal rho inputs and never promotes decimal
input to an error-certified value. `check_box.py` optionally reproduces the
independent one-dimensional scalar checks; neither requires FIRE.

## References

[1] A. Gehrmann-De Ridder, T. Gehrmann and G. Heinrich, *Four-Particle Phase Space
Integrals in Massless QCD*, arXiv:hep-ph/0311276, especially Eqs. (3.4), (4.13),
(4.14), and (4.18).

[2] L. W. Garland, T. Gehrmann, E. W. N. Glover, A. Koukoutsakis and E. Remiddi,
*Two-Loop QCD Helicity Amplitudes for e+e- -> 3 Jets*, arXiv:hep-ph/0206067v2,
Eqs. (2.12)–(2.24) and (2.33)–(2.37). Use its exact-d tensor coefficients, not its
four-dimensional helicity remainders. Scalar-integral conventions can also be
checked in Appendix A of arXiv:hep-ph/0112081.

[3] P. J. Rijken and W. L. van Neerven, *O(alpha_s^2) Contributions to the
longitudinal fragmentation function in e+e- annihilation*, arXiv:hep-ph/9604436,
Eq. (27). Used only as a finite-rate validation, not as an epsilon-slope input.
