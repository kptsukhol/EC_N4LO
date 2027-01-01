# Integrated one-loop square for the N³LO longitudinal numerator

[series.wl](series.wl) gives the complete bare three-parton one-loop square
\(VV^\ast R\). The rows multiply \(C_F^3,C_F^2 C_A,C_F C_A^2\) in that order.
The columns are \(\epsilon^{-4},\ldots,\epsilon^1\) at
\(a^3=(\alpha_s(Q)/(4\pi))^3\). **H[a,b,...] denotes \(G(a,b,\ldots;1)\)
with kernels \(dt/(t-a)\)**, including for \(a=1\). Each word converges
at both ends. The [decimal values](numeric.wl) provide a separate check
of subsequent color assembly. This single cut still has poles.

Replay from the repository root with
\(\texttt{bash scripts/lean/n4lo_x31/vvstar/replay.sh}\).
The script runs Wolfram 15 and the existing NNLO Python routines in a
fresh temporary directory and compares the analytic file byte for byte.

## Measurement and normalization

We use the same CDR tensors and exact one-loop coefficients as the NNLO
real–virtual calculation, from [Garland et al., equations (2.11)–(2.15)
and (2.21)–(2.24)](https://arxiv.org/pdf/hep-ph/0206067).
The quark, antiquark and gluon momenta are \(p_1,p_2,p_3\), with
\(x=s_{12},y=s_{13},z=s_{23}\) in units of \(Q^2=1\).
For each \(p_i\) we sew all pairs of seven tensors with the physical
gluon sum and divide the resulting Gram matrix by
\((d-2)2q\cdot p_i\). The tree test gives the three unweighted
contractions \(2x(d-2),2x(d-2),8x\). No extra energy weight is applied.
Charge conjugation exchanges \(y,z\) and the associated bubble and box
labels before squaring. The tensor coefficients of \(1/N\) and \(N\)
give the \(C_F,C_A\) coefficients \(-2 A_{1/N}, A_N+A_{1/N}\).
The mixed product occurs twice. The external color is \(C_F\).
There is one open quark line and a single gluon. External massless
self energies are scaleless, and the vector loop with two gluons
vanishes by charge conjugation. No singlet or \(n_f\) amplitude remains.

Write \(X=x^{-\epsilon}\) and similarly for \(Y,Z\). Define
\(F_x=\epsilon^2(1-2\epsilon)x b_6(y,z)\) and its permutations in the
[NNLO box convention](../../../../docs/NNLO_DETECTOR_RR_ANALYTIC_AND_RV_HANDOFF.md).
The seven scalar entries are \(U=(1,X,Y,Z,F_x,F_y,F_z)\).
After stripping \(1/[\epsilon^2(1-2\epsilon)]\) per amplitude the bubble
of virtuality \(x\) becomes \(\epsilon X\), the box in \(y,z\) becomes
\(F_x/x\). The common factor for the reduced square is
\[
 \frac{4 e^{3\gamma_E\epsilon}\Gamma(1+\epsilon)^2
            \Gamma(1-\epsilon)^3}
      {\epsilon^4(1-2\epsilon)^2\Gamma(1-2\epsilon)^2}.
\]
The conversion from \(\alpha_s/(2\pi)\) is squared. The two timelike
phases cancel under complex conjugation. One phase-space factor
\(e^{\gamma_E\epsilon}/\Gamma(1-\epsilon)\) and two loop factors
\(e^{\gamma_E\epsilon}r_\Gamma\) are included.

## Integration

Expanding the single-parameter box of the NNLO handoff gives
\(F_x=Y L(-x/z)+Z L(-x/y)-L(-x/(yz))\), where
\(L(t)=\sum_{k\ge1}\epsilon^k\mathrm{Li}_k(t)\). Thus
\[
 dF_x/\epsilon=F_x\,d\log(x/(yz))
  -(Y-1)d\log((1-y)/z)-(Z-1)d\log((1-z)/y).
\]
We apply this to the 28 entries \(V_{ij}=(xyz)^{-\epsilon}U_iU_j\)
for \(i\le j\). With \(r=1-x,\ z=r-y\), their equation has constant
residues \(A_i,B_b\) multiplying \(\epsilon\,d\log(y-a_i)\) and
\(\epsilon\,d\log(r-b)\), where \(a=(0,1,r,r-1)\) and \(b=0,1\).
Partial fractions and integration by parts reduce all inner integrals
to \(J_i=\int_0^r V\,dy/(y-a_i)\). Differentiation gives
\[
 dJ_i/\epsilon=\sum_b B_b J_i\,d\log(r-b)+
 \sum_{k\ne i} A_k(J_i-J_k)d\log(a_i-a_k).
\]
Only the letters \(0,1,2\) occur. The same rational reduction removes
outer higher poles. For both reductions we subtract a row primitive
\(Q\) by subtracting \(Q'+\epsilon Q M\), with \(M\) the corresponding
matrix of rational kernels. Each subtraction is checked algebraically.

These identities use continuation from negative \(\epsilon\). The
phase suppresses endpoint powers and the parameter representation
bounds a box as its opposite invariant vanishes. In the inner variable
a double pole at a phase-space boundary occurs only for the square
of the corresponding vanishing \(F\). In the outer variable the
higher poles at \(r=0\) can be suppressed at sufficiently negative
\(\epsilon\) before continuation. At \(r=1\) the integrated vectors
vanish for negative \(\epsilon\), since even when two letters collide
the simple kernels cost at most logarithms and \(x^{-\epsilon}\)
suppresses them. The entire row of \(1/(r-1)\) residues is verified
to lie in the row space of the residue matrix there, so integrating
\(dJ\) removes it exactly.

At small \(r\), set \(y=rt,\ z=r(1-t)\). The leading box boundary
follows from \(1-L(-s) \sim \Gamma(1+\epsilon)\Gamma(1-\epsilon)s^\epsilon\)
for large \(s\) near \(\epsilon=0\), by the Euler integral for
\({}_2 F_1(1,-\epsilon;1-\epsilon;-s)\).
It gives \(F_x\to Y+Z-1-\Gamma(1+\epsilon)\Gamma(1-\epsilon)YZ\)
and \(F_y,F_z\to0\). The \(1/y,1/(y-r)\) integrals of \(Y^p Z^q\)
are beta functions times \(r^{-(p+q)\epsilon}\), while the other two
kernels are power suppressed. Each exponent is checked against the
outer residue matrix. We integrate these powers against \(dr/r\)
before expansion. The rest consists of shuffle-regularized GPLs.
The two logarithmic integrations can supply at most two further
poles beyond the explicit fourth-order pole. All rational rows
are retained through order seven, and their zeroth order vanishes.
The highest required GPL weight is six.

Path reversal maps the GPLs to alternating Euler sums. Integer
shuffle, stuffle, distribution and \(t=(1-s)/(1+s)\) identities
reduce them by rational row reduction. Splitting the paths at
\(1/2\) and summing convergent series checks all original and
reduced columns with absolute differences below \(10^{-43}\).

## Independent integration check

For the complete \(F_z^2\) coefficient of \(C_F^3\) before relabeling,
direct two-dimensional tanh–sinh quadrature of the dilogarithms and
trilogarithms gives \(599.0970092192675106857\) at order
\(\epsilon^1\). The differential-equation calculation gives
\(599.0970092192675107248\). The absolute difference drops from
\(5.2\,10^{-13}\) to \(3.91\,10^{-17}\) as the step goes from \(1/8\)
to \(1/12\). This checks one box-square integral independently of
both IBP stages. Both calculations use the same one-loop source.
