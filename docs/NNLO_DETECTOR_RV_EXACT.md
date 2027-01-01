# Exact real–virtual integration and completion of NNLO dimensional detector matching

This calculation closes the two epsilon-linear integrals left unevaluated in
`docs/NNLO_DETECTOR_RR_ANALYTIC_AND_RV_HANDOFF.md`. It uses that handoff's fixed
one-loop current coefficients and normalization. It does not regenerate the
amplitude, rerun the double-real reduction, or change the four-loop Euclidean
workstream. All expressions below use

\[
 a=\frac{\alpha_s}{4\pi},\qquad d=4-2\epsilon,\qquad \mu=Q,
 \qquad \operatorname{tr}{\bf1}=4,\qquad X=1-(3-2\epsilon)\ell_L.
\]

The new result is an analytic integration, not a rational/zeta fit to the earlier
quadrature and not an inference from expected infrared cancellation.

## 1. Completed results

With the color factors stripped, the bare real–virtual moments are

\[
\begin{aligned}
L^{RV}_{2,FF}={}&-\frac{12}{\epsilon^2}-\frac{96}{\epsilon}
 -438+108\zeta_2-96\zeta_3\\
&+\epsilon\left[-1580+744\zeta_2+216\zeta_3-812\zeta_4\right]
 +O(\epsilon^2),\\[2mm]
L^{RV}_{2,FA}={}&-\frac{6}{\epsilon^2}-\frac{58}{\epsilon}
 -446+54\zeta_2+40\zeta_3\\
&+\epsilon\left[-2760+602\zeta_2+44\zeta_3+344\zeta_4\right]
 +O(\epsilon^2).
\end{aligned}
\]

In particular,

\[
\begin{aligned}
\rho_{FF}&=-1580+744\zeta_2+216\zeta_3-812\zeta_4
 =-975.3712289558913771291746747203124\ldots,\\
\rho_{FA}&=-2760+602\zeta_2+44\zeta_3+344\zeta_4
 =-1344.5399956217139988045123189624273\ldots .
\end{aligned}
\]

Combining these with the already integrated double-real sources, coupling
renormalization, and state normalization gives the **complete** new slopes

\[
\boxed{x_{21,FF}=\frac{3187}{5}+360\zeta_2
                   -\frac{696}{5}\zeta_3-660\zeta_4},
\]
\[
\boxed{x_{21,FA}=-\frac{154357}{75}-\frac{117}{2}\zeta_2
                   +\frac{6672}{25}\zeta_3+\frac{1932}{5}\zeta_4}.
\]

Their numerical values are 347.9166088961947862... and
-1415.307332422738260..., respectively. These are dimension derivatives of the
physical detector, not of the Euclidean soft projection. The result concerns the
nonsinglet current and the same full-dimensional Born normalization as the
previous calculation.

## 2. Frozen inputs and what is new

The two inputs, read without alteration, are:

| File | SHA-256 |
|---|---|
| `results/lean/nnlo_detector_rv_moment/rv_expanded_coefficients.json` | `37716f476af6342864213b486c1576e41125d9e09701757e49c65ea165b07f39` |
| `results/lean/nnlo_detector_rr_analytic/rr_laurent.json` | `beac6df9cf668075aa96a440997f433eaad573d778c48a8033a08dfc404c990a` |

Only the first enters construction and integration of the real–virtual source.
The second is read afterward for the final detector assembly. The known finite
longitudinal rate is also compared only after integration; it is not used to
supply any integration constant.

The fixed source comes from the exact-dimensional current-tensor coefficients
of Garland et al., arXiv:hep-ph/0206067v2, with the contractions, scalar-integral
normalization and timelike phase already implemented in the previous handoff.
This continuation is not an independently authored second derivation of those
QCD tensor coefficients or of the earlier double-real sources.

## 3. The integral and its normalization

Set

\[
x=s_{12},\qquad y=s_{13},\qquad z=1-x-y=s_{23},\qquad
\Delta=\{x,y,z>0\}.
\]

The supplied bare source is

\[
L^{RV}_{2,c}=P(\epsilon)\int_\Delta dx\,dy\,(xyz)^{-\epsilon}
\left\{\frac{c_{1,c}+c_{x,c}x^{-\epsilon}}{\epsilon(1-2\epsilon)}
+c_{6,c} b_6(y,z;\epsilon)\right\},
\]

where all rational coefficients are in the frozen JSON. The common factor is

\[
P(\epsilon)=4\left[1-4\zeta_2\epsilon^2
                         -\frac83\zeta_3\epsilon^3+O(\epsilon^4)\right].
\]

The factor 4 includes the amplitude-coupling conversion and tree–loop
interference. No additional interference, symmetry, color, phase-volume or
Born factor is introduced here. The phase expansion and explicit bubble poles
are retained before integration.

Write the box as

\[
b_6=\frac{F_2}{x}+\epsilon\frac{F_3+2F_2}{x}+O(\epsilon^2).
\]

The original coupled trilogarithms in F3 are specified in the preceding handoff.
The following identities are useful on the positive physical simplex:

\[
F_2=-\operatorname{Li}_2(1-y)-\operatorname{Li}_2(1-z)
                         -\log y\log z+\zeta_2,
\]
\[
\boxed{\partial_xF_3=
\left(\frac1x+\frac1z\right)F_2
-\frac{\log^2y}{2z}-\frac{\log^2z}{2(1-z)}}\qquad(y\text{ fixed}).
\]

The second follows by differentiating the three trilogarithms, applying
`d Li_n(a)=Li_(n-1)(a) d log a`, and collecting precisely the original F2.
It is also checked numerically at three nonsingular points against that original
expression, independently of any phase-space integration.

## 4. Remove the coupled trilogarithms before integrating

The phase measure, F2 and F3 are symmetric under y <-> z. Average each rational
coefficient under that exchange, then use the exchange to write the two equal
pole contributions with denominator 1-y. This is an equality **under the
integral**, not a pointwise replacement. The code checks that each resulting
coefficient difference is exactly antisymmetric under y <-> z.

For q_c = c_(6,c;0)/x, this gives particularly short coefficients:

\[
\begin{aligned}
q_{FF}&=4-\frac2x+\frac{4(1-x)}{1-y},\\
q_{FA}&=-4+\frac1x+\frac2{1-x}+\frac{2(2x-1)}{1-y}.
\end{aligned}
\]

In the same representation q_(6,FF;1)+2q_FF=0, while
q_(6,FA;1)+2q_FA=2/(1-x). Define rational/logarithmic primitives, with y fixed,

\[
\begin{aligned}
A_{FF}={}&4x+\frac{4x-2x^2}{1-y}-2(1-y)-4
                          -2\log x+2\log(1-y),\\
A_{FA}={}&-4x+\frac{2x^2-2x}{1-y}+2(1-y)+2
 +\log x-\log(1-y)-2\log(1-x)+2\log y.
\end{aligned}
\]

They obey exactly `partial_x A_c=q_c` and `A_c(1-y,y)=0`. Therefore

\[
\int_\Delta q_cF_3=-\int_\Delta A_c\,\partial_xF_3.
\]

The upper boundary vanishes because A_c vanishes there and F3 has only
logarithmic endpoint growth. At x=0, F3 is power suppressed at fixed y while
A_c grows at most logarithmically. The joint corner regions also vanish under a
common cutoff: the rational ratios x/(1-y) and x^2/(1-y) are bounded by the
simplex, and the corner contributions are bounded by a positive cutoff power
times powers of its logarithm. No divergent boundary contribution is simply
assigned zero. This integration by parts removes F3 entirely and leaves only
rational functions, logarithms and dilogarithms.

The exact transformed integrands, including the bubble pieces, are generated
by `build.py`; no decimal constants or target coefficients occur in that module.

## 5. Integrating the two variables in an iterated-integral basis

Use r=1-x, keeping 0<y<r. We use GPLs with the convention

\[
G(a,w;t)=\int_0^t\frac{du}{u-a}G(w;u),\qquad
G(\varnothing;t)=1,\quad G(0;t)=\log t.
\]

In particular `G(1;t)=log(1-t)`, so this GPL convention differs by signs from
some HPL definitions. All inner letters belong to {0,1,r,r-1}. For example,

\[
\log z=\log r+G(r;y),\qquad \log y=G(0;y),
\]
\[
\operatorname{Li}_2(x+y)=\operatorname{Li}_2(x)
                  -\log r\,G(r-1;y)-G(r-1,r;y).
\]

The rational coefficients are partial-fractioned at exactly those four letters.
For q=Q'+sum_a c_a/(y-a), the primitive is constructed by the terminating rule

\[
\int qG(w;y)dy=QG(w;y)+\sum_a c_aG(a,w;y)
-\int\frac{Q}{y-w_1}G(\mathrm{tail}(w);y)dy.
\]

Each last term has shorter word length. This is ordinary integration by parts,
not a new loop-IBP/Laporta solve. Products are expanded by the exact shuffle
identity, and rational cancellations are carried out over Q(r,y).

At y=r, remove endpoint-singular first letters and trailing zero letters by
shuffle identities, retaining the endpoint logarithm symbolically. The finite
moving-letter GPLs can then be converted to GPLs in r by their differential:

\[
dG(a_1,\ldots,a_n;r)=\sum_iG(a_1,\ldots,\widehat a_i,\ldots,a_n;r)
\,d\log\frac{a_{i-1}-a_i}{a_{i+1}-a_i},
\]

with a_0=r and a_(n+1)=0, applied to the convergent, shuffle-regularized words.
Coincident-letter differences with identically zero variation contribute zero;
endpoint regularization is performed before this formula is used. The kernels
are only 1/r, 1/(r-1) and 1/(r-2). The r=0 boundary values are zero when a word
contains a letter that stays away from zero; the remaining words give ordinary
convergent multiple zeta values. These boundary values fix the integration
constants independently of the QCD observable.

After the inner integration, the epsilon-linear column in each color contains
39 rational-coefficient GPL terms. The same terminating rational-primitive rule
performs the outer integration. The published outer primitive has 39 terms per
color and weight at most four. Both the inner and outer derivatives are checked
exactly against their respective integrands, coefficient by coefficient. The
complete endpoint sums, rather than individual singular terms, are evaluated.

## 6. A common nontrivial constant cancels; it need not be guessed

Some outer GPLs have the letter 2. At r=1, path reversal t -> 1-t maps them to
GPLs with letters {-1,0,1}. Their needed endpoint combinations can be expressed
as

\[
\begin{aligned}
S&=G(0,2,1;1)+G(2,0,1;1)=\frac58\zeta_3,\\
T&=\frac12\int_0^1\frac{\log(1+t)\log^2(1-t)}{t}\,dt,\\
U&=-\int_0^1\frac{\log t\log(1+t)\log(1-t)}{t}\,dt,\\
V&=\int_0^1\frac{\log t\operatorname{Li}_2(-t)}{t-1}\,dt.
\end{aligned}
\]

Exact shuffle, stuffle, and distribution identities give

\[
\boxed{T=\frac14V+\frac{51}{64}\zeta_4,\qquad
       U=-\frac12V-\frac{17}{32}\zeta_4.}
\]

For clarity, the relations are generated algorithmically in `eulersums.py`.
GPL words are converted to colored strictly nested sums. The product relation
comes from splitting the summation domains; the distribution relation is the
termwise identity

\[
\sum_{\sigma_1,\ldots,\sigma_k=\pm1}
\operatorname{Li}_{s_1,\ldots,s_k}(\sigma_1,\ldots,\sigma_k)
=2^{k-\sum s_i}\zeta(s_1,\ldots,s_k),\qquad s_1\ge2.
\]

For products involving the single divergent weight-one word, the shuffle-
regularized double-shuffle relation is used; this is not the arbitrary
subtraction of a divergent physical integral. Linear algebra over exact
rationals derives the displayed relations. The ordinary weight-four identities
include zeta(3,1)=zeta4/4, zeta(2,2)=3zeta4/4 and zeta2^2=5zeta4/2.
No numerical relation search is performed.

Crucially the FF endpoint contains `-56T+44U+36V=-68 zeta4`, while the FA
endpoint contains `38T-31U-25V=(187/4)zeta4`. Thus V cancels in both colors.
There is no need to determine its separate polylogarithmic closed form. The
remaining endpoint logarithms cancel using S=5zeta3/8 and
G(2,1;1)=zeta2/2, G(2,1,1;1)=-3zeta3/4.

This is why restricting the answer to a zeta basis *before* doing the integral
was unnecessary. The cancellation follows from the computed coefficients.
Independent one-dimensional quadratures check the two T/U identities at
40-digit working precision, but do not establish or define them.

## 7. Integrated bare columns before the common prefactor

The direct endpoint evaluation produces

| Color | epsilon^-2 | epsilon^-1 | epsilon^0 | epsilon^1 |
|---|---|---|---|---|
| FF | -3 | -24 | -219/2+15zeta2-24zeta3 | -395+90zeta2+46zeta3-203zeta4 |
| FA | -3/2 | -29/2 | -223/2+(15/2)zeta2+10zeta3 | -690+(185/2)zeta2+7zeta3+86zeta4 |

Multiplication by P(epsilon) in Section 3 gives the real–virtual Laurent series
in Section 1. Its epsilon^2 and epsilon^3 coefficients multiply lower poles and
must not be omitted. The pole and finite reference values are recovered by the
integration; they are not inserted into the new epsilon-linear column.

## 8. Infrared cancellation and detector normalization

The earlier double-real columns are reused unchanged. For FF their double and
simple poles are +12 and +96, canceled by the calculated RV poles -12 and -96.
For FA the RR poles +6,+69 combine with RV -6,-58 and coupling counterterm -11
in the simple pole. Thus the complete negative-power coefficients vanish.

The separately derived normalization terms, counted once, are

\[
-L_1R_1=-9+\epsilon(-120+72\zeta_3)+O(\epsilon^2)\quad(FF),
\]
\[
-\frac{11}{3\epsilon}L_1=-\frac{11}{\epsilon}-\frac{385}{6}
+\epsilon\left(-\frac{3223}{12}+\frac{77}{2}\zeta_2\right)+\cdots
\quad(FA).
\]

Adding all columns gives

\[
\ell_{2,FF}=-\frac{33}{2}
+\epsilon\left[-\frac{3352}{15}-120\zeta_2
                      +\frac{232}{5}\zeta_3+220\zeta_4\right]+\cdots,
\]
\[
\ell_{2,FA}=\frac{2023}{30}-\frac{24}{5}\zeta_3
+\epsilon\left[\frac{54824}{75}+\frac{39}{2}\zeta_2
                    -\frac{2304}{25}\zeta_3-\frac{644}{5}\zeta_4\right]
+\cdots .
\]

Finally x_(21,c)=-3 ell_(2,c;1)+2 ell_(2,c;0). Both finite and linear coefficients
come from the assembled integrals. The known finite rate is checked afterward.

## 9. Consequence for the NNNLO program

Together with the independently completed

\[
x_{21,Ff}=\frac{10984}{15}-66\zeta_2+\frac{216}{5}\zeta_3,
\quad x_{11,F}=-\frac{93}{2},
\quad x_{12,F}=-\frac{739}{4}+\frac{63}{2}\zeta_2,
\]

all lower-order detector inputs in the nonsinglet six-color NNNLO matching
formula are now analytic:

\[
a_{\mathcal E,3}=-\frac12\rho_3
-\frac12\left[\beta_0x_{21}+\beta_1x_{11}-\beta_0^2x_{12}\right].
\]

The result file supplies the fully expanded beta-dependent addition for all six
color structures. This completes the **detector-matching side**, not the
remaining four-loop TJJ and current-normalization coefficients entering rho3.
It does not convert an unevaluated numerator into a complete NNNLO observable.
The old request to an agent to integrate rho_FF/rho_FA is superseded.

## 10. Execution, limitations, and reproduction

`run.py` checks both frozen hashes, writes only to a new output directory,
constructs the four Laurent columns in both colors, evaluates the endpoint
constants by exact relations, and performs the detector assembly. It uses
SymPy; optional focused numerical identity checks use mpmath. There is no FIRE,
FORCER, QGRAF, new tool installation, fit, audit subagent, or user-local job.

```
python scripts/lean/nnlo_detector_rv_exact/run.py --out NEW_DIRECTORY
```

Add `--numeric-checks` for the independent scalar-derivative and endpoint-integral
identity checks. The wrapper itself does not launch asynchronous work. Temporary
pickle files are generated locally during this run and are not published or
loaded from external sources; compact human-readable JSON primitives are the
published evidence.

The actual execution in this session completed all production stages in a fresh
directory. The outer command timeout interrupted the wrapper after production;
the exact and optional numerical verification stage was then run directly on
those same fresh outputs and passed. The fresh result is byte-identical to the
original executed result. This operational interruption did not supply or change
any mathematical input. It is not described as a second independent source
calculation or as an uninterrupted one-command replay.

The checks establish the analytic integration of the fixed source and its
assembly with the previously calculated RR columns. They do not independently
rederive the original one-loop QCD amplitudes, the RR graph inventory, or every
cut-reduction row. Publication/recovery of the eight raw RR tables, previously
flagged as a separate issue, was not performed here. No solver rerun is needed
for the present integration.

### References

- L. W. Garland et al., arXiv:hep-ph/0206067v2, exact-d current tensor and scalar
  conventions inherited from the preceding source handoff.
- E. Remiddi and J. A. M. Vermaseren, arXiv:hep-ph/9905237, iterated-integral and
  harmonic-polylogarithm framework; the kernel signs used here are stated above.
- A. Mitov and S. Moch, arXiv:hep-ph/0604160v2, for the fixed energy moment and
  cut-integral organization. No missing dimensional coefficient is imported.
- The preceding repository handoff, `docs/NNLO_DETECTOR_RR_ANALYTIC_AND_RV_HANDOFF.md`,
  for the frozen source derivation, RR integration, and normalization.
