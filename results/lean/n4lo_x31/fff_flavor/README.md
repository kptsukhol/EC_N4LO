# Physical longitudinal moment for \(C_F(T_F n_f)^2\)

With \(a=\alpha_s/(4\pi)\) in MS-bar at \(\mu=Q\), \(d=4-2\epsilon\) and the full CDR Born divisor, the coefficient of \(a^3\epsilon C_F(T_F n_f)^2\) is

\[
X_{31,Fff}=-\frac{2266256}{225}+\frac{4936}{3}\zeta_2
 -\frac{19648}{25}\zeta_3-864\zeta_4
 =-9245.63187282555206366413\ldots .
\]

[Fff.json](Fff.json) separates the tag pairs, bare Laurent series, coupling counterterm, normalized longitudinal fraction and angular coefficients.

## Bare source

Two independent flavor sums require a secondary pair and a closed quark loop in the four-body cut. Five-body trees allow only one extra quark pair, and the one-loop two-quark two-gluon channel permits only one closed quark loop. In the three-body cut two quark bubbles at this order could only dress the on-shell external gluon, giving scaleless integrals. Two-body longitudinal terms vanish. Identical-pair exchanges lose one flavor sum and vector singlets carry a separate charge structure. The surviving VRR term is the distinct-line contraction summed over all sea species with one quark bubble on the exchanged gluon.

Use \(Q^2=1\), \(K=p_3+p_4\), \(t=K^2\), \(u=(p_1+K)^2\), \(v=(p_2+K)^2\) and \(c=1+t-u-v\) as in the [four-fermion trace and phase measure](../../../../docs/NNNLO_DETECTOR_BRIDGE.md), sections 4–5. Dropping Ward-longitudinal and scaleless terms gives the insertion numerator \(-2t g_{\mu\nu}-8l_\mu l_\nu\). The transverse bubble average uses \(l_\perp^2=-t/4\) in \(d-1\) directions. Including both interference terms multiplies the tree by

\[
 -\frac{4(d-2)}{d-1}\,b_\epsilon\,t^{-\epsilon},
 \qquad b_\epsilon=e^{\gamma_E\epsilon}\cos(\pi\epsilon)
 \frac{\Gamma(\epsilon)\Gamma(1-\epsilon)^2}{\Gamma(2-2\epsilon)} .
\]

**Primary tags.** The tree kernel for the two primary tags is
\(4(d-2)c/[(d-1)t]\) times \((u-t)^2/[u^2(1-v)] + (u\leftrightarrow v)\).
With \(t=uy\), \(v=y+(1-u)(1-y)w\), the extra power \(t^{-\epsilon}\) shifts the two measure powers to \(u^{-3\epsilon}y^{-2\epsilon}\).
Before the common factor \(-4(d-2)b_\epsilon/(d-1)\) the integral is

\[
\frac{8(d-2)}{d-1}\frac{e^{2\gamma_E\epsilon}}{\Gamma(2-2\epsilon)}
 B(-2\epsilon,4-2\epsilon) B(3-2\epsilon,1-3\epsilon)
 B(1-\epsilon,2-\epsilon) \frac{3-5\epsilon}{2-4\epsilon}.
\]

The last quotient follows from the Gauss sum after the common upper and lower parameter \(3-2\epsilon\) cancels in the unit-argument \({}_3F_2\).

**Secondary tags.** The generic-dimensional [trace generator](../../../../scripts/lean/nnnlo_detector_nf/derive.py) supplies the numerator \(S_3\) for the two-tag kernel \(2S_3/[(d-2)x t^2]\). Set \((k_1,k_2,k_3,k_4)=(p_3,p_4,p_1,p_2)\), \(x=2q\cdot k_1\), \(t=s_{12}\), \(u=s_{123}\), \(v=s_{124}\), \(a=s_{13}\) and \(b=s_{14}=x-t-a\) in that trace. Represent the scalar bubble by \(l^2,(l-k_1-k_2)^2\). The detector propagator \((q-k_1)^2-1\) equals \(-x\) on simple cuts. The sign applies to numerator powers too, with the cut virtualities retained during IBP.

Kira 3.1 reduced 38 of 39 targets, with one target already a master and zero unresolved. Sector 1023 uses cuts 1–4, dot/rank windows (2,4), (0,3), (1,4), (3,1) and truncate_sp 6. After summation VRRR[9] drops out. The two surviving moments are the phase volume and the same measure divided by \(xuv\), both weighted with \(t^{-\epsilon}\). The stored secondary weights include the tag multiplicity before the Born divisor and common polarization factor. Their actual coefficients require [VRRR[4]](../catalog/README.md) through order 3 and [tag[331]](../tagged/README.md) through order 1.

## Renormalization and checks

The bare pole sum is \(16/(3\epsilon^2)+872/(9\epsilon)\). Independently, projecting the [coupling counterterms](../assembly.json) gives \(8B_{2,Ff}/(3\epsilon)+16 B_{1,F}/(9\epsilon^2)\), canceling both poles. The rate corrections all contain at least two powers of \(C_F\). Thus

\[
\ell_{3,Fff}=L_{3,Fff}
=\frac{29504}{135}-\frac{32}{3}\zeta_2+\frac{64}{5}\zeta_3
+\epsilon\left(\frac{7093808}{2025}-\frac{5000}{9}\zeta_2+\frac{20288}{75}\zeta_3+288\zeta_4\right)+O(\epsilon^2).
\]

Expanding \(-(3-2\epsilon)\ell_3\) gives the result above. After assembly, \(-X_{30,Fff}/2=14752/45-16\zeta_2+96\zeta_3/5\) agrees with the [finite N³LO result](../../../../docs/one_point_ec_n3lo_complete.tex#L958).

The slope check shares the secondary rational IBP weights and evaluates the phase integrals independently of the tabulated series. The primary check retains the numerical \(w\) integral. In the [secondary Euler chart](../../../../docs/NNLO_DETECTOR_RR_ANALYTIC_AND_RV_HANDOFF.md) section 4.1, write \(\rho=(1-z)/(1+z)\), \(s=(u+v)(1+z)/2\), so \(t=s^2\rho\). The insertion adds \(\rho^{-\epsilon}\) and shifts \(1-4\epsilon\) to \(1-6\epsilon\) in the radial beta integral, yielding \({}_2F_1(\epsilon,1-6\epsilon;2-7\epsilon;\rho)\). At 72-digit precision the continued central differences at \(\pm h\), \(h=10^{-12}\), after subtraction of \(B_{-1}/h^2\) for each tag pair, reproduce the primary and secondary bare slopes with absolute residuals \(1.83\times10^{-20}\) and \(2.73\times10^{-19}\).

## Replay

Use the same local ancillary files and Python environment as the catalog and tagged calculations. The first command regenerates the 39 target weights and collects the retained [Kira rules](kira_targets.m) and [masters](masters). The second runs the independent integral check.

```sh
export OPENBLAS_NUM_THREADS=1
py=$HOME/programs/venvs/top-eeec-v3/bin/python
dir=scripts/lean/n4lo_x31/fff_flavor
"$py" -B "$dir/compute.py" | cmp - results/lean/n4lo_x31/fff_flavor/Fff.json
"$py" -B "$dir/check.py"
```

For a fresh single-worker reduction, call `compute.prepare(path)` on an empty scratch directory, run `batch.execute(path,list(range(39)),cpu)` on an allocated core and check `status.json` for a successful export before evaluating `compute.finish(*compute.secondary(path))`.
