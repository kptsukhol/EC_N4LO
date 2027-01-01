# The N³LO energy detector through first order in ε

**Compute $[X_{31}]_{C_F^3}$ analytically first.** This is a physical cut calculation. It can proceed independently of the five-loop Euclidean jobs. The longer-term target is the full color decomposition of $X_{31}$. Choose the methods and order of the cuts that work best. Please carry the first color through assembly, even if one of the original approaches turns out to be expensive.

Why start here? In the [N⁴LO matching formula](../../docs/one_point_ec_n4lo_plan.tex#L79-L113),

$$
[X_{40}]_{C_F^3 C_A}=[\rho_4]_{C_F^3 C_A}+\frac{11}{3}[X_{31}]_{C_F^3}.
$$

This channel does not need the new NNLO detector coefficient $X_{22}$. The pure $C_F^4$ channel needs neither. Keep the physical detector slope separate from the Euclidean $S_{31}$.

## 1. Establish the normalization and choose a first cut

Use the [draft definition](https://github.com/SumitBanikGit/One-Point-Charge-Correlator-at-N3LO/blob/main/JHEP/sections/02_method.tex#L1007-L1074) and the [completed energy calculation](../../docs/one_point_ec_n3lo_complete.tex#L748-L903). Work in massless vector QCD with CDR, $\mathrm{tr}\,\mathbf 1=4$, $d=4-2\epsilon$, $a=\alpha_s^{\overline{\mathrm{MS}}}(Q)/(4\pi)$ and $\mu=Q$. Normalize both $L$ and the inclusive rate $R$ by the **same full $d$-dimensional Born rate**. Include colors in their series coefficients.

$$
L=\sum_{k\ge1}a^k L_k,\qquad R=1+\sum_{k\ge1}a^k R_k,\qquad
\ell=L/R,\qquad X=1-(3-2\epsilon)\ell .
$$

For the longitudinal numerator sum over every detected parton $i$ in each state. By current conservation the energy weight times its longitudinal projector is

$$
\frac{E_i}{Q}\,P_{L,i}^{\mu\nu}W_{\mu\nu}
=\frac{p_i^\mu p_i^\nu W_{\mu\nu}}{q\cdot p_i}.
$$

The conventional spectrum moment is $N=2$. The projector above already contains the weight. In [Mitov and Moch, Eqs. (13)–(20)](https://arxiv.org/pdf/hep-ph/0604160), the residual Mellin power is $n=N-2=0$. Do not multiply by another $x=2q\cdot p_i/Q^2$. In the raw projector convention of [He et al., Eq. (9)](https://arxiv.org/html/2503.20441v2), the corresponding trace combination is $C_L+(1-\epsilon)C_T$. Match the phase space as well.

A quick check from the repository root is

~~~sh
python3 -IB scripts/lean/n4lo_x31/normalization.py
~~~

This checks lower-order algebra and a finite benchmark. It leaves the new cut coefficient undetermined. Try the actual measurement implementation on the NLO tree or an existing NNLO example. Useful controls are $[L_1]_{C_F}=3+35\epsilon/2+\cdots$ and $[X_{21}]_{C_F^2}=3187/5+360\zeta_2-696\zeta_3/5-660\zeta_4$.

## 2. Calculate the cuts contributing to the first color

Pick one genuine N³LO family and take it through projection, reduction and evaluation, then expand to the full set. A three-parton example is convenient if the loop amplitudes are available in generic dimension. The five-parton trees are a good alternative.

| State | Cut | Amplitude product |
|---|---|---|
| Five partons | RRR | Tree squared |
| Four partons | VRR | Twice the real part of one loop times tree conjugate |
| Three partons | VVR | Twice the real part of two loops times tree conjugate |
| Three partons | VV*R | One loop times its complex conjugate |

The two-parton longitudinal numerator vanishes. Include identical-quark exchange interference in the four- and five-parton channels wherever it projects onto $C_F^3$. Dropping four-quark states by setting $n_f=0$ at generation can lose this contribution. Track current flavor, symmetry factors, tagged legs and conjugate prescriptions. Keep the vector singlet distinct. Retain enough dimensional terms in each amplitude, measure and prefactor for the integrated $\epsilon^1$ result.

Two promising routes can be mixed. There is no need to implement both in full.

- **Direct moment.** Use reverse unitarity with one extra factor $1/(q\cdot p_i)$ per tag. Collect equivalent terms before reduction. Separate genuine inverse-energy masters from ordinary inclusive cuts. Start from the [NNLO source and cut code](../../scripts/lean/nnlo_detector_moments/), [double-real evaluation](../../scripts/lean/nnlo_detector_rr_analytic/) and [real–virtual calculation](../../docs/NNLO_DETECTOR_RV_EXACT.md).
- **Tagged integrals.** Keep $x$ fixed for the reduction and integrate the needed combination. [Magerya and Fekésházy](https://arxiv.org/pdf/2503.19837), §§3.4–3.5 and Appendix A, provide [master tables](https://doi.org/10.5281/zenodo.15079434) including **factored-values-4l.m**. Restore the phase-space and virtual-loop normalizations. Handle endpoint powers before termwise expansion. Determine the required depth from actual coefficients and endpoint poles. Check which orders the tables supply. A missing order in a particular representation might cancel in the weighted sum.

If access to generic-$d$ projected SIA results is available, use it. The [published SIA release](https://arxiv.org/src/2503.20441v2/anc/readme.txt) documents finite coefficient functions. An additional bare or UV-renormalized dimensional term would need a separate check. A general-$x$ coefficient function is unnecessary for this task.

## 3. Assemble and check the result

For stripped bare longitudinal coefficients $B_k$ in a common MS-bar convention, coupling replacement gives

$$
L_3=B_3-\frac{2\beta_0}{\epsilon} B_2+
\left(\frac{\beta_0^2}{\epsilon^2}-\frac{\beta_1}{2\epsilon}\right)B_1 .
$$

These coupling counterterms have no pure $C_F^3$ projection. **Rate normalization still contributes.** With $Y_{k,j}=[\epsilon^j]Y_k$,

$$
\ell_3=L_3-L_2 R_1+L_1(R_1^2-R_2),\qquad
X_{31}=2\ell_{3,0}-3\ell_{3,1}.
$$

For this color the [helper](../../scripts/lean/n4lo_x31/normalization.py) includes the $\epsilon$ terms of both rates. Here is a way to verify them. Take $p_k$ from [Baikov et al., Eqs. (3.2)–(3.4)](https://arxiv.org/pdf/1206.1284) stripped of $C_F^k$, with $\gamma_0=4/3$. At $k=1,2$ in this projection the bare nonlocal power is $(-q^2-i0)^{-(k+1)\epsilon}$ and the local subtraction has no cut. Relative to Born the sine ratio is $k+1+O(\epsilon^2)$. Their coupling is $4a$, so

$$
[R_{k,1}]_{C_F^k}=\frac{(k+1)4^k p_k-[R_{k,0}]_{C_F^k}p_0}{\gamma_0}.
$$

This gives $[R_{2,1}]_{C_F^2}=-69-222\zeta_3+360\zeta_5$. Check the same convention at one loop.

Sum the cuts independently and show cancellation of **all** poles. Compare the finite part before and after rate division with [Riembau and Son, Eqs. (9)–(10)](https://arxiv.org/html/2509.02669v2) and the [project result](../../docs/NNNLO_CF3_COMPLETE.md). Riembau and Son use $2a$ as their expansion parameter.

$$
[L_{3,0}]_{C_F^3}=-\frac{541}{10}-\frac{2864}{5}\zeta_3+736\zeta_5,\qquad
[X_{30}]_{C_F^3}=\frac3{10}+\frac{8592}{5}\zeta_3-2208\zeta_5 .
$$

Use these for validation only. Never determine an unknown contribution from the desired cancellation or finite value. For the new slope, independently check at least one nontrivial $\epsilon^1$ contribution, for example by a second integration of a tagged master or a high-precision comparison of a finite subtracted combination.

## 4. Publish the first color and extend

Save the analytic cut sums through $\epsilon^1$, a source coverage summary, master conventions, $L_3$, $\ell_3$, $X_{31}$ and a lightweight replay. Suggested locations are `scripts/lean/n4lo_x31/` and `results/lean/n4lo_x31/`. Preserve the existing five-loop work and share computing resources with the original project. If a block stalls, identify the precise missing integral, order or source, keep completed pieces reproducible and continue independent cuts.

Once $C_F^3$ is published, reuse the machinery for the other colors of $X_{31}$. Keep any shared color projections as you go. General colors need $B_2$ through $\epsilon^2$ and $B_1$ through $\epsilon^3$ in the coupling counterterms. Extend the existing NNLO ingredients where needed. The scope here ends at the detector inputs, independently of the ongoing Euclidean reduction.
