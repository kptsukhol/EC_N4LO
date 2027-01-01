# Two-loop interference with a three-parton final state

The key `"VVR"` in each `series.wl` and `numeric.wl` gives the bare
longitudinal numerator at order \((\alpha_s/(4\pi))^3\). The eight
entries run from \(\epsilon^{-6}\) to \(\epsilon^1\). Each result uses
the full Born denominator in \(d=4-2\epsilon\).

| Row | Factor multiplying the row |
| --- | --- |
| [FFA](FFA/series.wl) | \(C_F^2 C_A\) |
| [FAA](FAA/series.wl) | \(C_F C_A^2\) |
| [FFf](FFf/series.wl) | \(C_F^2 T_R n_f\) |
| [FAf](FAf/series.wl) | \(C_F C_A T_R n_f\) |
| [S](S/series.wl) | \((d^{abc}d^{abc}/N_c)(\sum_q e_q)^2/\sum_q e_q^2\) |

Here \(T_R=T_F=1/2\). The [source calculation](../../../../scripts/lean/n4lo_x31/vvr_color/README.md)
accounts for the vanishing bare \(C_F T_F^2 n_f^2\) row. As a cross-check,
undoing renormalization in the helicity amplitudes also gives zero
for that row through \(\epsilon^1\) at the comparison point.

The vector singlet has no poles in this cut. Its slope is
\[
 -\frac{26207}{9}+\frac{599}{9}\pi^2+\frac{6647}{270}\pi^4
 -\frac{10057}{2268}\pi^6+\frac{4847}{3}\zeta_3-41\pi^2\zeta_3
 -1748\zeta_3^2+4989\zeta_5 .
\]

## Analytic integration

The [new rows](../vvr_color/) include all current positions and are
integrated with the [same transformation, scalar boundaries, timelike
phase, measure and two rational reductions](../vvr_integration/README.md)
used for the first color. The four contributions PA, NA, NB and PE
add to VVR. No separate vertex is added. The tree conjugate is real
and both loops are on the same side of the cut. The same relabeling
acts on the energy denominators, numerator and scalar momenta.
Intermediate \(H[a,\ldots]\) denote \(G(a,\ldots;1)\) in the kernel
convention \(dt/(t-a)\). An exactly vanishing row has eight zeros.

After the first integration by parts, let \(p\) be the leading Laurent
power of the rational row. The corresponding canonical boundary starts
at \(b=-4\) for PA, NB and PE or \(b=-5\) for NA. Each endpoint
integration can lower the starting power by one. We therefore retain
through relative order \(3-p-b\) and check the boundary depth for
each row. The table gives these orders, with a dash for a zero row.

| Color | PA | NA | NB | PE |
| --- | --- | --- | --- | --- |
| FFA | 7 | 7 | 7 | 7 |
| FAA | 7 | 7 | 7 | — |
| FFf | 6 | 6 | — | — |
| FAf | 6 | 6 | — | — |
| S | 7 | 7 | 6 | — |

## Independent comparison at fixed kinematics

[Gehrmann et al.](https://arxiv.org/abs/2306.10170) provide the
time-like, UV-renormalized helicity amplitudes in the 't Hooft–Veltman
scheme through weight six in their
[ancillary files](https://users.hepforge.org/~petr-jak/Vjet_2L.html).
For a longitudinal tag the four-dimensional helicities suffice to
reconstruct the CDR spin sum. Indeed, for a fixed physical gluon
polarization, the available vectors are \(p_1,p_2,p_3\) and that one
polarization. Both the longitudinal current and the gluon reference
vector lie in the span of the three momenta. The resulting spin trace
with \(\operatorname{tr}1=4\) is unchanged by embedding these at most
four vectors into four dimensions. All internal Lorentz contractions
remain in \(d\) dimensions. One linear polarization lies in the momentum
span and the other \(d-3\) directions normal to it give identical
contributions by rotational invariance.

Let \(x=s_{12},y=s_{13},z=s_{23}\) with \(x+y+z=1\) and
\(t=(1-z,1-y,y+z)\). In the helicity conventions of
[Gehrmann, Peraro and Tancredi, Eqs. (5.6) and (5.10)](https://arxiv.org/pdf/2211.13596)
the labels 1, 2 and 3 refer to the antiquark, quark and gluon.
Contracting the current with \(p_i\) replaces
\(\langle5j6]\) by \(s_{ij}\) up to a common normalization. The
third spinor factor divided by the helicity prefactor becomes
\(\delta_{i1}\) or \(-\delta_{i2}\). Since the lepton current is
conserved we use \(p_i-t_i q/2\) for the contraction. Put
\(U_{ij}=\delta_{ij}-t_i/2\), and normalize each helicity to
its nonzero quark-tag tree amplitude. The two resulting columns are
\[
 r=-\frac y4 U
 \begin{pmatrix} y&x&1\\ z&0&0\\0&z&0\end{pmatrix}\alpha,
 \qquad
 s=\frac z4 U
 \begin{pmatrix} y&0&0\\ z&x&-1\\0&y&0\end{pmatrix}\gamma .
\]
The tree columns are \((1,0,-1)\) and \((0,1,-1)\).
The CDR Gram matrix on these two helicity components has diagonal
\(2x(d-2)\). Its off-diagonal element \(2x(4-d)\) follows by evaluating
the gluon tag, whose tree norm is \(8x\), since the real coplanar spinor
convention makes the overlap real. Equivalently the symmetric and
antisymmetric combinations of the two normalized helicities have
eigenvalues \(4x\) and \(4x(d-3)\). Thus the unweighted tree interference
before applying twice the real part is
\[
 2x\left((d-2)r_1+(4-d)s_1,\ (d-2)s_2+(4-d)r_2,\ -2(r_3+s_3)\right).
\]
Each tag is finally divided by \(t_i\).

We undo the coupling renormalization of section 5 of the 2023 paper
before converting the expansion parameter to \(\alpha_s/(4\pi)\).
With their \(\beta_i\) and renormalized amplitudes \(A_i\), the
stripped bare amplitudes are
\[
 B_1=A_1+\frac{\beta_0}{2\epsilon}A_0,\qquad
 B_2=A_2+\frac{3\beta_0}{2\epsilon}B_1+
 \left(\frac{\beta_1}{4\epsilon}-\frac{3\beta_0^2}{8\epsilon^2}\right)A_0 .
\]
The test uses \(A_1\) through order two and \(A_2\) through order one.
At \((x,y,z)=(9,10,11)/30\) and all permutations, each complex
one-loop interference agrees separately for each tag and color
through \(\epsilon^2\) with the generic-dimensional
[Garland tensors](../vvstar/README.md) to within \(2\times10^{-59}\).
At two loops we compare the sum over all six permutations so that
master relabelings in the graph calculation leave the test invariant.
The common factor \(2/(d-2)\) and phase space are omitted on both sides.
The authors use \(T_R=1/2\), which we strip from the two fermionic
columns. The pure-singlet amplitude carries \(N_c-4/N_c\).
Multiplying by the external \(C_F\) gives \(d^{abc}d^{abc}/(2N_c)\),
so its coefficient of \(N_c\) is divided by two for S.
Their helicity amplitudes serve solely as independent checks.
The analytic integral uses the dimensionally regulated bare graph rows.

The local `comparison.wl` files contain the direct Kira result, the
helicity result (both from \(\epsilon^{-4}\) to \(\epsilon^1\)) and the
maximum absolute discrepancy. The [FFf check](FFf/comparison.wl)
and [FAf check](FAf/comparison.wl) each agree within \(4\times10^{-58}\).
The [S check](S/comparison.wl) agrees within \(10^{-54}\).
The [FFA check](FFA/comparison.wl) and [FAA check](FAA/comparison.wl)
agree within \(10^{-48}\).

## Replay

Run from the repository root with the
[arXiv:1910.07522 archive](https://arxiv.org/src/1910.07522).

~~~sh
bash scripts/lean/n4lo_x31/vvr_color_integration/replay.sh /path/to/archive
~~~

For the optional helicity checks append the path to the ancillary
directory `AmplitudesW6/Vgqq` from the 2023 article. The six source
files are pinned in [hv.sha256](../../../../scripts/lean/n4lo_x31/vvr_color_integration/hv.sha256).
The GPL evaluator splits each integration path at the midpoint and
uses convergent series about both ends, with the largest nonzero
expansion ratio \(11/18\).
