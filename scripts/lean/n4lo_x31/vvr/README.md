# Two virtual loops on one side of the three-parton cut

The [vertex result](../../../../results/lean/n4lo_x31/vvr/vertex.json) covers
the 20 virtual orderings in which the current is first or last. It contributes
to bare \([L_3]_{C_F^3}\). The other 40 orderings are separate.

## Complete open-line source

For this color, commuting the gluon generators on a single open quark line
retains exactly the coefficient of \(C_F^3\). A commutator brings \(C_A\),
a virtual fermion bubble brings \(T_F n_f\), and a current on a closed loop has
the singlet flavor factor. No three-gluon or ghost vertex survives this
projection. All external lines are massless and outgoing. Along the line from
quark to antiquark, insert the current J (momentum \(-q\)), real gluon G
(\(p_3\)), and two pairs of virtual gluon endpoints A and B. Assign the first
virtual endpoint name A, with momentum \(k\) and its partner \(-k\), and use
\(l,-l\) for B. The \(6!/(2!^3)=90\) words have unit weight. The 30 words
with an intermediate momentum \(p_1\) or \(-p_2\) contain an on-shell external
self energy, omitted in dimensional regularization. Each retained word
interferes with GJ and JG, with detector on each of the three legs.

In `source.json` each `den` row represents a **positive** squared momentum
in basis \((p_1,p_2,p_3,k,l)\), with powers given by repetitions. The first
five internal fermions and two virtual gluons have \(+i0\), and the sixth
entry belongs to the conjugate tree. The polynomial `num` includes the
real gluon sum \(-g\), gamma trace with tr 1 = 4 and both current insertions
contracted with the tagged momentum. Its variables are
\((x,y,z)=(s_{12},s_{13},s_{23})\), \((h_1,h_2,h_{12})=(k^2,l^2,2k\cdot l)\)
and \((a_j,b_j,c_j)=2(p_1,p_2,p_3)\cdot l_j\), with \((l_1,l_2)=(k,l)\).
Divide by \((d-2)2q\cdot p_i\) at \(q^2=1\) for the detector and full Born
normalization. The two virtual gluons each contribute \(-ig_0^2\) multiplying
the ordinary Minkowski loop measure \(d^d k/(2\pi)^d\). Include the real
coupling, phase-space ratio and twice the real part once.

FORM gives 200 nonzero rows, 50, 50 and 100 by tag. The other 160 vanish by
adjacent on-shell slashes. Independent matrix traces in d = 4 and d = 6
reproduce all 200 polynomials at complex null momenta.

## One-scale vertex

For the ten words ending in J write the chain preceding J, including the
off-shell fermion propagator, as \(X^\mu\). Put \(R=p_1+p_3\). At \(R^2=1\)
the only spin structures to the right of the outgoing quark are
\(\gamma^\mu\not p_3,p_1^\mu,p_3^\mu\), by even gamma parity and the Dirac
equation. The calculated Ward trace
\(W=\operatorname{tr}(\not p_1 X\cdot p_3\not p_3)\)
vanishes after summation, so the second coefficient is zero. The third drops
against the full gluon-transverse tree. Project the first with
\[
 T=\operatorname{tr}(\not p_1 X^\mu\gamma_\mu)
 -2\operatorname{tr}(\not p_1 X\cdot p_1\not p_3),\qquad c=T/[2(2-d)].
\]
The general first structure is then
\(c\,y^{-2\epsilon}\gamma^\mu\not p_3/y\).
It kills tags 2 and 3. For tag 1 the tree contraction gives
\(2x(d-2)\) and hence the normalized weight \(2x/(x+y)\).
Charge conjugation interchanges tags 1 and 2, and doubles the integral.

Use [Gehrmann, Huber and Maître, Eqs. (1)–(6)](https://arxiv.org/pdf/hep-ph/0507061)
with scalar labels \(a22,a3,a4,a6\) for \(A_{2,\mathrm{LO}}^2,A_3,A_4,A_6\).
For the last three, the published momenta are respectively
\((p_1+k,-R-l)\), \((R+l,-k)\) with \(p_1\leftrightarrow p_3\), and
\((R+l,-k)\). All shifts have unit absolute Jacobian. The first master
is two independent bubbles. The common loop factors removed from the
master vector are \(S_\Gamma^2 e^{2i\pi\epsilon}\). Include \((-i)^2\)
in the vector. In particular, \((-R^2-i0)^{1-2\epsilon}\) supplies an
extra minus sign for \(A_3\). The rational coefficients require orders
\(1,3,2,-1\), respectively.

With \(x+y+z=1\) the integral multiplying the stripped vertex is
\[
 \frac{8e^{3\gamma_E\epsilon}\cos(2\pi\epsilon)}{\Gamma(1-\epsilon)^3}
 \int dx\,dy\,\frac{x^{1-\epsilon}y^{-3\epsilon}z^{-\epsilon}}{x+y}
 =
 \frac{8e^{3\gamma_E\epsilon}\cos(2\pi\epsilon)}{\Gamma(1-\epsilon)^3}
 B(2-\epsilon,1-3\epsilon) B(2-4\epsilon,1-\epsilon).
\]
The two powers of \(S_\Gamma\) combine with the Born-normalized three-body
measure and the three MS-bar couplings. The factor 8 includes both orientations,
the interference, and the factor 2 in the weight.

An independent 55-digit contour integration of the bubble-squared column
uses numerical Feynman parameter and phase integrals. It gives slope
1631.1917261443413289624883689032851, agreeing within \(8\times10^{-46}\)
with \(5494-1066\pi^2/3-296\zeta_3\). The crossed-triangle integral with
only the inverse tag \(1/(2q\cdot p_1)\) also agrees at orders −4 through +1
with the inclusive VVRR[8] table times its exact Dirichlet moment ratio.

## Replay

Use a new scratch directory. The vertex alone takes the two middle commands.
Set FORM and Kira on PATH and FERMATPATH for a different installation.

```sh
d=scripts/lean/n4lo_x31/vvr
w=$(mktemp -d)
python3 -B "$d/source.py" "$w/source.json"
python3 -B "$d/vertex.py" "$w/reduce"
X31VVR="$w/reduce" WolframKernel -noprompt -script "$d/assemble.wls"
OPENBLAS_NUM_THREADS=1 python3 -B "$d/check.py" "$w/source.json"
cmp "$w/reduce/vertex.json" results/lean/n4lo_x31/vvr/vertex.json
```

The source SHA-256 is `01e6879f5f002e10582c3521dcc0097404e8d1aef74a46b7e30200e24ad3f272`.

## Two-loop reduction of all 40 remaining current positions

Each word is mapped to a two-loop family at fixed \(q^2=1\). The external
permutation maps the tag, tree, and all scalar products at once, so these
rows are equivalent under the final simplex integral. `fixed.py` verifies
the integer scalar-product inverses and checks every remapped row against
the original source at a finite-field point including all denominator powers.

| Family | Words | Nonzero interference rows | Distinct Kira targets |
|---|---:|---:|---:|
| PA | 12 | 42 | 660 |
| NA | 4 | 16 | 585 |
| NB | 4 | 14 | 643 |
| PC | 14 | 52 | 473 |
| PD | 2 | 8 | 392 |
| PE | 4 | 14 | 395 |

Kira reduced all 3,148 targets at generic \(d,y,z\). The six families use
positive Minkowski propagator squares, with \(I(\nu)=\int\prod_i D_i^{-\nu_i}\).
The two irreducible scalar products extend the seven denominators in
`fixed.py`. The exact-rational run reached the original 200-second pilot
limit during NB back substitution and resumed in the same database.
After cross-family symmetry mappings, 24 further targets were needed to close
the reduction and basis conversion. Each resulting vector is verified
against its original Kira basis by an exact inverse transformation.

The files `{pa,na,nb}_total.wl.gz` contain Wolfram lists in the precise
18, 22, 29 master order of
[Magerya and Pikelner, §4.2](https://arxiv.org/pdf/1910.07522).
`basis.py` gives the propagator powers for those diagrams. Shared integrals
across the lists carry additive coefficients. Spurious denominators can
remain until common scalar or canonical entries are combined. An independent
check differentiates each diagram with respect to y and z by scaling the
external massless momenta at fixed total invariant. At \((y,z)=(2,3)\)
all 138 derivative vectors match the published rational matrices
identically in d. This is an algebraic test outside the physical simplex.

`relabel.py` maps the residual PC, PD and PE sectors by unimodular changes
of both loop variables. Two factorized integrals remain in `pe_extra.wl`,
in order \(B(1)^2\) and \(B(1)\mathrm{Box}(s_{12},s_{23},1)\). The box has
propagator momenta \(k,k+p_1,k+p_1+p_2,k+q\).

The common multiplier for the three rows against the paper's `.d4` files
and for the two additional masters in that same normalization is
\[
 -\frac{2 e^{3\gamma_E\epsilon}\cos(2\pi\epsilon)}
 {(d-2)\Gamma(1-\epsilon)^3}
 \left[\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^3}
 {\Gamma(1-2\epsilon)}\right]^2 (xyz)^{-\epsilon}\,dx\,dy .
\]
The sign comes from the two virtual gluons. The square bracket converts the
one-scale \(S_\Gamma\) convention above to the one used in the tables. In
particular PA10 is \(-z^{-2\epsilon}/[\epsilon^2(1-2\epsilon)^2]\) in
the table and the extra bubble square is its value at \(z=1\). The
[phase integration](../vvr_integration/) takes these four files as inputs.
Add `vertex.json` exactly once after integrating the 40-ordering part.

### Regenerate the fixed-invariant rows

Continue from the source command above. These commands use Kira 3.1 with
Fermat and Wolfram 15. The published compressed rows bypass this IBP stage.

```sh
set -eu
export OPENBLAS_NUM_THREADS=1 X31VVR="$w"
export PATH="$HOME/programs/kira-3.1/bin:$PATH"
export FERMATPATH="$HOME/programs/fermat/ferl64/fer64"
run_vvr_kira() { (cd "$1" && timeout -k 30 1800 kira --parallel=2 jobs.yaml >job.log 2>&1); }
python3 -B "$d/fixed.py" "$w/source.json" "$w/fixed"
python3 -B "$d/basis.py" "$w/fixed" "$w/basis"
python3 -B "$d/relabel.py" "$w/mapping.json"
run_vvr_kira "$w/fixed"
run_vvr_kira "$w/basis"
python3 -B "$d/close.py" "$w/close1" "$w/fixed" "$w/basis"
run_vvr_kira "$w/close1"
for f in pa na nb pc pd pe; do
  FAMILY="$f" WolframKernel -noprompt -script "$d/reduce.wls"
done
WolframKernel -noprompt -script "$d/combine.wls"
for f in pa na nb; do
  gzip -dc "results/lean/n4lo_x31/vvr/${f}_total.wl.gz" | cmp - "$w/${f}_total.wl"
done
sed 's/ *$//' "$w/pe_extra.wl" | cmp - results/lean/n4lo_x31/vvr/pe_extra.wl
```

For the derivative test place the `anc/1to3` directory from the paper's
[ancillary archive](https://arxiv.org/src/1910.07522) under `$w`, then run

```sh
python3 -B "$d/check_de.py" "$w/basis" "$w/de"
run_vvr_kira "$w/de"
python3 -B "$d/close.py" "$w/declose1" "$w/de"
run_vvr_kira "$w/declose1"
WolframKernel -noprompt -script "$d/check_de.wls"
```

## Pole difference after integrating both cuts

The [complete VVR series](../../../../results/lean/n4lo_x31/vvr_integration/series.wl)
and the [one-loop square](../../../../results/lean/n4lo_x31/vvstar/series.wl)
admit an independent check of their relative timelike phase. In this abelian
projection only the two charged legs enter the infrared factor. Strip
\(\exp(i n\pi\epsilon)\) from the n-loop amplitude. All nonzero invariants
are timelike, so the remaining scalar functions are real. Write the stripped
one- and two-loop amplitudes as \(f M_0+H_1\) and
\((f^2/2+\gamma_1^q/(2\epsilon)) M_0+f H_1+H_2\) through poles, with
finite \(H_i\). Here
\[
 f=-2/\epsilon^2+(-3+2\log x)/\epsilon,
 \qquad \gamma_1^q=-3/2+2\pi^2-24\zeta_3.
\]
This follows from [Becher and Neubert](https://arxiv.org/pdf/0903.1126)
for the logarithm of the infrared factor and the quark anomalous dimension
in the \(C_F^2\) projection. The two-loop cusp and coupling counterterms
vanish there. Stripping the phase changes the one-loop logarithm by finite
terms and leaves the simple two-loop pole of that logarithm intact.

The interference with \(H_1\) in the difference is multiplied by
\(\cos(2\pi\epsilon)-1=O(\epsilon^2)\), leaving just the tree weight times
\[
 [\cos(2\pi\epsilon)-1] f^2+\gamma_1^q/\epsilon
\]
through poles. Leading collinear factorization multiplies a vanishing
two-parton longitudinal projection. For a soft detected gluon the energy
weight removes the soft logarithmic divergence, while for a hard tag the
leading soft factor again multiplies a vanishing two-parton projection.
A soft quark has no eikonal singularity. Thus finite remainders do not
generate extra endpoint poles. With the tree-weighted log moment
\(\int L_1^{(0)}\log x=-2\) this gives
\[
 [L_3^{\rm VVR}-L_3^{\rm VV^*R}]_{C_F^3}=
 -24\pi^2/\epsilon^2+
 (-9/2-238\pi^2-72\zeta_3)/\epsilon+O(1).
\]
Running `WolframKernel -noprompt -script scripts/lean/n4lo_x31/vvr/poles.wls`
reproduces this comparison for all six negative-power columns. Neither
integrated series uses this relation as input.
