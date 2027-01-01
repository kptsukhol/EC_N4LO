# Identical-quark exchange in the two-loop × tree four-particle cut

The signed generic-$d$ source for the bare longitudinal $C_F^4$ term has 825
nonzero groups. The [partial integral](combined.wl) through the finite term
covers [27 whole groups](coverage.json), with 798 still open. The 40 covered
tagged products include 10 exact zeros. These graphs alone are gauge dependent.
Here `e` denotes $\epsilon$, `gm[c]` denotes $\Gamma(1+c\epsilon)$, and
$d=4-2\epsilon$.

## Source and normalization

Use an off-diagonal current and sum the repeated quark and repeated antiquark
cases, as in [the one-loop exchange](../../n4lo_x31/vrr/README.md). The two
fermion lines on the virtual side run from 1 to 2 and 3 to 4. On the tree
side they run from 3 to 2 and 1 to 4. The minus sign from the Fermi exchange,
two crossed partners and identical-particle divisor $2!$ give $-1$. The two
repeated flavor choices and twice the real part give a net $-4$.
The color sum is a single trace normalized by $N_c$. Commuting the four
paired generators to adjacent positions gives $C_F^4$. Commutators, gluon
self interactions, ghosts and closed quark loops contribute to other colors.
Direct pair production summed over distinct flavors has an explicit flavor sum.

The [source](../../../../scripts/lean/n4lo_x40/vvrr_pairs/source.py) inserts
three unordered gluon pairs on two open lines and requires a connection.
Of 276 connected words with a current insertion, 100 have an on-shell
external self energy and vanish in dimensional regularization. The remaining
176 have 80, 72 and 24 words with one, two and three connecting gluons.
Both tree placements and all four tags give 1,408 products. Equal adjacent
null slashes eliminate 478. The others use a common tag and loop routing
within each group.

In [routing.json.xz](routing.json.xz) each ID has the form
`primary-secondary.tree.tag`. Lower case denotes a gluon's first endpoint,
upper case its partner. The last connecting gluon is fixed by momentum
conservation on the secondary line. The other two carry $k,l$ in alphabetic
order at their first endpoint. Tree gluon `h` carries $p_1+p_4$.
Each row of `map` expresses an original vector in terms of the new
$(p_1,p_2,p_3,p_4,k,l)$. The transformation has unit absolute determinant.
The same change applies to all slashes and denominators.

The cached `projected.json.xz` array has fields `id`, `num`, `tag` and
`den`. Use $s_{ij}=2p_i\cdot p_j$, $t_i=2p_i\cdot k$, $w_i=2p_i\cdot l$,
$u=k^2$, $v=l^2$, $z=2k\cdot l$. Divide the polynomial `num`, including
the signed factor and trace with $\mathrm{tr}\,1=4$, by every squared
momentum in `den` including repetitions, and by $x_1(d-2)$, with
$x_1=2q\cdot p_1$, $q^2=1$. Integrate with
$d^d k\,d^d l/(i\pi^{d/2})^2$ and positive Minkowski squares with
$+i0$ on virtual propagators. Average over normalized four-particle
phase space. The two virtual gluons supply unit sign in this measure.
After factoring out the common loop phase the overall factor is

\[
 e^{4\gamma_E\epsilon}\cos(2\pi\epsilon)
 \frac{\Gamma(1-\epsilon)^3\Gamma(2-2\epsilon)}
 {\Gamma(4-4\epsilon)\Gamma(3-3\epsilon)}.
\]

[Checks and uncompressed hashes](check.json) include every original trace
and squared denominator against explicit Minkowski Clifford matrices in
four and six dimensions. Direct FORM `tracen` agrees exactly with the
shared FORM and C++ contraction in groups 824, 805 and 794, one per
number of connecting gluons.

## Analytic subset

All covered terms reduce to the tree `aJ-A.hJ` with $R=p_1+p_3+p_4$.
The denominators are $(R^2)^2s_{14}s_{34}$. A weight
$(R^2)^{-(2-m)\epsilon}s_{34}^{-m\epsilon}$ accounts for the virtual
subgraphs. [Moments](moments.wl) are normalized four-particle averages
including the signed numerator and inverse tag, ordered by legs 1, 3 and
4. Leg 2 vanishes. The spectator is always 2. The beta chart follows
[the four-body moments](../../n4lo_x31/vrr/README.md), including the
azimuthal average and Gauss summation of the inverse tag. A separate
unweighted $d=10$ sample of 524,288 phase-space points agrees with all
nine moments to within 1.60 estimated standard errors.

[Propagator weights](weights.wl) and their [series](series.wl) cover
sequential, nested and crossed self energies ($m=0$) and one self energy
times the one-loop secondary vertex ($m=1$). For the crossed self energy
use Euclidean $R^2=1$ and denominators
$(k^2,(R+k)^2,l^2,(R+l)^2,(k-l)^2)$. The gluons carry $k,-R-l$.
The projected trace divided by $4R^2$ has no constant term in this basis.
The sign from Wick rotation of its degree-two scalar projection cancels
the sign of the five denominators. Pinching line 1 gives a bubble. A
remaining numerator $k^2$ averages to $(1+D_3-D_4)/2$ in that bubble.
Line 4 follows by reflection. All remaining terms reduce to massless
bubbles or scaleless integrals.

For $m=2$, the [six two-loop secondary vertices](form_factor.wl) are
projected onto the massless vector form factor by dividing their closed
trace by $2(2-d)s_{34}$. Kira reduces 282 targets to four masters. The
[series by master](secondary.wl) uses the family

\[
 (k^2,l^2,(p_3+k)^2,(l-p_4)^2,(k-p_4)^2,
 (k+l-p_4)^2,(p_3+k+l)^2),\quad s_{34}=1.
\]

For $G(a,b)\$ the usual unit-scale Euclidean bubble and $B=G(1,1)$,
the definitions after removing the timelike phase are

| Master | Lines | Value | Required through |
|---|---|---|---|
| a3 | 236 | $B G(1,\epsilon)$ | 4 |
| a4 | 3456 | $B\Gamma(2\epsilon)\Gamma(1-2\epsilon)^2/\Gamma(2-3\epsilon)$ | 3 |
| a6 | 123467 | crossed triangle | 1 |
| a22 | 3567 | $B^2$ | 3 |

The crossed triangle reuses the [X31 vertex master](../../../../scripts/lean/n4lo_x31/vvr/README.md)
with the two inverse powers of $\Gamma(1-\epsilon)$ restored.
In that vertex's `va` family substitute
$(p_1,p_3,k,l)\mapsto(p_3,p_4,k,-p_3-k-l)$.
Its numbered lines 123467 become lines 173642 here, with unit absolute
Jacobian. The required series orders follow from the reduced coefficients
including the four-body moment. The code verifies that no covered group
contains any further products.

## Replay

Run at the repository root in a fresh work directory with the local toolchain.

```sh
src="$PWD/scripts/lean/n4lo_x40/vvrr_pairs"
work="$PWD/local/cache/n4lo_x40/vvrr_pairs"
out="$PWD/results/lean/n4lo_x40/vvrr_pairs"
kernel="$HOME/programs/WolframEngine/15.0/Executables/WolframKernel"
mkdir -p "$work" "$out"
export OPENBLAS_NUM_THREADS=1
scripts/run_py312.sh -B "$src/source.py" "$work"
scripts/run_py312.sh -B "$src/verify.py" "$work/check"
scripts/run_py312.sh -B "$src/check.py" "$work" "$out/check.json"
cp "$work/routing.json.xz" "$out/"
xz -dc "$work/routing.json.xz" > "$work/routing.json"
(cd "$work" && "$HOME/programs/form/bin/form" -q "$src/two_point.frm")
"$kernel" -noprompt -script "$src/two_point.wls" "$work" "$out"
scripts/run_py312.sh -B "$src/check_moments.py" "$work"
scripts/run_py312.sh -B "$src/secondary.py" "$work/secondary"
"$kernel" -noprompt -script "$src/secondary.wls" "$work" "$out"
```
