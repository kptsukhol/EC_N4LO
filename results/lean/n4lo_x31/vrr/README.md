# The four-parton $C_F^3$ cut

The [complete bare VRR cut](../CF3.json) integrates
$2\operatorname{Re} A_{1} A_0^*$ through first order in ε. It starts at
−48/ε⁴ − 488/ε³, with slope 12304.01794848890116576674… .
The [source](../../../../scripts/lean/n4lo_x31/vrr/) includes the
identical-quark exchange. Individual graph subsets need not be gauge
invariant. The diagonal terms below are cross-checks.

## Source and measure

Use outgoing momenta $p_1,\ldots,p_4$, $q=\sum p_i$, $q^2=1$ and
$\operatorname{tr}1=4$. Removing a commutator of two generators costs at
least one $C_A$ in the normalized single trace at this order. The $C_F^3$
projection therefore assigns unit color factors to all three-chord orderings.
Non-Abelian interaction vertices and closed quark bubbles contribute other
colors. The nonsinglet current can be taken as $J_{AB}$ with $A\ne B$, as
in the [NNLO source](../../../../scripts/lean/nnlo_detector_moments/derive_identical.py).
This separates contributions with currents on different fermion traces.

* **G** denotes $q_1\bar q_2 g_3 g_4$. A tree is any ordering of
  $a,J,b$ along the fermion line from 1 to 2. Insert virtual endpoints
  $c,C$ carrying outgoing $l,-l$ on its loop partner. Of $5!/2=60$
  orderings, 12 are massless external self-energies, scaleless in dimensional
  regularization. The $48\times6\times4=1152$ interference/tag terms
  carry factor $2/2!=1$. Both gluon sums give $-g$ by the Abelian Ward
  identities.
* **E** denotes the exchange of identical quarks. The loop-side lines are
  $(12;34)$ and the conjugate tree lines $(32;14)$. The two placements
  of the current on the crossed tree multiply eight loop insertions on the
  current line, two vertex corrections on the splitting line and six
  two-gluon exchanges between lines. The latter have three current placements
  times two relative gluon orders. The weight of the $16\times2\times4=128$
  tagged terms is $-4$. For one repeated flavor the Fermi minus sign,
  $1/2!$ and the two choices of crossed partner give $-1$ after summing
  all tags. The repeated antiquark case gives the same contribution by
  charge conjugation. Including $2\operatorname{Re}$ gives $-4$. Direct
  squares summed over secondary flavors carry $n_f$. The crossed term closes
  **one** spin trace. The vector singlet is separate.

In `routing.json` the ID is channel, loop word(s), tree word and original tag.
For E the extra line is separated by a hyphen. In a two-exchange word the
momenta leaving line 12 are $l$ for $c$ and $p_3+p_4-l$ for $a$. In all
cases $J$ carries $-q$. `order` lists the old particle at each new position
and `loop` gives the old loop in the new basis $(p_1,p_2,p_3,p_4,l)$. Only
permutations, translations and a possible loop reversal are used. The
zero-based `group` points to the summed numerator in `projected.json`.
Zero traces have no group.

| Channel | Tagged terms | Nonzero traces | Summed groups |
|---|---:|---:|---:|
| G | 1152 | 832 | 170 |
| E | 128 | 81 | 75 |

Direct Clifford matrices applied to the original words at generic momenta
check every routed numerator, propagator list and group sum. Maximum
$|\Delta|/\max(1,|\text{FORM result}|)$ was $7.0\times10^{-16}$ at
$d=4$ and $1.74\times10^{-15}$ at $d=6$.

For each group divide `num` by the product of the seven squares in `den`
(including repeated factors) and by $x_1(d-2)$, where $x_1=2q\cdot p_1$.
The scalar products are $s_{ij}=2p_i\cdot p_j$, $t_i=2l\cdot p_i$ and
$u=l^2$. Each vector represents a linear combination in the same five-vector
basis. Loop propagators carry $+i0$. The factor $1/(d-2)$ combines the
projector $2/x_1$ and the full $d$-dimensional Born spin sum $2(d-2)$.
Take the real part with measure $e^{\gamma_E\epsilon}d^dl/(i\pi^{d/2})$.
The extra vertex pair and propagators give $-ig_s^2$ relative to tree,
which supplies the positive sign with this loop measure. Average over
normalized four-particle phase space, multiplying by

$$
V=e^{2\gamma_E\epsilon}
\frac{\Gamma(1-\epsilon)^3\Gamma(2-2\epsilon)}
     {\Gamma(4-4\epsilon)\Gamma(3-3\epsilon)} .
$$

## Evaluated subset and independent slope check

For the same tree on both sides with a self-energy insertion on an internal
fermion line, the vector bubble gives $(2-d)B s^{-\epsilon}/2$, with

$$
 B=e^{\gamma_E\epsilon}\cos(\pi\epsilon)
     \Gamma(\epsilon)\Gamma(1-\epsilon)^2/\Gamma(2-2\epsilon).
$$

**Middle current.** Groups 4 and 32 with `diagonal=true` contain the eight
nonzero tagged orderings with the current between the gluons. In canonical
labels each insertion gives $-2(d-2)^2 VB$ times the average of

$$
\frac{1-s_{12}/x_1}{s_{34}} s_{12}^{-a}s_{34}^{-b},
\qquad (a,b)=(\epsilon,0),(0,\epsilon).
$$

This uses $3\leftrightarrow4$ symmetry after the spin trace. The recursive
two-body decays give independent beta variables $y=1-x_1$, $z=s_{34}/y$,
$t=s_{12}/[x_1(1-z)]$ with parameter pairs $(2-2\epsilon,2-2\epsilon)$,
$(1-\epsilon,2-2\epsilon)$ and $(1-\epsilon,1-\epsilon)$. Expanding
the two beta moments gives the following sum through first order.

$$
\frac{3}{\epsilon^2}+\frac{63}{2\epsilon}+\frac{927}4-\frac{33\pi^2}4+
\epsilon\left(\frac{11739}8-\frac{693\pi^2}8-159\zeta_3\right).
$$

The numerical check changes variables to $\omega=s_{12}/x_1$ and
$v=z/(1-\omega)$. It integrates the mass and fraction variables separately,
subtracting the $v=0$ endpoint before continuation. A 32-point Fourier
projection at $|\epsilon|=1/64$ with 44 decimal digits gives individual
slopes $280.86231410217254550993589963694$ and
$140.43115705108627275496794981847$. Each agrees with the series to
within $5\times10^{-36}$.

**End current.** Groups 36, 147, 13 and 173 are included in the
remaining `diagonal=false` integrand. For the representative ordering
$a b J$ before permutation define $T=s_{134}$ and
$(S,U,W)=(s_{13},s_{14},s_{34})/T$. The last three variables have a
symmetric Dirichlet density with parameter $1-\epsilon$. For each measured
daughter $i$, the angle $r=s_{2i}T/[(1-T)2p_i\cdot(p_1+p_3+p_4)]$
has beta parameters $(1-\epsilon,1-\epsilon)$. Its distribution is independent
of the Dalitz variables. The three surviving tags give the numerator
combination $UW+(S+W)^2+US=S+W$. With $a=\epsilon$ for a pair insertion
or zero for a triple, the mean multiplying $-4(d-2)^2 VB$ is

$$
\left\langle S^{-a}(1+W/S)\right\rangle
\left\langle T^{-1-\epsilon}
\frac{(1-T)r}{T+(1-T)r}\right\rangle .
$$

Here $T$ has the same distribution as $y$. Expanding the denominator
in $(1-T)(1-r)$ gives a Gauss sum after the common Pochhammer
$(3-2\epsilon)_n$ cancels. Its value is $(3-5\epsilon)/(2-4\epsilon)$,
multiplying $\mathrm{B}(3-2\epsilon,1-3\epsilon)/
[2\mathrm{B}(2-2\epsilon,2-2\epsilon)]$ in the second mean.

**All diagonal self-energy terms** (48 tagged graphs, 16 exact zeros)
therefore contribute

$$
\frac{6}{\epsilon^2}+\frac{65}{\epsilon}+486-\frac{95\pi^2}6+
\epsilon\left(\frac{12393}4-\frac{2057\pi^2}{12}-298\zeta_3\right).
$$

Both checks overlap the full source. Do not add these numbers to a reduction
of all rows.

## Replay from the repository root

To reproduce the diagonal integral and numerical check from the archived
scalar projection, run

~~~sh
src=scripts/lean/n4lo_x31/vrr
work=$(mktemp -d)
xz -dc results/lean/n4lo_x31/vrr/projected.json.xz > "$work/projected.json"
/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$src/diagonal.wls" "$work"
scripts/run_py312.sh -B "$src/check_diagonal.py" "$work"
~~~

Regenerating all tagged traces in FORM 5 took about seven CPU minutes.

~~~sh
src=scripts/lean/n4lo_x31/vrr
work=$(mktemp -d)
scripts/run_py312.sh -B "$src/project.py" "$work"
OPENBLAS_NUM_THREADS=1 scripts/run_py312.sh -B "$src/check.py" "$work"
for f in projected routing; do
    xz -dc "results/lean/n4lo_x31/vrr/$f.json.xz" | cmp - "$work/$f.json"
done
~~~

## Direct evaluation of 199 scalar groups

The common [sector collector](../../../../scripts/lean/n4lo_x31/sectors.py)
maps the 245 projected groups to 828 scalar groups. These have a **different
numbering**. [covered.json](covered.json) contains zero-based indices in
the scalar file with SHA-256
`f27a9bcbed4a9bf3a556925be6e2ddd70816303973e60e38d0dc3cbff978a3ae`.
It covers 156 of 277 bubble groups and 43 of 70 one-mass triangle groups.
The other 629 groups are excluded from this subtotal.

* [bubble_moments.wl](bubble_moments.wl) maps each covered ID to its
  four-body average with the unit-scale bubble factored out. Use
  `gm[c] = Gamma[1+c e]` with $e=\epsilon$.
* [bubble_total.wl](bubble_total.wl) sums those moments with $VB/(d-2)$
  apart from $\exp(3\gamma_E\epsilon)\cos(\pi\epsilon)$.
* [bubble_series.wl](bubble_series.wl) includes the latter factor as well.
  The first pole $-500/(3\epsilon^6)$ requires expansion through relative
  order seven. This is a partial bare $L_3$ contribution. It overlaps the
  diagonal controls and carries no additional symmetry factor.

On all bubble rows the virtual numerator has rank at most one. With
propagators $l^2,(l-P)^2$ discard the scaleless tadpole and use
$\langle l\rangle=P/2$. For triangles let $A,B'$ be the two adjacent
massless momenta, $s=(A+B')^2$. Divide the scalar triangle by $B$ to obtain
$(1-2e)s^{-1-e}/e$. The Feynman shift $R$ is the weighted mean of
$0,A,A+B'$ with Dirichlet parameters $(-e,1,-e)$, continued analytically.
Besides the product of shifted linear factors, the rank-two contraction
of $2l\cdot p_i$ and $2l\cdot p_j$ contributes
$s_{ij}s\alpha_0\alpha_2/e$ before the parameter average. This follows by
tracing the shifted loop metric. Cancelling $l^2$ leaves a massless bubble.

Choose a spectator $a$ with residual jet $(b,c,f)$ of mass squared $u$.
The independent variables $u,z,v,r$ have beta parameters
$(2-2e,2-2e),(1-e,2-2e),(1-e,1-e),(1-e,1-e)$ respectively.
With bars for complements, the six invariants are

$$
\begin{aligned}
 s_{bc}&=u\bar z v,& s_{bf}&=u\bar z\bar v,& s_{cf}&=uz,\\
 s_{ab}&=\bar u\bar z r,& s_{ac}&=\bar u(v\bar r+z\bar v r+2h),&
 s_{af}&=\bar u(\bar v\bar r+zv r-2h).
\end{aligned}
$$

The azimuth gives zero odd moments and
$\langle h^{2j}\rangle=(zv\bar v r\bar r)^j(1/2)_j/(1-e)_j$.
Select charts with only monomial mass denominators. For a measured jet
daughter $b$, $x_b=\bar z(1-\bar u\bar r)$. Its inverse power gives a
hypergeometric sum with a ratio $(c+n)_k/(c)_k$ for nonnegative integer
$n$. Expand this polynomial in falling factorials of $k$ and sum each
term with Gauss's formula. The driver also emits the 148 unevaluated
bubble or one-mass triangle moments with their exact remaining integrands.

At $d=16$ an independent tensor calculation uses a propagator pinch,
$w=2l\cdot A/s$, $\langle w\rangle=-e/(1-2e)$ and
$\langle w^2\rangle=\langle w\rangle/2$. The transverse trace follows from
$l^2=0$ modulo scaleless pinches. Unweighted integration on 262144 events
for all 199 groups gives a largest deviation of 2.232 standard errors
(group 579). The separate middle-current control, reduced to three scalar
groups, also reproduces its beta integral through first order.

~~~sh
src=scripts/lean/n4lo_x31/vrr
res=results/lean/n4lo_x31/vrr
work=$(mktemp -d)
xz -dc "$res/projected.json.xz" > "$work/projected.json"
PYTHONPATH=/home/anjie/programs/venvs/top-eeec-v3/lib/python3.12/site-packages \
    scripts/run_py312.sh -B "$src/../sectors.py" 4 "$work/vrr.json" "$work/projected.json"
sha256sum "$work/vrr.json"
/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$src/bubbles.wls" "$work/vrr.json" "$work"
for f in covered.json bubble_moments.wl bubble_total.wl bubble_series.wl; do
    cmp "$res/$f" "$work/$f"
done
OPENBLAS_NUM_THREADS=1 scripts/run_py312.sh -B "$src/check_bubbles.py" "$work/vrr.json" "$work"
~~~

## Four-loop reduction

The 629 groups outside [the direct set](covered.json) share 576 sets
of propagators and irreducible scalar products. Each Kira project has
four physical cuts with positive energies. On the input with simple
cut powers, the extra denominator (q−p₁)²−1 equals −x₁. On intermediate
cut dots it remains p₁²−x₁. Each target includes the corresponding parity
of the input and output powers. All projects preserve the powers of
the irreducible numerators.

For a fresh run generate vrr.json as in the parent README, then use
Kira 3.1, Fermat, python-flint and SymPy. Set cpus to a comma-separated
list of allocated CPU IDs. Use the source files in [catalog](../catalog/README.md)
and the [inverse moments](../tagged/README.md).

~~~sh
src=scripts/lean/n4lo_x31
export PYTHONPATH="$src:${PYTHONPATH}"
python3 -B "$src/batch.py" "$work/vrr.json" results/lean/n4lo_x31/vrr/covered.json "$work/vrun" "$cpus"
python3 -B "$src/weight.py" "$work"
python3 -B -m catalog.dots "$work/dots" "${cpus%%,*}"
python3 -B "$src/weight.py" "$work" results/lean/n4lo_x31/catalog/native.json.xz "$work/dots"
~~~

The first production run used six separately checked groups and 571
batch projects. Both arrangements are accepted only if all 828 IDs
occur once, including the 199 analytic IDs. The collector checks each
export against its original numerators. In weighted.json the weights
are pairs of polynomials in d, coefficients in ascending order. The
list needed gives the highest stripped ε power required for each master.
Any nonempty waiting or unresolved entry signals incomplete coverage.
The evaluated part excludes both unresolved masters and the 199 direct
integrations.

The [saved weights](weighted.json.xz) contain the complete Kira part.
The [additional 38 projects](../catalog/README.md) map 160 residual
integrals to scalar labels. After integration with dx/x the box family
of row 401 has two independent masters at full support. The new Kira
project in [dots.py](../../../../scripts/lean/n4lo_x31/catalog/dots.py)
converts rows 403, 405 and 420 to 401, 402 and pinches. A numerator in
the pinched triangle is eliminated with row 104. This lowers the
required orders of 401 and 402 to ε². Two alternative reductions,
also converting (157,106) and then (136,572,134,400), give exactly
the same physical coefficients through ε¹ in the common basis.

The final weighted sum uses 97 inverse moments, 8 ordinary moments
and 27 inclusive masters. The largest required order is ε⁸ for VRRR[4]
and VRRR[16]. The projected small-x branches of 383, 386, 398 and 408
enter with the qualifications and moment checks in the
[tagged table](../tagged/README.md). The [assembly](../../../../scripts/lean/n4lo_x31/finish.py)
adds the 199-group direct contribution exactly once and verifies all IDs.

[Two example reductions](crosscheck.json) test distinct steps. Group 18
requires 18 masters including genuine inverse moments. Group 347 is a
separate validation on the direct set, using 15 numerator monomials and
VRRR[4] through ε⁷. The coefficients from ε⁻⁶ through ε¹ agree exactly
with the independent triangle chart after restoring the phase and rate.
Group 347 enters the total through the direct set only.

~~~sh
python3 -B "$src/cut_kira.py" "$work/vrr.json" 347 "$work/vrr_347" 0:3,1:1 8
python3 -B "$src/cut_kira.py" "$work/vrr.json" 18 "$work/vrr_18" 0:4,1:1 9
for i in 347 18; do
    (cd "$work/vrr_$i" && "$HOME/programs/kira-3.1/bin/kira" --parallel=1 jobs.yaml)
done
python3 -B "$src/vrr/check_ibp.py" "$work" | diff - results/lean/n4lo_x31/vrr/crosscheck.json
~~~
