# Five-parton one-loop exchange at $C_F^4$

This [source](../../../../scripts/lean/n4lo_x40/vrrr_pairs/source.py)
covers the identical-quark interference of
$q(1)\bar q(2)q(3)\bar q(4)g(5)$. For the complete bare five-particle
cut add the [three-gluon channel](../vrrr_gluon/README.md).
The [partial integral](partial.json) evaluates 27 of 3,268 nonzero
exchange groups in Feynman gauge. Its poles need the remaining cuts
and groups for physical interpretation.

## Scope and maps

Use the charged vector current $J_{AB}$, $A\ne B$, with primary and secondary
lines $12,34$ in the loop and $32,14$ in the tree. After the flavor sum,
direct squares carry at least one $n_f$ and disconnected currents belong
to the vector singlet. The exchange spin sum closes one trace with
$\operatorname{tr}1=4$ in CDR. The [color contraction](../../n4lo_cf4/reuse/all_chords.json)
gives unit $C_F^4$ coefficient on all 70 distinct four-chord words.
A commutator cancels this unit term. Pure Yang-Mills vertices and
ghosts contribute to other colors. External self-energies have no scale.

The factor $+4$ combines the gluon polarization $-g$, a Fermi minus
sign, two crossed choices divided by $2!$, equal contributions from
the repeated quark and repeated antiquark flavors, and the $2\Re$ of
the one-loop interference. The covariant polarization sum applies to
the full Abelian source. Keep all five tags.

| External gluon emission | Tree | Loop on line 12 | Loop on line 34 | Two bridges |
|---|---:|---:|---:|---:|
| Primary | 6 | 48 | 6 | 24 |
| Secondary | 4 | 16 | 16 | 18 |

In [routing.json.xz](routing.json.xz) the ID is `E.loop.tree.tag`.
Each slash separates primary and secondary words from quark to
antiquark. $a$ is the external gluon. The single bridge $b$ (tree
$h$) carries the sum $P$ of the secondary pair and any real emission
from that pair. The virtual ends $c,C$ have outgoing momenta $l,-l$.
For two bridges the primary emissions $c,b$ carry $l,P-l$ in that order,
fixing the exchange symmetry once. The conjugate words are reversed
in the spin trace. The 128 loop words, ten trees and five tags give
6,400 records. The [common projector](../../../../scripts/lean/n4lo_x40/vrrr_gluon/project.py)
applies the same relabeling, loop shift and reversal to numerators
and denominators. The `order` field lists the old particle in each new
slot and `loop` gives the old loop in the new six-vector basis.

The generated `full/projected.json.xz` (84 MiB, retained in local cache)
uses the zero-based `group` in the maps. Divide `num` by the nine squared
momenta in `den`, with repeats, and by $x_1(d-2)$, where $x_1=2q\cdot p_1$
and $q^2=1$. The vectors use the basis $(p_1,\ldots,p_5,l)$.
The polynomials use $s_{ij}=2p_i\cdot p_j$, $t_i=2p_i\cdot l$ and $u=l^2$.
Use $+i0$ on the loop, with conjugate tree denominators. Take the real part
of $e^{\gamma_E\epsilon}\int d^dl/(i\pi^{d/2})$ and the normalized
five-body average times
$V_5=e^{3\gamma_E\epsilon}\Gamma(h)^4\Gamma(2h)/(\Gamma(4h)\Gamma(5h))$,
$h=1-\epsilon$. [Checks](verified.json) record the hashes and counts.
Explicit Clifford matrices test all 4,378 grouped sums at $d=4$ and
398 at $d=6$, including the transported denominators and tags.

## Analytic subset

For a virtual self-energy on a line of momentum $K$, the loop average
replaces its single internal slash by $\slashed K/2$. Contraction
and cancellation of one repeated propagator give the original tree
times $(2-d) B(K^2)^{-\epsilon}/2$ with
$B=e^{\gamma_E\epsilon}\cos(\pi\epsilon)\Gamma(\epsilon)
\Gamma(h)^2/\Gamma(2h)$. The projector cancels $d-2$, leaving
$-V_5 B/2$ multiplying the [ten signed averages](self_energy.json).
They correspond to the first ten IDs in order $0,2,1,3,4,5,6,8,7,9$,
each summed over five tags. This exhausts the 28 groups with six distinct
squares, of which 22 are nonzero. Their bare contribution is

$$
-\frac{24}{\epsilon^3}-\frac{1274}{3\epsilon^2}+
\frac{856\pi^2/9-4764}{\epsilon}
-\frac{86367}{2}+\frac{5044\pi^2}{3}+\frac{6520\zeta_3}{3}.
$$

[Integration](../../../../scripts/lean/n4lo_x40/vrrr_pairs/integrate.wls)
uses the [binary phase moments](../../n4lo_x31/rrr/README.md).
If the root splits into momenta $P,R$ and $i$ belongs to $P$, a
numerator $2R\cdot p_i$ divided by $x_i$ gives $1-z$ with
$z=2P\cdot p_i/x_i$. On the $134,25$ partition average the pair
orientation when the detector is in 134, or the uniform orientation
of 134 when the tag is 2. The remaining Dalitz ratios of 134 are
Dirichlet with parameters $(h,h,h)$. On the $1345,2$ partition every
nonzero tagged numerator contains $s_{2i}$, and the angular factor
is common. Strip it and add the tags before integrating the four-body
decay. A single spectator gives beta moments. In the topology with
overlapping triples put $x=s_{145}, y=s_{345}, u=s_{45}$ in units
of the jet mass squared. The only residual moments are
$\mathrm{mm}[k]=\langle u^k/(xy)\rangle$ for $k=0,-\epsilon$,
each with an explicit $O(\epsilon)$ coefficient before $B$.
For $0<x,y<1$ the normalized density is proportional to
$[u(xy-u)(1+u-x-y)]^{-\epsilon}$ on
$\max(0,x+y-1)<u<xy$. The integral at four dimensions is finite,
$12(\zeta_2-1)$. The script integrates this density as a polynomial
also at $d=16$. [Direct five-body sampling](bubble_checks.json)
checks each placement on 262,144 unweighted events, with largest
deviation 1.25 standard errors. Here `gm[c]` denotes $\Gamma(1+c\epsilon)$.

The [triangle contribution](triangles.json) is disjoint. The
[one-mass triangle reduction](../../../../scripts/lean/n4lo_x40/vrrr_gluon/moments.wls)
uses both rank-one and rank-two contractions with the mass shift kept
in the five-particle phase integral. The [five averages](triangle_averages.json)
multiply $V_5 B/(d-2)$. The [phase-space check](triangle_checks.json)
at $d=12$ used 524,288 events, with largest deviation 1.47 standard
errors. The other 3,241 nonzero groups still require evaluation.

## Replay

Run from the repository root into a new cache directory. The shared
FORM contractions use three single-threaded workers.

~~~bash
set -e
s=scripts/lean/n4lo_x40/vrrr_pairs
g=scripts/lean/n4lo_x40/vrrr_gluon
w=$(mktemp -d -p "$PWD/local/cache/n4lo_x40")
kernel=/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel
export OPENBLAS_NUM_THREADS=1
scripts/run_py312.sh -B "$s/source.py" "$w/full"
scripts/run_py312.sh -B "$s/verify.py" "$w/full" > "$w/verified.json"
"$kernel" -noprompt -script "$g/moments.wls" "$w/full"
scripts/run_py312.sh -B "$g/sample.py" "$w/full"
scripts/run_py312.sh -B "$s/selfenergy.py" "$w"
"$kernel" -noprompt -script "$s/integrate.wls" "$w"
scripts/run_py312.sh -B "$s/sample.py" "$w" > "$w/validation.json"
cmp "$w/partial.json" results/lean/n4lo_x40/vrrr_pairs/partial.json
~~~
