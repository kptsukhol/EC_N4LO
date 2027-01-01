# One-loop × tree cut into a quark pair and three gluons

The [projection](../../../../scripts/lean/n4lo_x40/vrrr_gluon/project.py)
and [routing table](routing.json.xz) cover the full bare gluon source for
$C_F^4$ in this cut. The [partial integral](bare.json) includes 47 of the
2,187 nonzero groups. In the longitudinal rate it gives
$$
[B_4^{5,\mathrm{nested}}]_{C_F^4}=
\frac{17}{3\epsilon^3}+\frac{4643}{54\epsilon^2}
+\frac{81665/108-683\pi^2/27}{\epsilon}
+\frac{9392483}{1944}-\frac{63217\pi^2}{162}-\frac{5554}9\zeta_3
+O(\epsilon).
$$
This subset depends on the gauge. The rest of the gluon integrals and
the [identical-pair interference](../vrrr_pairs/) enter separately.

## Conventions and graph maps

Use $d=4-2\epsilon$, $h=1-\epsilon$, $q=\sum_{i=1}^5p_i$ and $q^2=1$.
The projected array stores one numerator per denominator multiset. Use
$s_{ij}=2p_i\cdot p_j$, $t_i=2l\cdot p_i$, $u=l^2$ and $x_1=2q\cdot p_1$.
Divide each numerator by $x_1(d-2)$ and the nine squares of the linear
combinations in `den` on $(p_1,\ldots,p_5,l)$. Repeated vectors give
higher powers. Loop propagators have $+i0$. Integrate with
$e^{\gamma_E\epsilon}d^dl/(i\pi^{d/2})$, take the real part and
average over unit-normalized massless five-body phase space, multiplying by
$$
 V_5=\frac{e^{3\gamma_E\epsilon}\Gamma(h)^4\Gamma(2h)}
 {\Gamma(4h)\Gamma(5h)} .
$$

Read the word from quark 1 to antiquark 2, with J carrying $-q$ and
a,b,h carrying $p_3,p_4,p_5$. Fix their order on the loop line to a,b,h.
The six equivalent external permutations cancel $1/3!$. The tree has
24 orderings. Virtual endpoints c,C carry $l,-l$ with c first. There
are $6!/(2\cdot 3!)-8=52$ loop words after dropping scaleless on-shell
self energies at the ends. Three external polarization sums give a
minus sign and the one-loop phase with the virtual metric agrees with
the [four-body convention](../../n4lo_x31/vrr/README.md). Including
$2\operatorname{Re}$ gives the weight $-2$. The [color reduction](../../n4lo_cf4/reuse/all_chords.json)
assigns unit $C_F^4$ coefficient to all 60 distinct chord words here.
Commutators, closed fermion loops and singlet currents carry other colors.

Each of the 6,240 rows retains the loop word, tree word and original tag
in `id`. The list `order` gives the old legs in new positions. The old
loop has image `loop` in the new basis. The tag becomes leg 1. Translate
each virtual propagator to $l^2$ in turn, allow either loop orientation
and minimize the negative entries, then the sorted denominator list and map.
Apply this map to the complete spin trace. Equal even traces are identified
under cyclic shifts, reversal and dummy renaming. The zero-based `group`
points to a row in `projected.json.xz`, retaining groups whose numerator
vanishes. The full 65 MiB array is reproducible from the generator and its
[hash](checks.json).

| Loop denominators | Groups | Nonzero |
| ---: | ---: | ---: |
| 2 | 598 | 480 |
| 3 | 814 | 672 |
| 4 | 638 | 532 |
| 5 | 409 | 348 |
| 6 | 176 | 155 |
| Total | 2,635 | 2,187 |

FORM contracts the four paired indices and generates all 10,395 Wick
pairings of twelve slashes, with $\operatorname{tr}1=4$. The
[shared collector](../../../../scripts/lean/n4lo_x40/six/trace/contract.cpp)
uses slot six for the virtual momentum when compiled with `-DVRRR`.
The $2l^2$ entry in a doubled dot product carries multiplicity two.
Direct integer-point Clifford matrices applied before mapping reproduce
every group at $d=4$ and 240 groups at $d=6$. For the integrated groups
a separate FORM run using `tracen` directly on the 134 original words
after routing reproduces each numerator at generic $d$.

## Integration

[Inputs](moments.json.xz) use the original zero-based group numbers.
The 31 bubbles and 16 one-mass triangles have a single scale $P^2$.
Write the loop factor as
$$
 e^{\gamma_E\epsilon}\cos(\pi\epsilon)
 \frac{\Gamma(\epsilon)\Gamma(h)^2}{\Gamma(2h)}(P^2)^{-\epsilon}.
$$
The bubble average sends $l\to-P/2$. For
$l^2,(l+a)^2,(l+P)^2$, $P=a+b$ and $a^2=b^2=0$, the scalar triangle
relative to the bubble contributes $(1-2\epsilon)/(\epsilon P^2)$.
The [moment code](../../../../scripts/lean/n4lo_x40/vrrr_gluon/moments.wls)
integrates rank one and two using the Feynman parameters of weights
$(-\epsilon,1,-\epsilon)$, including the metric term. A numerator
$l^2$ leaves a scaleless bubble. A separate polar average cutting the
first and last lines checks both tensor ranks. With angular weight
$(1-y^2)^{-\epsilon}/(1-y)$, the first two normalized moments are
both $1/(1-2\epsilon)$.

For groups 25, 1774, 2075 and 2076 the integrated numerator contains
a factor $s_{23}$. For group 810 it contains $s_{45}$. The code checks
polynomial divisibility before cancelling these factors. They are
listed in the input's `pinch` field.

The remaining masses form a [binary tree](../../n4lo_x31/rrr/README.md)
with possible tag-to-singleton denominators. The exponents in the beta
moments include the shift $-\epsilon$ of the loop scale. For the two
groups whose shifted invariant is a crossing edge, propagate the shift
through $x_q(1-z_q)$ with $x_q=2p_1\cdot p_q$ for cluster $q$ and
$z_q=x_{\rm left}/x_q$. Each [phase average](averages.json) includes
$1/x_1$ and the mass shift. Here `gm[c]` denotes $\Gamma(1+c\epsilon)$.
Multiply their sum by $V_5/(d-2)$ and the scale-independent part of
the loop factor. The pole order fixes the expansion depth. An
[independent sample](sample.json) at $d=12$ after loop integration
agrees with all 47 phase averages within 1.75 standard errors and with
their sum within 0.31 over 524,288 events.

## Replay

~~~sh
set -e
s=scripts/lean/n4lo_x40/vrrr_gluon
r=results/lean/n4lo_x40/vrrr_gluon
w=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
scripts/run_py312.sh -B "$s/project.py" "$w"
scripts/run_py312.sh -B "$s/check.py" "$w" > "$w/checks.json"
cmp "$w/checks.json" "$r/checks.json"
scripts/run_py312.sh -B "$s/moments.py" "$w"
xz -dc "$r/moments.json.xz" | cmp - "$w/moments.json"
scripts/run_py312.sh -B "$s/control.py" "$w"
/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$s/moments.wls" "$w"
cmp "$w/bare.json" "$r/bare.json"
cmp "$w/averages.json" "$r/averages.json"
scripts/run_py312.sh -B "$s/sample.py" "$w"
~~~
