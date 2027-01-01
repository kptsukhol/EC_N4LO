# Four-quark VRR source

The [generator](../../../../scripts/lean/n4lo_x31/vrr_pairs/source.py)
contracts the bare one-loop amplitude against the conjugate tree in CDR.
These are **projected integrands**, with the measure, momentum convention
and Born factor of the [first color](../vrr/README.md). The files
`{FFA,FAA,FFf,FAf,Fff,S}.json.xz` feed the common
[sector collector](../../../../scripts/lean/n4lo_x31/sectors.py) alongside
the other four-parton sources at the same color. Here $F=C_F$, $A=C_A$,
$f=T_F n_f$ and $S=d^{abc}d^{abc}(\mathrm{Tr}\,Q)^2/(N_c\mathrm{Tr}\,Q^2)$.
Every tagged term includes the real-interference factor two.
The $FFF$ control is already stored in the 75 `exchange` entries of
[projected.json.xz](../vrr/projected.json.xz) in the same order.

| Color | Summed groups | Exactly zero after summation |
|---|---:|---:|
| FFF | 75 | 0 |
| FFA | 90 | 0 |
| FAA | 71 | 0 |
| FFf | 34 | 8 |
| FAf | 32 | 0 |
| Fff | 3 | 0 |
| S | 7 | 0 |

## Graphs, flavor and color

The loop amplitude has lines $(12,34)$, with $J$ on 12 and
$P=p_3+p_4$. For each tree ordering and tag, the 25 loop words come
from eight virtual insertions on 12, two on 34, six two-gluon exchanges,
three cubic corrections on 12, two on 34, and two $J$ placements for each
of the gluon-plus-ghost and fermion vacuum polarizations. External bubbles
and the four-gluon tadpole are scaleless. A closed quark triangle with
one vector current and two gluons vanishes by charge conjugation.

[Mapping](mapping.json.xz) records channel, topology, both loop-side
fermion words, conjugate tree word and original tag. `order` and `loop`
send all momenta into the new basis, with the detected parton first.
`coefficients` contains color and statistics weights. `groups` refers to
zero-based rows in each projected file. There are 448 records.

* **D** has the same primary line in the tree. Its 200 tags give 132
  nonzero spin traces. The baseline weight is $2Ff$.
* **E** exchanges 1 and 3 in the tree. It has 123 nonzero traces in
  200 tags. Identical-quark and identical-antiquark interference give the
  baseline $-4FX$, $X=F-A/2$, as in the first color.
* **S** places the tree current on 34. For a nonzero vector-singlet sum
  both traces must see at least three generators. Reversing a line
  with only two cancels its partner. The six two-gluon exchanges
  give 48 tags with 28 nonzero traces. The pair of three-generator traces
  gives a symmetric term $d^{abc}d^{abc}/16$ for either ordering.
  Including the interference gives $S/8$. The terms proportional to
  $f^{abc}f^{abc}$ cancel identically in each of the seven groups.

For D and E the following multipliers act on the corresponding baseline.
The ordering is from quark to antiquark on each line.

| Virtual exchange | D | E |
|---|---:|---:|
| Both ends on one line without enclosing the bridge | $F$ | $F$ |
| Both ends enclose the bridge vertex | $X$ | $X$ |
| Two bridges in the same order | $2F-A$ | $F-A$ |
| Two bridges in opposite order | $2F-A/2$ | $X$ |
| Cubic correction | $-A/2$ | $-A/2$ |
| Gauge or fermion bubble | $A$ or $f$ | $A$ or $f$ |

For the two-bridge case the primary ordering is $c,a$, carrying
$l,P-l$. Direct color traces have words $cab$ and $cab$ or $acb$,
where $b$ is the tree bridge. Exchange joins the words into one trace.
At the cubic vertex all momenta enter, in the order $c,a,z$ with
$(l,P-l,-P)$ for primary emission or $(l,-P-l,P)$ for secondary emission.
With $ig_s\gamma^\mu T^a$ the loop measure gives
$i f^{caz}T^cT^a=-A T^z/2$. The Lorentz vertex starts with
$g_{ca}(p_c-p_a)_z$ and includes both cyclic terms.

## Self-energy and checks

Keep the two bridge denominators $P^2$ and loop denominators
$l^2,(l-P)^2$. Modulo massless tadpoles and terms longitudinal in
$P$ the color-stripped tensors are

$$
N_{g+\mathrm{gh}}^{\mu\nu}=2P^2g^{\mu\nu}+(2d-4)l^\mu l^\nu,
\qquad N_f^{\mu\nu}=-2P^2g^{\mu\nu}-8l^\mu l^\nu .
$$

The secondary pair is conserved. The primary line is conserved in $P$
after summing the two placements of $J$. Angular averaging gives the
transverse coefficients $(3d-2)/(2(d-1))$ and $-2(d-2)/(d-1)$ relative
to a scalar bubble multiplying the original bridge.

[Independent checks](../../../../scripts/lean/n4lo_x31/vrr_pairs/check_pairs.py)
use explicit SU(2), SU(3), SU(4) generators and Clifford matrices at
$d=4,6$. The full gluon, ghost and fermion two-point tensors agree with
the two transverse coefficients. Direct spin contractions check every
tagged numerator and every mapped sum, with maximum scaled discrepancy
$2.13\times10^{-15}$. Rest-frame axis pairs integrate a rank-two bubble
exactly. Boosting them to $P$ and undoing the source maps reproduces
$-4(d-2)/(d-1)$ times a separate tree calculation for each tag in
$Fff$ to $1.42\times10^{-14}$, with the scalar bubble stripped.

~~~sh
src=scripts/lean/n4lo_x31/vrr_pairs
res=results/lean/n4lo_x31/vrr_pairs
work=$(mktemp -d)
scripts/run_py312.sh -B "$src/source.py" "$work"
OPENBLAS_NUM_THREADS=1 scripts/run_py312.sh -B "$src/check_pairs.py" "$work"
for f in FFA FAA FFf FAf Fff S mapping; do
    xz -dc "$res/$f.json.xz" | cmp - "$work/$f.json"
done
~~~
