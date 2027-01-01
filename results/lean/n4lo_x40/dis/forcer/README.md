# FORCER backend for the spin-two forward amplitude

[Unit tests](units.json) cover one to four loops with Euclidean \(Q^2=1\),
\(d=4-2\epsilon\), measure \(e^{\gamma_E\epsilon}d^dk/\pi^{d/2}\) per loop.
The default FORCER options are `msbarexpand=4,keepzeta2,polyratfunexpand=off`.
Depth four returns through \(\epsilon^{4-L}\) at \(L\) loops. Positive powers
of `iN` denote numerator powers. These are bare scalar tests and do not
include physical projectors or mixing counterterms.

## Routing

[backend.py](../../../../../scripts/lean/n4lo_x40/dis/forcer/backend.py)
reads conserved incidence graphs from the local FORCER `notation.h`.
It solves for each edge in independent loop variables. Parity cut sizes
filter the templates before matching the signed integer edge equations.
The chosen map fixes \(Q\) and has an integer inverse, with unit absolute
Jacobian. The input list must specify a supported propagator family.
Include pinched lines with power zero. Repeated and opposite momenta share
a denominator. Pure \(Q\) propagators evaluate to one.

```python
from forcer.backend import route, run
r = route([[0, 1], [1, 1]])   # k1 and Q+k1
value = run(work, {"reflection": r.term("1+2*Q.k1", [1, 1])})
assert value["reflection"] == "0"
```

`r.p` gives signed aliases in input order. `r.trace(expr,nphotons)` maps
the corresponding fermion vectors `v1,...`, inverse squares `z1,...`
and appends the last `nphotons` denominators. All 3,984 quark and photon
base graphs at orders 1–4 reconstruct in the mapped coordinates. The
[77 test integrals](topologies.json) use the first such graph per
template, with one unit factor per distinct directed fermion momentum
and per photon, including coincident photon poles.

## ISP and sector tables

`maps.py` calls FORCER's matching and `ToForcer` on labelled
\(2p_i\cdot p_j\) probes. The extra squared denominators prevent the package
from discarding pinched tadpoles. Factoring out the image of the unit
monomial leaves one linear form per dot. Rows `i j c0 ... c14` specify
\(2p_i\cdot p_j=c_0+\sum_{a=1}^{14} c_a\,\mathtt{i}a\) with \(i\le j\),
\(p_0=Q\). Read the denominator index from the diagonal row's nonzero
coefficient, including any permutation. All vertex momentum equations
hold when contracted with every edge in these tables.

`sectors.py` maps the support of **negative** powers into a bit mask,
bit \(a-1\) corresponding to `i` index \(a\). Character 1 at that zero-based
offset in `*.masks` retains the sector. A missing loop direction or a
component of the denominator span disconnected from \(Q\) gives a scaleless
integral, including with polynomial tensor numerators. Fundamental circuits
of this regular graph matroid have identical supports over the rationals and
over the field of two elements. The binary test agrees with the independent
integer elimination in `compact.sectors` on all 56,196 masks, retaining 6,781.

`fast.py` starts from a direct FORM polynomial in ISP powers.
`packed.reduce_isp(work, {topology: path})` accepts the spin trace format
`+rat(...,128)*i1^-1*...` with a polynomial in `ep` and optional `lab`.
It combines like powers in exact rational arithmetic. Each line is a complete
signed term. Files over 16 MiB split on term boundaries before FORM reads
them. FORCER receives the sum with explicit loop orders, starting at
`DoForcer` after the ISP mapping. The original FORCER installation stays
unchanged. Independent FORM labels verify each of the 77 scalar results
against the graph path.

## Replay

From the repository root with Python 3.10+ and the local FORM installation,
run in a fresh scratch directory.

```bash
set -e
s=scripts/lean/n4lo_x40/dis/forcer
r=results/lean/n4lo_x40/dis/forcer
w=$(mktemp -d)
python3 -B "$s/verify.py" "$w" --full
cmp "$w/units.json" "$r/units.json"
cmp "$w/topologies.json" "$r/topologies.json"
python3 -B "$s/maps.py" "$w/maps"
python3 -B "$s/sectors.py" "$w/maps"
python3 -B "$s/verify_maps.py" "$w/compare" "$w/maps" "$w/topologies.json"
```

For the production traces generate the two tables under
`local/cache/n4lo_x40/dis/forcer/maps`. The compact outputs here retain
the reference integrals and replay code without the scratch tables.
