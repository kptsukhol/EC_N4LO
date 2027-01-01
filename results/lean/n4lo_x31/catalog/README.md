# Four-loop cut maps and a tagged nonplanar vertex

All moments here are scalar integrals. A detector amplitude must still supply its
spin and color coefficient, symmetry and interference multiplicity and the
projector divisor. The map retains the tagged leg, uncut propagator powers,
and positive-energy phase space. It does not discard or integrate numerators.

## Use

With `scripts/lean/n4lo_x31` on the Python path, call
`catalog.match(n, den, tag)`. Write each squared propagator as a length-five
tuple of integer coefficients of the n outgoing momenta followed by the
5−n virtual loops. Repeat vectors for dots. Use a one-based leg for a
`dx/x` moment or `None` for `dx`. This returns one-based rows from the
[Magerya–Fekésházy tables](https://doi.org/10.5281/zenodo.15079434).
`catalog.maps` returns their explicit momentum substitutions. Each matrix
row gives a table l1, l2, l3, l4 or q in the input basis, in that order.
`catalog.inclusive(n, den, channel)` gives analogous maps with the
[Magerya–Pikelner](https://arxiv.org/abs/1910.07522) labels RRRR, VRRR, VVRR
or VRRV. Each entry of `catalog.values('VVRR[8]', 2)` gives a Laurent
coefficient through ε² inclusive. For example z2 means ζ(2), and z5_3
means ζ(5,3). The loader rejects requests above the supplied order.

The code orients the cut vectors to sum to q and identifies each xcut
with ±(q−pᵢ). To match a native routing, complete its cuts to a unimodular
basis with propagator momenta. Enumerate the images of those extra momenta
among the published propagators, with either sign and all orders. Check all
cut permutations and compare the full multiset of propagators modulo sign.
Any admissible match sends the selected basis to one of these bases.
The replay reroutes each table row and checks all returned maps, including
the determinant, q, cut vector signs, tag and powers. It also compares
normalized coefficients of overlapping VVRR and VRRV masters through ε⁶.

[The overlap](overlap.json) gives all unweighted literal matches between
the two publications. The 671 tagged rows with at least three cuts include
195 whose integral with dx equals one of the 97 named inclusive masters.
91 of those 97 have such a match. An empty list leaves basis conversion
open. Coincident rows for different tags only give this equivalence for dx.

## Normalization

At q² = μ² = 1, the two sources strip Φₙ and one timelike bubble B
per left loop and B* per right loop. See
[1910.07522, Sec. 1](https://arxiv.org/pdf/1910.07522) and
[2503.19837, App. A](https://arxiv.org/pdf/2503.19837). Put h = 1−ε,
m = 5−n and Δ = left loops minus right loops. For loop measures
\(d^d k/(i\pi^{d/2})\) and their conjugates, the factors of i have
already been removed. With \(g_0^2/a=(4\pi)^{2-\epsilon}e^{\gamma_E\epsilon}\),
the ratio \(\Phi_n/\Phi_2\) and the stripped bubbles then give

\[
 P= e^{3\gamma_E\epsilon}\cos(\pi\epsilon\Delta)
 \frac{\Gamma(h)^{n-1+2m}\Gamma(2h)^{1-m}\Gamma(1+\epsilon)^m}
 {\epsilon^m\Gamma((n-1)h)\Gamma(nh)}.
\]

`catalog.prefactor(cut, through)` expands this by logarithmic
differentiation. The choices RRR, VRR, VVR and VV*R have Δ equal to
0, 1, 2 and 0 respectively. The phase must follow the physical amplitude
even when the normalized master has a second name. Apply any factor of
two for interference and the projector divisor 1/(d−2) outside P. The
replay compares all four expansions to uncombined phase volumes and
complex bubbles at ε = 10⁻⁷.

## A nontrivial ε coefficient

For the crossed six-propagator form factor with scale s13, the scalar
is proportional to \(s_{13}^{b}\), where \(b=-2-2\epsilon\).
The literal inclusive match is VVRR[8]. The simplex measure has Dirichlet
parameters (h,h,h). Integration of this power shifts the s13 parameter
to h+b. Ratios of beta integrals, continued from convergent dimension, give

\[
 \frac{J_{229,dx/x}}{J_{\mathrm{VVRR}[8]}}
 =\frac{3h+b-1}{2h+b-1}=\frac{5\epsilon}{1+4\epsilon},
 \qquad
 \frac{J_{215,dx/x}}{J_{\mathrm{VVRR}[8]}}
 =\frac{3h+b-1}{2h-1}=\frac{-5\epsilon}{1-2\epsilon}.
\]

Row 229 tags p1, row 215 tags p2. The first ratio starts at ε,
VVRR[8] at ε⁻³ and P at ε⁻², requiring VVRR[8] through ε² and
P through ε³. [All six coefficients](overlap.json) include the slope

\[
 [P_{\rm VVR}J_{229,dx/x}]_1=
 -\frac{17465}{8}\zeta_2^2+2405\zeta_2\zeta_3+
 \frac{14875}{2}\zeta_2-3700\zeta_3-1156\zeta_5-\frac{16835}{3}.
\]

An independent numerical test uses the unexpanded hypergeometric
[A₆ in Eq. (5)](https://arxiv.org/pdf/hep-ph/0507061) including the
conversion \((-i)^2\). Integrating first over s13/x1 and then x1
produces \(B(h+b,h)B(2h+b-1,h)\). The check takes the odd part after
multiplication by ε⁴, subtracts the two lower odd powers and divides by
ε⁵. It uses no pole cancellation between cuts.

## Replay

The source files are hash checked. From the repository root run the following
with Python 3.10+, SymPy and mpmath. Reuse existing downloads where available.

```sh
mkdir -p /tmp/x31-tagged /tmp/x31-catalog
curl -fsSL https://zenodo.org/api/records/15079434/files/denominators-4l.m/content \
    -o /tmp/x31-tagged/denominators-4l.m
curl -fsSL https://arxiv.org/src/1910.07522v1 | tar xz -C /tmp/x31-catalog \
    anc/masters anc/topologies anc/RRRR.d4 anc/VRRR.d4 anc/VRRV.d4 anc/VVRR.d4
python3 -IB scripts/lean/n4lo_x31/catalog/check.py | diff - results/lean/n4lo_x31/catalog/overlap.json
```

Add `--numeric` to the Python command to evaluate the separate
hypergeometric check.

The ε coefficient from the hypergeometric check was
−175.46888264329128284061708. At 98 digits of working precision its
absolute difference from the analytic slope was below 8 × 10⁻²³.

## Inclusive endpoint and remaining Kira sectors

[Row 398 integrated with dx](dx398.json) reduces to seven VRRR masters.
The file records all six propagators in the chosen loop routing, the
irreducible scalar products, rational coefficients in d and the stripped
Laurent series through ε². The leading coefficient is −4/3 at ε⁻⁴.
The coefficient of VRRR[1] has a fourth-order pole at d = 4, so the
inclusive series is needed through ε⁶ for that term.

For these checks add python-flint, Kira 3.1 and Fermat to the dependencies
above. Use the binary paths and CPU allocation from `batch.py` and replace
CPU 13 by an allocated CPU when replaying elsewhere.

```sh
export PYTHONPATH="scripts/lean/n4lo_x31:${PYTHONPATH}"
python3 -B -m catalog.collect
python3 -B -m catalog.dx 398 2 13 /tmp/x31-catalog/dx398 | diff - results/lean/n4lo_x31/catalog/dx398.json
```

An optional final positive integer j requests the moment with xʲ,
with measure dx. For this run choose a separate scratch directory.
The code transforms the detected momentum with the denominator routing,
then adds (q−pᵢ)² to the basis when independent and expands the numerator
[1−(q−pᵢ)²]ʲ before solving.

After `weight.py` has written its list of residual keys, run

```sh
python3 -B -m catalog.native /tmp/x31-ibp/native.json /tmp/x31-catalog/vrun 13
```

This incrementally generates Kira projects for keys beginning with
`native`. The other keys, including dx moments, remain in the main
assembly. Each physical routing retains all signed powers, cut dots
and the off-shell definition X = 2q·p₁−p₁². Kira uses −X. The collector
applies the parity of the X power to both source and result. Sources
related by final-state permutations and shifts or reversal of the virtual
loop can share a reduction. The tagged leg stays fixed whenever X occurs.
The new seeds include one additional dot and at least rank two. Recognized
corners and single dots are requested as preferred masters. The command
returns nonzero if any native rows remain unmatched. Inspect the per-project
status files for failed exports before retrying in fresh scratch.
`catalog.native.substitute(weights, root)` accepts rational function
pairs from `catalog.collect.collect(path, raw=True)` and applies complete
exports from the specified scratch root.

The first energy moments of tagged rows [383](x383.json),
[386](x386.json), [398](x398.json) and [408](x408.json) provide
additional checks through ε². Regenerate with

```sh
for i in 383 386 398 408; do
  python3 -B -m catalog.dx "$i" 2 13 "/tmp/x31-catalog/x$i" 1 |
    diff - "results/lean/n4lo_x31/catalog/x$i.json"
done
```

Four additional inclusive moments are [54](dx54.json) through ε³,
[125](dx125.json) through ε⁴, [363](dx363.json) through ε⁵ and
[425](dx425.json) through ε³. The same replay command for 398 applies
after substituting the row ID, requested order and scratch path.

## The 160 VRR integrals left by the first reduction

[The compressed archive](native.json.xz) contains 160 signed source keys
in 111 symmetry classes. Its 38 Kira projects include the exact solver
configurations, mandatory targets, preferred bases where used, master
lists and exported reductions. The `rows` field associates every literal
source key with its coefficients on named integrals. A source key
`native[n,props,nu]` gives n cuts, the remaining propagator vectors with
the zero vector denoting X, and all fourteen signed indices. Each
coefficient is a pair of polynomials in d. The lists start with degree
zero and each denominator is monic. At this stage the named labels may
still obey linear relations. The final basis conversion and Laurent
expansion are separate.

Replay the configurations and reduction tables, checking the individual
rational functions for all 160 keys, with

```sh
python3 -B -m catalog.replay
```

Pass `results/lean/n4lo_x31/catalog/native.json.xz` in place of the
scratch root to `catalog.native.substitute` to consume the same checked
maps. To recompute from the archived Kira jobs, choose a fresh directory
and one available CPU, for example

```sh
python3 -B -m catalog.replay --solve /tmp/x31-catalog/recomputed 13
```

To regenerate the compressed file from completed project directories run

```sh
python3 -B -m catalog.replay --record /tmp/x31-ibp/native.json /tmp/x31-catalog/vrun
```

The archive excludes exploratory projects that did not enter the result.
For the highest-rank project, separating the rank-three seed from the
two-dot seed reduced the finite-field system to 25,654 equations. Its
single-CPU solve and export took 33.6 seconds. This project supplies
all three representatives of the last six source keys.
