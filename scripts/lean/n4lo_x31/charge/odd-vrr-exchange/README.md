# Connected parity-odd four-quark exchange at one loop

These are the bare FFF, FFA and FAA exchange sources for the four-parton
one-loop times tree cut, F = CF, A = CA. Use a = αs/(4π), d = 4−2ε,
q² = 1 and tr 1 = 4. The distinct two-gluon final state is separate.
Scalar integration, coupling subtraction and nonsinglet axial
renormalization remain outside these source rows.

## Current, charges and normalization

The loop amplitude creates the pairs 12 and 34 and the conjugate tree
pairs 32 and 14. All four legs belong to one connected flavor trace.
For commuting traceless flavor matrices the tag signs are (+1,−1,+1,−1).
Repeated quark and antiquark interferences have equal integrated weights
because VA and the charge each change sign under reflection.

The generator adapts the FFf/FAf odd_pairs.py. It uses the E sewing in
scripts/lean/n4lo_x31/vrr_pairs/source.py and selects the 23 loop words
without a closed fermion bubble. Direct sewings contain a separate
flavor sum. The exchange fermion bubble belongs to FFf and FAf.
Both tree orders and all four tags give 184 rows, each with two
distinct generic-dimensional VA placements. The six classes give
32 plain, 48 wrapped, 24 parallel, 24 crossed, 40 cubic and 16
gluon-plus-ghost bubble rows. Original word, denominator, color and
routing comparisons are exact.

Write Gᵢ = Γ[q,μ,pᵢ] for the unit-weight antisymmetric three-form and
V = γ^μ. Each row appears with spin numerator

    c Qᵢ / 4 [ Gᵢ(loop) V(tree) − V(loop) Gᵢ(tree) ].

The right word is reversed and the minus sign is Dirac conjugation of Gᵢ.
Each orientation gives 4(d−2) for the signed two-particle Born trace.
The original interference coefficient c includes 2 Re and identical
particle statistics. One half averages the two orientations and one
half comes from 1/[(q·pᵢ)4(d−2)] = 1/[2xᵢ(d−2)] with xᵢ = 2q·pᵢ.

## Interface

The grouped polynomials in FFF.json.gz, FFA.json.gz and FAA.json.gz
have canonical tag 1. maps.json.gz retains every original ID, signed
charge, color coefficients, seven denominators, external permutation,
loop shift, and the two trace indices. Sectors(4).load supplies one
inverse x₁. OFFF.json, OFFA.json and OFAA.json are collected sectors.
The conventional VRR measure, phase and 1/(d−2) remain external.
When converting to Kira's −X convention, apply the sign conversion
for both input and output indices.

## Reproduction and tests

From this directory, set EC_HOME to the checkout (default ~/EC_N4LO).
Use the repository Python dependencies including python-flint,
NumPy and SymPy, and the existing FORM installation. The Linux
supervisor checks 20/5 GiB account headroom. It runs 23 batches of
eight rows with at most three workers, each capped at 950 MiB, then
runs assembly and verification serially.

    OUT=$(mktemp -d)
    python3 -B guard.py "$OUT"
    for c in FFF FFA FAA; do xz -dc "$EC_HOME/results/lean/n4lo_x31/charge/vrr_sources/O$c.json.xz" | cmp "$OUT/O$c.json" -; done

FORM sorts after each vector substitution, shortest linear combinations
first. Each of the six pilot topologies gave identical results with
and without this ordering. The verification evaluates every unmapped
word with explicit Clifford matrices at d = 4 and 6, antisymmetrizes
all six products, conjugates the tree and compares the individual
traces and mapped sums. The two orientations agree only at d = 4.
The gluon-plus-ghost double cut separately checks each tag and
orientation against the four-quark tree times (3d−2)/[2(d−1)].
The script verifies the color coefficients using SU(2), SU(3) and
SU(4) matrices and checks the exact FFF + 2 FFA + 4 FAA = 0 relation
for every denominator, since the exchange carries F(F−A/2).

| Color | Denominator groups | Sectors | Scalar targets |
| --- | ---: | ---: | ---: |
| FFF | 120 | 655 | 11,264 |
| FFA | 144 | 713 | 12,581 |
| FAA | 114 | 671 | 11,400 |

Across colors there are 12,599 unique scalar targets, of which
10,047 appear in all three colors and 2,552 appear in two. The
post-collection color identity holds separately for every one
of the 53,992 powers of d across those targets. Recheck the stored
sector tables with standard Python using

    cp report.json "$OUT/"
    python3 -B check_sectors.py "$OUT" | cmp - sector_checks.json

The measured maximum errors scaled by max(1, |reference|) were below
3.2 × 10⁻¹⁵ for individual traces, 4.3 × 10⁻¹⁵ for grouped polynomials
and 2.3 × 10⁻¹³ for the independent gluon-plus-ghost double cut.
The maximum difference between orientations is below 2.8 × 10⁻¹⁷
at d = 4 and reaches 0.303 at d = 6.
