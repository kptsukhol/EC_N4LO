# Connected parity-odd two-loop interference with the three-particle tree

The file VVR.json contains the bare two-loop times tree VA charge
dipole in the FFf and FAf channels at a³. Use a = αs/(4π), F = CF,
A = CA, f = TF nf, μ = Q, d = 4 − 2ε and zₖ = ζ(k). Each coefficient
is divided by the dimensional VA Born trace. The eight entries of
each series.wl VVR row span ε⁻⁶ through ε¹. The cut starts at ε⁻⁵.
Other multiplicities, coupling renormalization and the nonsinglet axial
renormalization are separate. No inclusive rate division is applied.

## Projection

Use massless outgoing q₁, antiquark₂, g₃ with q = p₁+p₂+p₃ and q² = 1.
The connected flavor trace selects primary tags with charges (+1,−1).
Use the signed dipole insertion divided by q·pᵢ on each tag. With
unit-weight antisymmetrization, put

    Tᵢ^μ = Γ[q,μ,pᵢ]
         = slash(q) γ^μ slash(pᵢ) − q^μ slash(pᵢ)
           + (q·pᵢ) γ^μ − pᵢ^μ slash(q).

VA denotes a vector two-loop amplitude times the conjugated axial
tree. In the trace its right insertion is −Tᵢ. AV uses Tᵢ on the left
and an ordinary vector on the right. Both two-particle Born projections
give 4(d−2) at unit scale. The real gluon has spin sum −g. The source
retains both GJ and JG tree orders, both tags and both placements of Tᵢ.
An on-shell zero for an energy longitudinal tag need not vanish here.

The standard three-body scalar assembly supplies 1/[(d−2)xᵢ] with
xᵢ = 2q·pᵢ and twice the real part. The desired Born divisor and dipole
instead give 1/[2(d−2)xᵢ] per placement with the two placements summed.
Accordingly each stored color weight is one fourth of the energy
graph weight in the original integer units of 1/8. One half accounts
for the Born normalization and one half averages the placements in
the twice-real-part convention. The dipole sign is in the numerator.

## Coverage and checks

The fermion source in scripts/lean/n4lo_x31/vvr_color/graphs.py supplies
eight bubble-dressed single-exchange words and the three orders of the
merging virtual gluons, with a bubble on either leg or the fermion
triangle. There are 17 graphs and 136 nonzero interference rows. This
includes all positions of J. External on-shell self energies vanish
in dimensional regularization. Routes use the basis (p₁,p₂,p₃,k,l),
positive squared momenta with repetition and the same momentum maps
for numerator and denominator. The compressed manifest retains every
ID, original denominator, external and loop map, mapped family, tag
denominator, stripped color weights and both numerator digests.

* The two-channel FORM traces agree with explicit Minkowski gamma
  matrices with six-term antisymmetrization and direct Dirac conjugation.
  The maximum scaled residuals are 1.63 × 10⁻¹³ at d = 4 and 1.20 × 10⁻¹¹
  at d = 6. The two orientations agree at d = 4 and differ at d = 6.
  These checks share the graph routings and color factors.
* The finite-field map test compares all 136 rows before and after
  mapping. The FFf and FAf reductions require 1,087 and 1,668 targets,
  respectively. Of 1,946 unique integrals, 1,440 reuse existing rules.
  Kira reduced the remaining 506 and two additional right-hand sides.
  Direct substitution reproduces all 55 Kira master coefficients at
  (d,y,z) = (29/7,5/23,7/23) and (33/8,4/19,9/19) for each color.
* The master basis change is inverted and checked exactly. The rows
  contain four PA and two NA entries for FFf and eight PA and two NA
  entries for FAf. NB and PE vanish. External permutations preserve the
  phase integral. Interpret the final rows under that integration.
* The integration uses scripts/lean/n4lo_x31/vvr_color_integration,
  including the cosine of 2πε. The rational orders after inner
  reduction are 1 and 2 and canonical boundaries start at −4 and −5
  for PA and NA. Both require relative order six to reach ε¹.
  The alternating sums agree with direct numerical evaluation to better
  than 10⁻⁴³. The VVR totals reduce to z₂, z₃, z₅ and their products.
* As a normalization check, FFf has leading pole coefficients 16/3
  and 296/9. They agree with the unresolved product of the NLO real
  poles (4,6) and the two-loop Ff vertex poles (4/3,56/9) in odd_x22.
  This comparison follows integration.

## Replay

Run from a writable scratch directory. The scripts expect EC_HOME
(default ~/EC_N4LO), EC_BASE (default /tmp/x31-vvr) and EC_COLOR
(default /tmp/x31-vvrcolor). The phase replay uses the stored canonical
boundaries and relations from EC_COLOR and Wolfram 15. The full replay
also uses the n4lo_x31 fixed, close1 and basis tables in EC_BASE, the
fs, fsclose, gl and glclose tables in EC_COLOR, Python with NumPy,
FORM, Kira 3.1 and Fermat. The Linux launcher applies the repository's
20/5 GiB memory guard and limits the group to two logical CPUs.

    bash /path/to/odd_vvr/run.sh phase
    bash /path/to/odd_vvr/run.sh all

Each invocation creates a fresh subdirectory and compares the analytic
rows to the stored files. The full replay also checks the source manifest
and all projected master rows.

## Connected FFF, FFA and FAA projection

The pure-color source uses 60 double chords and 95 gluon or ghost
graphs. The cut includes both tree orders, both primary tags and both
placements of the three-form. The 1/4 factor described above is put
into each spin polynomial, preserving the integer color units. The
quartic contraction uses the three pair orderings (a,b,c,d), (a,c,b,d)
and (a,d,b,c). There are 1,240 numerators. Direct gamma matrices with
explicit metric contractions at d = 4 and 6 agree with the FORM
expressions within 7.6 × 10⁻¹² scaled by max(1, |reference|). Interchanging
VA and AV has a maximum scaled residual of 1.1 × 10⁻¹³ at d = 4. The two
placements differ at d = 6, so keep both in dimensional regularization.

The corrected source and the Kira inputs have identical scalar support.
The master projection starts with 5,638 distinct targets in FFF, 6,423
in FFA and 5,927 in FAA. Across the three colors there are 6,978 targets.
The energy tables supply 4,013 and the new selection contains 2,965.
Each momentum routing and both numerator hashes are in pure.routes.json.gz.

After two rounds of follow-up reductions (26 targets and one target),
Kira left four rank-four integrals in NA sector 62 as local masters.
The rank-three window did not cover them. The final pass checks all
right-hand sides against the original 55 masters, and seeds sector 62
at $(r,s,d_{\rm dots})=(6,4,1)$ and $(7,2,2)$. Its four rules leave
no additional masters. Both the projection and the rational probes
include these rules. The Kira process group peaked at 2,518 MiB in the
main reduction. Its local limit is 4 GiB with the 20/5 GiB account
guard unchanged.

The compact projection groups repeated denominators and uses python-flint
over Q(d,y,z) after setting u = 1−y−z, v = y and w = z. It combines
coefficients before and after each round of IBP substitutions. The
original Wolfram code performs the change of basis and checks its inverse.
As a control on the implementation, applying both reductions to FFf and
FAf gave equal rational functions for all 55 coefficients and for the
transformed PA, NA, NB and PE rows. The probe compares the ungrouped
sources and Kira rules to the reduced coefficients at two rational points.

Each of FFF, FFA and FAA contains the integrated bare contributions
in series.wl, with numeric.wl giving the corresponding numerical values.
The VVR row is the sum of PA, NA, NB and PE through $\epsilon^1$.
The [assembly](../../../../../results/lean/n4lo_x31/charge/odd_x31.md)
adds the one-loop square, the other cut multiplicities and counterterms.

The three color directories store the transformed coefficients of
the PA, NA, NB and PE integrals. They precede phase-space integration.
The two probes checked all 55 coefficients for each color at each point.
The replay makes the denominators monic in the multivariate polynomial
ring to remove large common scalar factors. Exact cross multiplication
verified all 165 results against the original fractions.

To start from the archived basis coefficients, use the same EC_COLOR
environment as above and a fresh scratch directory. This step needs no
solver databases.

~~~bash
cd "$EC_HOME/scripts/lean/n4lo_x31/charge/odd_vvr"
w=$(mktemp -d)
export COLORS="FFF FFA FAA"
for c in $COLORS; do
  mkdir "$w/$c"
  cp "$c"/{pa_total.wl.gz,na_total.wl.gz,nb_total.wl.gz,pe_extra.wl} "$w/$c/"
done
bash integrate.sh "$w"
for c in $COLORS; do cmp "$w/$c/series.wl" "$c/series.wl"; done
~~~

For the full reduction use a new directory as follows. The
input tables and environment are as above. The source generator uses
four FORM workers. The remaining stages are serial apart from Kira's
two workers.

~~~bash
cd "$EC_HOME/scripts/lean/n4lo_x31/charge/odd_vvr"
w=$(mktemp -d)
export COLORS="FFF FFA FAA"
python3 -B pure.py "$w"
python3 -B guard.py python3 -B pure_check.py "$w"
bash map.sh "$w"
python3 -B guard.py python3 -B pure_manifest.py "$w"
cmp "$w/routes.json.gz" pure.routes.json.gz
bash reduce.sh "$w"
bash compact.sh "$w"
bash probe.sh "$w"
bash integrate.sh "$w"
~~~
