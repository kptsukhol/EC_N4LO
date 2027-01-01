# Four-quark parity-odd one-loop interference

These are bare four-parton cut sources for the connected nonsinglet VA
charge dipole. The other four-parton state with two gluons contributes
separately to FAf. Loop integration, coupling and axial counterterms,
and inclusive normalization are outside this source. Use
a = α_s/(4π), F = C_F, A = C_A, f = T_F n_f, q² = 1, d = 4−2ε and tr 1 = 4.

## Flavor and signs

Take commuting traceless flavor matrices with a nonzero single trace of
the two currents and the detector. On the direct (12,34) sewing both
currents are on the primary 12 line. A detector on 34 gives a separate
zero flavor trace. Splitting the currents leaves at least one isolated
current trace. In the exchange (12,34) against (32,14) the fermion
lines close into a single trace, so all four tags are present.
The signed tags in original order are (1,−1,0,0) and (1,−1,1,−1),
respectively. The repeated antiquark contribution equals the repeated
quark contribution by charge conjugation and relabeling. Both the
VA interference and the charge tag change sign under this reflection.

The script inserts distinct markers for the two currents in the loop
and tree words of scripts/lean/n4lo_x31/vrr_pairs/source.py, and checks
every original word, denominator, color and momentum map. Of the 25
loop graphs for each tree placement, the 23 without a fermion bubble
give the direct contribution, with two primary tags. The two remaining
graphs on the exchange sewing insert a virtual fermion bubble. Direct
fermion bubbles carry Fff. Exchange graphs without a fermion bubble
carry other colors. This gives 92 direct and 16 exchange rows.

Let G_i = Γ^[q,μ,p_i], V = γ^μ and x_i = 2q·p_i. Each original
interference coefficient c includes 2 Re, color and statistical
factors. In particular the exchange bubble has (c_FFf,c_FAf) = (−4,2).
With Q_i from the signed tags, each row contributes the spin numerator

    c Q_i /4 × [G_i(loop) V(tree) − V(loop) G_i(tree)].

Both tree words are reversed. The minus sign is the conjugation of
the three-form. The factor 1/4 removes the original factor of two for
the now separate VA placements and includes the 1/2 in
1/[(q·p_i) 4(d−2)] = 1/[2 x_i(d−2)]. FORM checks the charged Born
trace 4(d−2) at q² = 1 in each orientation. The scalar assembly must
still provide 1/(d−2) and the usual timelike VRR measure and phase.

## Output and replay

The grouped files FFf.json.gz and FAf.json.gz use canonical tag 1.
The map file maps.json.gz records both spin indices in each row, the
charge, numerical color coefficients, seven denominators, external
permutation and the original loop as a linear combination of the
new momenta. Each source initially includes **one** inverse x_1 through
Sectors(4).load. The collected OFFf.json and OFAf.json use the common
VRR conventions. Apply the sign conversion for −X to both input and
output indices when using Kira.

| Color | Nonzero denominator groups | Sectors | Targets |
| --- | ---: | ---: | ---: |
| FFf | 35 | 280 | 3885 |
| FAf | 38 | 349 | 4714 |

Run from this folder with EC_HOME set to the EC_N4LO checkout
(default ~/EC_N4LO), FORM at the path used in vrr/project.py, Python
with SymPy, NumPy and python-flint, and a fresh OUT. The Linux guard
uses the repository's 20/5 GiB thresholds, one worker and an address
space cap of 1400 MiB.

~~~sh
OUT=$(mktemp -d)
python3 -B guard.py odd_pairs.py "$OUT"
python3 -B guard.py verify_odd_pairs.py "$OUT"
~~~

The second command checks explicit Clifford matrices at d=4,6 on the
unmapped words, with all six orderings in the antisymmetrization and
Dirac conjugation of the tree. It compares every spin trace, denominator
map and grouped polynomial. A separate double cut of the fermion bubble
averages opposite axes in its rest frame, and compares each exchange tag
and each VA placement to the independent four-quark tree interference
times −2(d−2)/(d−1). The color checks use explicit generators for
SU(2), SU(3) and SU(4). The graph census is shared with the energy source.

The measured maximum discrepancies scaled by max(1, |reference|) were
2.1×10⁻¹⁶ for individual traces, 3.1×10⁻¹⁶ for groups, and 2.3×10⁻¹³
for the independent exchange double cut (upper bounds rounded upward).
No scalar reduction or master integral enters these tests.
