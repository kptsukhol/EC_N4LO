# Connected parity-odd four-parton VRR charge, two gluons

The source contributes to the bare charge dipole with
color C_F C_A T_F n_f. Use α_s/(4π), q²=μ²=1, d=4−2ε, tr 1=4.
The normalization is the full dimensional VA Born term. There is no
inclusive rate division. The four-quark state, other multiplicities,
and current and coupling counterterms enter separately.

With traceless commuting source and detector flavor matrices, the
nonzero single-trace invariant requires both currents and the charge
tag on the primary open quark line. A lone source on the closed loop
would produce its separate vanishing flavor trace. This also excludes
a singlet axial triangle from this connected projection.
The second quark loop is untagged and carries T_F n_f. Reversing the
three-gluon fermion triangle gives the color commutator. Its direct tree
orderings give coefficients ±1/2 after stripping C_F C_A T_F n_f.
The parent bubble, triangle and ghost terms keep their original relative
signs. The ghost cut corrects the unphysical states of the covariant
polarization sums. The two original quark tags have signs Q_i=(+1,−1).

The input from vrr_gluon/flavor.py has c including 2 Re, Bose symmetry and
the ghost correction. Put x_i=2q·p_i, V=γ^μ and
G=Γ^[q,μ,p_i]=(qslash γ^μ pslash_i−pslash_i γ^μ qslash)/2.
The numerator includes

    c Q_i (G_left V_right − V_left G_right)/4 .

The two terms arise from the loop correcting either current. Reversal
of the antisymmetric three-form on the conjugate chain gives the minus
sign. The normalization uses one half for averaging the two orientations
of the existing real interference and one half from
1/(q·p_i)/[4(d−2)] = 1/[2 x_i(d−2)]. The remaining 1/x_i is passed to
the sector collector, leaving 1/(d−2) and the usual timelike VRR phase
and loop measure for the scalar assembly. The same vertices on the
two-body Born state give 4(d−2) for either signed orientation at q²=1.

The 72 rows comprise 32 bubble, 32 triangle, and 8 ghost terms. The
routing table lists four terms per row, with leading letters L or R for
the three-form placement and p or m for the positive or negative
Clifford word. It preserves the original diagram and tag, incoming
propagator routing, loop transformation, color factor and sign of each
term. The same map acts on the numerator, all denominators and the
tag. No inherited spin-zero filter of the vector calculation is used.

To regenerate, set EC_N4LO for a checkout other than ~/EC_N4LO, and use a
fresh scratch directory as OUT. Use Python with NumPy, SymPy, python-flint
and the FORM executable configured by vrr/project.py.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B oddgluon.py "$OUT"
python -B verify.py "$OUT"
```

The file OGFAf.json is in Sectors(4).collect() format with a single
inverse-energy factor. Diagnostic files include groups.json.xz,
routing.json.xz and checks.json. Verification uses separate six-term
antisymmetrized gamma matrices in d=4,6, explicit SU(2), SU(3), SU(4)
fundamental color generators and checks of every mapped propagator.
The two methods share the original graph inventory.

The 18 denominator groups give 102 sectors and 1,350 scalar targets.
The signed quark and antiquark tags agree **identically in d**, separately
for each current orientation in every group. The two orientations differ
in 14 of the 18 groups for generic d. All 14 differences vanish on setting
d=4. Either physical orientation alone would therefore miss dimensional
terms invisible to a four-dimensional check. The independent six-term
matrix test includes all 72 rows, and its largest scaled discrepancy in
the two sampled dimensions is below 10⁻¹⁴.
