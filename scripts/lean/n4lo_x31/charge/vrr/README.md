# Parity-even charge, four-quark one-loop interference

The outputs are bare longitudinal numerator sources before reduction and integration. Use the same four-body phase, one virtual bubble, timelike phase and full d-dimensional Born divisor as in the energy VRR integration. The interference, color, identical-particle and detector factors are already included. The labels FFf, FAf, FFF, FFA, FAA refer to F=C_F, A=C_A and f=T_F n_f. Only quark-pair states are included here. In particular FAf, FFF, FFA and FAA also require separate two-gluon sources.

For the charged current producing A and anti-B, let q_W=Q_A−Q_B and x_i=2q·p_i at q²=1. The vector trace with the two longitudinal contractions is unchanged. The energy source weights a tag by x_i/2. Replacing it by Q_i/q_W introduces the ratio 2 Q_i/(q_W x_i). The tag is routed to leg 1 using the saved numerator and denominator maps before grouping.

For direct terms, charge conjugation and relabeling in the summed phase space average (Q_A,−Q_B,Q_C,−Q_C) with (−Q_B,Q_A,−Q_C,Q_C) for any emitted flavor C. Thus the relative factors are (1,1,0,0)/x_i. This argument uses both orientations of the complete interference. A neutral pair alone does not imply vanishing local charge flow.

For exchange the two identical-particle cases are the A sea assignment (Q_A,−Q_B,Q_A,−Q_A) and the B sea assignment relabeled as (−Q_B,Q_A,−Q_B,Q_B). Their sum gives (1,1,1,−1)/x_i relative to the energy source, which already sums the two cases. The original statistics signs and the factor 2 Re stay in the graph coefficients. The exchange with a virtual fermion bubble contributes to both FFf and FAf with color weights −4 and +2. A single off-diagonal current on a separate closed flavor trace vanishes.

All groups of FFf and FAf preserve the constant tag factor. In FFF, FFA and FAA there are two mixed groups each, recorded in `exchange.json`. For those colors multiply each original spin trace by its factor before summing. All colors use two powers of X = (0,0,0,0,0) before any propagator cancellations. The output arrays P*.json use `Sectors(4).collect()` in scripts/lean/n4lo_x31/sectors.py. The four cut indices are initially one. A target has powers [1,1,1,1] + pow + (−p) for the irreducible exponents p in each term. Kira uses −X, so keep the parity of both the input and output detector powers.

## Replay from the EC_N4LO checkout

Set EC_HOME to the repository root. Use Python with SymPy, NumPy and python-flint, plus the FORM executable configured by vrr/project.py. Pass a new writable directory as OUT.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python -B pairs.py "$OUT"
python -B exchange.py "$OUT"
python -B check_pairs_q.py "$OUT"
```

The second command optionally accepts the saved ungrouped spin.txt as an additional argument. The independent replay in the third command always regenerates 448 FORM spin traces. It checks all original energy group polynomials and the new charge sectors at generic d. It also compares separate Clifford matrix traces, momentum maps, and grouped weighted numerators at d=4,6. The SU(2), SU(3), SU(4) color tests reuse the energy source tests. These checks cover the source. No master integral values enter.
