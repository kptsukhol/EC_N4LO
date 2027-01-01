# Connected parity-even charge VVR

Each `series.wl` and `numeric.wl` has a VVR row ordered from
ε⁻⁶ through ε¹ for the bare longitudinal charge numerator at order
(α_s/(4π))³. We use d=4−2ε, μ²=Q²=1 and the full dimensional Born rate.
The two virtual loops are on the same side of the cut and the conjugate
tree is real, so the timelike factor is cos(2πε). The one-loop square,
higher multiplicities, coupling renormalization and inclusive rate division
are separate. The color letters F, A and f mean C_F, C_A and T_F n_f.

| Color | Energy rows | Charged rows | Scalar targets | Ward rows |
| --- | ---: | ---: | ---: | ---: |
| FFF | 200 | 100 | 3103 | 60 |
| FFA | 354 | 168 | 3545 | 104 |
| FAA | 338 | 146 | 3054 | 96 |
| FFf | 24 | 12 | 615 | 8 |
| FAf | 44 | 18 | 969 | 13 |

The existing FFf result lives in the sibling vvr_FFf directory. Fff is
scaleless in this cut. The same normalization and charge projection apply
to all five rows. Reflection of the integrated quark pair lets us average
the two normalized charges to 1/2 each. In the energy calculation a tag
carries x_i/2, with x_i=2q·p_i/Q². Removing the gluon tag and dividing
each retained term by x_i before collecting equal scalar integrals thus
implements this charge moment. The tag is reconstructed in the permuted
basis and checked against the first denominator factor. The additional
denominator depends only on external invariants, so the loop IBPs are unchanged.

For FFF, abelian.py takes all 60 retained chord words at unit color weight
(8 in the integer normalization). The current-first and current-last words
are included just once. It constructs the longitudinal replacements by
the same FORM contractions as for the gluonic colors. All physical and
Ward scalar targets are covered by the existing tables. See
`scripts/lean/n4lo_x31/vvr_color/README.md` for graph signs, generic-d
projection and the scalar basis. The Ward tests use the original gluon tag
and check the common amplitudes. The charge projector is checked separately
against a helicity construction with weights (1,1,0)/x_i² for all six
permutations of (9,10,11)/30 through ε¹. This tests a kinematic orbit.
For the integrated result the endpoint reduction and alternating-sum
reduction use the existing canonical tables in
`scripts/lean/n4lo_x31/vvr_color_integration`.

The leading ε⁻⁴ poles of FFF, FFA and FAA provide a normalization check.
At ε=0 the two charged tree weights sum to an integral of 2, since
each contributes the simplex integral of 2x/(1−z)² or its reflection.
The squared one-loop double pole gives (2C_F+C_A)² for the two-loop
interference after the factor 2 cancels the exponential factor 1/2.
Thus the coefficients are 8, 8, 2. The numerical checks in check.wls
use the stored independent GPL evaluation.

## Replay

Use Python 3 with NumPy, FORM, Wolfram 15 and the energy caches EC_COLOR
(default /tmp/x31-vvrcolor) and BASE (default /tmp/x31-vvr). EC_HOME
defaults to ~/EC_N4LO. Run from fresh writable scratch and use the
original command to resume completed stages after interruption. The
account guard requires 20 GiB headroom for a new color and stops workers
below 5 GiB. Each kernel is pinned to a CPU and has a 4.1 GB virtual address limit.
The supervisor stops work above 4 GiB combined resident memory.

```sh
python3 -B /path/to/run.py --jobs 2 FFA FFF FAA FAf FFf
```

The scripts write work_COLOR directories. Inspect the *.log files for
projection, Ward, integration and helicity tests. The comparison.wl files
contain the six Laurent coefficients of the two projections followed by
the maximum absolute residual. The scalar rows are archived in deterministic
gzip format, except for the two-entry PE row.

For a shorter replay, add --replay to the same command. This re-integrates
the stored scalar rows against the canonical tables and compares series.wl
byte for byte. To check the stored sums and normalization only, run
`WolframKernel -noprompt -script /path/to/check.wls`.
