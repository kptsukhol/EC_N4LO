# Parity-odd five-body exchange contribution

Use the commuting traceless flavor convention and the single-trace
coefficient $\mathrm{tr}(T\{Q,R\})$. Work at $q^2=1$ in $d=4-2\epsilon$
with $\mathrm{tr}(1)=4$. The vector amplitude contains the ordered
pairs $(12,34)$. In the conjugate amplitude the current sits on pair
$32$ and the other pair is $14$. Joining the two amplitudes produces one
trace in spin and flavor. The tags on particles $1,2,3,4$ therefore carry
$(+1,-1,+1,-1)$ times the same flavor factor, including the two particles
on the secondary pair. The gluon carries zero charge. This extends the
ordering in `charge_flow_detector_all/derive_rr.py`, the signed one-half
weights in `charge_flow_detector_all/scalarize_rr.py` and the exchange
factor in `nnlo_detector_moments/stage_cut.py` of the conformal bridge.

The two quark permutations times the two antiquark permutations give
four squared-amplitude orderings after fixing the external flavors.
Crossing only the quarks or only the antiquarks gives eight ordered
interferences. Each has a relative Fermi minus sign and the identical
state has denominator $2!2!$, so the integrated multiplicity for one
representative is $-2$. Charge conjugation sends the vector current to
minus itself, the three-form to itself, and the signed detector to minus
itself. Thus the quark and antiquark exchanges have the same sign. The
code checks both contractions separately without identifying them by hand.

The three-form vertex on the reversed chain is
$-\Gamma^{[q,\mu,p_i]}$. The conjugation sign cancels the sign of the
external gluon's covariant polarization sum. The detector factor after
the dimensional Born division is $1/[2x_i(d-2)]$ with $x_i=2q\cdot p_i$.
The scalar files include the $1/2$, the signed charge, the $-2$ and a
single inverse energy fraction. The remaining common divisor is $d-2$.
The result is additive to the three-gluon state. Applying the same
multiplicities twice would give an incorrect result.

`exchange.maps.json.gz` records all $22^2\times 4$ choices of the tree
terms and the detector tag. In each record the fields are the two
tree labels, tag, product of the signed tree factors, two color indices,
momentum permutation, denominator key and signed charge. The momentum
permutation acts on all slashed momenta, cubic vertex factors and
propagators. Both numerator and denominator refer to the new tag 1.

The independent numerical calculation uses explicit color matrices,
Minkowski spinors and transverse gluons in $d=4,6$ with $N_c=2,3,4$.
It expands all six antisymmetrized products at the axial vertex and
checks the external-gluon Ward identity. The two entries in each
check are the contributions of the separate quark and antiquark
exchanges. They sum to the value extracted from the mapped FORM
polynomials after averaging over the 120 external permutations.

Use the direct-cut environment with the existing color table. The same
scripts also accept `direct` in place of `exchange` for the flavor-summed
primary-current cut. Use a fresh output directory per mode.

```sh
export EC_N4LO=$HOME/EC_N4LO OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
tmp=$(mktemp -d)
cp color.json "$tmp/"
for f in source check collect; do python3 -B "$f.py" "$tmp" exchange; done
```

| Exchange color | Denominator groups | Collected sectors | Scalar targets |
|---|---:|---:|---:|
| FFF | 177 | 690 | 12298 |
| FFA | 197 | 709 | 12927 |
| FAA | 143 | 663 | 12205 |

At the fixed symmetrized test points for SU(3), the signed exchange
sum before the common divisor is $-5387.577835156857$ for $d=4$ and
$-15853.816029498616$ for $d=6$. The projected FORM polynomials agree
with the spinor calculation to better than $2.6\times10^{-13}$ relative
for all six color and dimension choices. The maximum Ward norm was below
$4.8\times10^{-13}$. Scalar targets across colors overlap and can share
reductions. These checks precede integration.
