# Parity-even charge RRR with three gluons

These FFF, FFA, FAA tables cover only the $A(1)\bar B(2)g(3)g(4)g(5)$
tree cut. Add the corresponding four-fermion exchange contribution once.
Use $a=\alpha_s/(4\pi)$, $\mu=Q$, $q^2=1$, massless CDR with
$\mathrm{tr}(1)=4$ and the full dimensional Born divisor. Each key is
a product of propagators including two powers of $x_1=2q\cdot p_1$.
Divide the polynomial by the key, average over unit five-body phase space
and multiply by $V_5/(d-2)$.

With a current contraction by the tag momentum on each side, the projector
is $4/x_i^2$. Division by the Born trace $2(d-2)$ gives weights
$2(Q_A,-Q_B,0,0,0)/(Q_A-Q_B)$ relative to the common factor.
Reversal of the open line and all generator orderings preserves the
integrated vector-current product. The two primary-tag integrals are
equal. Hence use weights $(1,1,0,0,0)$ before grouping.

The script reuses the ordered tree and longitudinal Ward subtractions
from `scripts/lean/n4lo_x31/rrr_gluon`. The three gluons are untagged
and interchangeable, so fixing the left ordering cancels $1/3!$.
All six right orderings and all six ordered pairs of longitudinal
replacements are included. Each of 5664 map rows records right ordering,
Ward pair, diagram IDs, original primary tag, signed momentum product,
permutation and denominator key.

The transverse-state check uses the original unequal charges $2/3,-1/3$,
both assignments of primary momenta and all six left and right orderings.
In $d=4,6$ the three color coefficients agree within $4.2\times10^{-15}$
relative. The longitudinal Ward residual is below $3\times10^{-13}$.
The color matrix was checked against explicit fundamental generators
for SU(2), SU(3), SU(4). Run from this directory with a local checkout.

```sh
export EC_N4LO=$HOME/EC_N4LO OPENBLAS_NUM_THREADS=1
w=$(mktemp -d)
python3 -B source.py "$w"
python3 -B check.py "$w"
```
