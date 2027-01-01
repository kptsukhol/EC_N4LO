# Four-gluon diagonal contribution to the bare six-particle cut

In the [four-gluon conventions](../gluon/README.md), the part with identical
fermion-line orderings in the amplitude and its conjugate gives
\[
 [B_4^{6,\mathrm{diag}(4g)}]_{C_F^4}
 =-\frac4{3\epsilon^3}-\frac{20}{\epsilon^2}
 +\frac{52\pi^2/9-2407/12}{\epsilon}
 -\frac{20165}{12}+\frac{260\pi^2}3+\frac{1312}9\zeta_3+O(\epsilon).
\]
This gauge-dependent subset is already included in the full four-gluon
source. Count it once. It excludes the off-diagonal orderings and all
identical-flavor exchange products.

The [maps](maps.json) retain all 30 diagonal products after fixing the
gluon order on the left, equivalent to 720 labeled products with the
\(1/4!\) divisor. Within this gluon source exactly these records have
four distinct invariant masses, each squared. Their 11 groups include
one zero. Each forms a binary tree of nested or disjoint subsets.
The [driver](../../../../../scripts/lean/n4lo_x40/six/diagonal/compute.py)
uses the [recursive phase-space moments](../../../n4lo_x31/rrr/README.md)
on six leaves, integrating the full FORM numerator in each group.
The [group averages](diagonal.json) include \(1/(d-2)\) and the detector
denominator. Only the Laurent sum also contains \(V_6\).

An [independent unweighted sample](sample.json) checks the same FORM
numerators by direct phase-space integration at \(d=12\). Over
1,310,720 events the ten nonzero groups agree to within 0.81 estimated
standard errors and the sum to within 0.90. This tests the rational
averages at a convergent dimension. The analytic continuation to
\(d=4-2\epsilon\) uses the beta moments.

~~~bash
set -eo pipefail
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
s=scripts/lean/n4lo_x40/six/diagonal
r=results/lean/n4lo_x40/six/diagonal
py=/home/anjie/miniforge3/envs/py312/bin/python
w=$(mktemp -d)/diag
"$py" -B "$s/compute.py" "$w"
cmp "$w/maps.json" "$r/maps.json"
cmp "$w/diagonal.json" "$r/diagonal.json"
"$py" -B "$s/check.py" "$w"
~~~
