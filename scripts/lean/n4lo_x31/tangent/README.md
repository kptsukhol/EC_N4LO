# Five-body tangent IBP for the projected RRR contribution

Using the project Python environment, run from the checkout root after generating the parent sector table. The first command performs the reduction, the second applies the same master data to saved coefficients, and the last compares with a separate nested phase-space calculation using Wolfram 15.

```sh
export PYTHONPATH=scripts/lean/n4lo_x31
python -B -m tangent /tmp/x31-ibp/rrr.json /tmp/x31-tangent/reproduction
python -B -m tangent /tmp/x31-ibp/rrr.json /tmp/x31-tangent/reproduction --reuse
python -B -m tangent.check
```

## Identities

Set \(q=\sum_{i=1}^5 p_i\), \(Q=q^2\), \(s_{ij}=2p_i\cdot p_j\), and \(x_1=2q\cdot p_1\). The positive-energy cut measure is \(\prod_i d^d p_i\,\delta_+(p_i^2)\,\delta^d(q-\sum_i p_i)\). The vector fields vary one momentum at a time,

\[
 E_i p_i=p_i,\qquad T_{ijk}p_i=s_{ij}p_k-s_{ik}p_j .
\]

The cut divergences are \(d-2\) and zero. Both variations are tangent to the null cone and vanish at the origin. In scalar products the field grades \(b\) are zero and one. For homogeneous \(F\) of degree \(h\) in scalar products the relation at \(Q=1\) is

\[
0=\left\langle (\operatorname{div} V) F + V(F)
 - \big[5(d-2)/2+h+b\big] V(Q)F\right\rangle .
\]

In fact integration by parts differentiates the conservation delta function. Lorentz covariance gives \(\langle F V(q)^\mu\rangle=q^\mu \langle F V(Q)\rangle/(2Q)\). Taking the total \(q\)-divergence and using homogeneity yields the displayed coefficient. Identities are continued in dimensional regularization. The implementation multiplies identities by two.

For the first pass, combine dilations times quadratic monomials with rotations times linear monomials. Eliminate coefficients of every \(V(D_i)\bmod D_i\) and \(V(Q)\bmod Q\) simultaneously over the integers. The resulting fields preserve the denominator powers. Seed with irreducible scalar products and extend with unrestricted identities for residual numerators and dots. The solver performs fraction-free elimination on each top sector over \(\mathbb{Q}(d)\), then transports the weighted source through the pivot history in reverse order to build all pinches. Each sector uses the parent scalar-product basis with a reserved \(Q\) slot. Propagator slots encode \(1-\nu_i\), irreducible slots encode \(-\nu_i\), and \(I(\nu)\) uses \(D_i^{-\nu_i}\).

A pinch canonicalizes the daughter using the same permutation on numerator and denominator. When \(x_1\) disappears as a denominator, the full permutation group is available. Any surviving numerator power of \(x_1\) follows the image of the old \(p_1\). The same step reduces the ordinary \(x_1^j\) moments required by tagged endpoint subtractions.

## Files

`coefficients.json.xz` stores the parent sector table SHA-256, generic-d rational coefficients in `weights` and the auxiliary reductions in `ordinary`. A pair gives numerator and denominator coefficients in ascending powers of \(d\). The inclusive and tagged conventions are those of the adjacent catalog and tagged modules. Row 71 uses the direct high-order series in `charge/tag71.json`, which extends `rrr/tag71.json` through order nine. The common factor and Born normalization are applied once via the parent `weight.evaluate` routine. The raw RRR cut is separate from virtual cuts and from renormalization.
