# Shared reduction of the five-particle cuts

Use `PYTHONPATH=scripts/lean/n4lo_x31 python -B -m tangent_color OUTPUT`. The Python environment and the local master tables are the same as for the [first color](../tangent/README.md). With `--reuse`, the program checks the sources against `OUTPUT/coefficients.json.xz` and evaluates the saved weights. The first-color coefficient file is required when generating the reduction. It supplies the already reduced ordinary moments and an exact check on the new shared calculation.

## Source columns

For each column, combine the matching four-fermion and three-gluon products before cancellation and canonicalization. The source directory names and hashes of the uncompressed bytes are recorded in the reduction. Polynomial coefficients are rational. The loader clears denominators for each input group and restores the factor on accumulation. Each numerator basis is checked against the actual independent scalar products used by the IBP code.

Besides the exact propagator cancellation assertions in `sectors.py`, compare the new input table to the original unreduced polynomials independently. Choose the ten \(s_{ij}\) in lexicographic order as
\((-9,2,11,4,-4,10,-7,-2,8,-12)\), with \(q^2=1\), and set \(d=13\). Sum over all 120 permutations of that point, evaluating every numerator and denominator in the original convention, including \(x_1\). Compare in exact rational arithmetic to the same orbit evaluated from the signed indices, irreducible scalar products and shared polynomial denominators. There are no vanishing denominators. This checks the polynomial maps at an algebraic point outside the physical cut region.

## Elimination

The [fixed-mass null-vector identities](../tangent/README.md) and pivot algorithm are unchanged. At each level the pool receives one task per distinct denominator support. It builds the degree-two logarithmic fields once and uses the union of numerator ranks for each dot pattern across columns. Each triangular basis and its elimination history are shared by all surviving columns. The transported weights, pinches and remainders stay separate in every color. Unrestricted seeds first remove remaining numerators, then prioritize literal scalar matches. Unmatched six-line corners are changed to the same dotted basis as the first-color calculation. Any residual dotted numerator can be seeded with its own dots and rank. Its unit reduction is shared across all coefficients and all descendants are included.

The first-color column is carried through the same descent as the new colors. The generic-\(d\) comparison is made before master expansion. The code also checks the full Laurent series against the earlier result. Only the other columns enter the new cut file.
