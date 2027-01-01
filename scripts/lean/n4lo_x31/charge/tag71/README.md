# Five-particle tagged moment 71 through ε⁹

The moment is the normalized five-particle phase-space average of
1/(x₁ s₄₅ s₁₃₅) at q² = 1 in d = 4−2ε. The phase-space volume and physical
prefactor remain external. The tag is simple even for an observable whose
unreduced detector denominator has a higher power.

Use the two hypergeometric functions and angular word recurrence in
`results/lean/n4lo_x31/rrr/README.md`. Write Aₙ for the sum of convergent
weight-n iterated integrals with those angular coefficients. Then the
dimensionless result is

    ε⁻¹ [−2(4ε−3)(5ε−4)(5ε−3)(5ε−2)]
      × exp[sum_{j≥2} (2^j−2) ζ(j) ε^j/j] × sum_{n≥3} Aₙ ε^(n−3).

The table extends the previous series by two orders, requiring weights
12 and 13. The symbols mz93, mz733 and mz553 are ζ(9,3), ζ(7,3,3) and
ζ(5,5,3), respectively, in decreasing summation order. The single z13
is ζ(13). The weight-12 generator ζ(6,4,1,1) drops out before export.
For the energy-style interface, convert the mz symbols to z9_3,
z7_3_3 and z5_5_3, adding to the original mz53, mz73, mz533 dictionary.

The reduction takes representatives under duality and uses all products
of lower weights, plus the convergent shuffle minus stuffle differences
with ζ(1). At weights 12 and 13 the systems have 3074 × 528 and 6147 × 1024
entries. Modular elimination selects independent rows. An exact rational
solve is then substituted into **every** equation. All nine earlier
coefficients from ε⁻¹ through ε⁷ agree symbolically with the energy table.

The numerical check directly integrates the unexpanded one-dimensional
Euler representation at five negative values ε=−i/10⁶ with 100-decimal
arithmetic. It evaluates MZVs separately by splitting each iterated path
at 1/2. After subtracting all lower orders for each of ε⁷, ε⁸ and ε⁹,
a fourth-degree endpoint extrapolation agrees to better than 6 × 10⁻¹⁷
in absolute value. The discrepancies are empirical.

Run in a writable directory with Python, python-flint, SymPy and mpmath.
Set EC_HOME to the energy repository, defaulting to ~/EC_N4LO.

```bash
python -B tag71.py 9
python -B check.py
```

The first command writes `tag71.json` and the second writes `check.json`.
