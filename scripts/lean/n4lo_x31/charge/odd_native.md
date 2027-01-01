# Signed four-particle VA reductions

The primary Kira map uses 14 signed indices, including four cut
propagators. The extra rows act on the exact functions of d before
the dotted basis changes. In a checkout with the n4lo_x31 and charge
script directories on PYTHONPATH, apply the following once per color.

    from catalog import extra, dots
    from odd_native import substitute as signed_native
    import dot356
    known = extra.load(extra.EXTRA)
    weights = dots.substitute(signed_native(primary, known=known), dotted)
    dot356.substitute(weights)

Use the exchange plus **same-color** two-gluon source, e.g. OFFF and
OGFFF for the FFF coefficient. The three combinations contain 22,623,
27,141 and 24,656 target occurrences for FFF, FFA and FAA respectively.
Never replace an unknown label by a zero row to clear a coverage error.

## Massless loop with null external momentum

Four labels in the union have virtual denominators k² and (k−p₁)²
and one or more polynomial scalar-product numerators. The remaining
denominators, including the detector, are independent of k. The cut
p₁² is simple. Combining the propagators with a Feynman parameter u
and shifting k by u p₁ leaves only a power of k² plus u(1−u)p₁².
The latter term vanishes on the cut. Every tensor integral in the
shifted numerator is therefore scaleless in dimensional regularization.
This argument holds in an analytically regulated domain before endpoint
continuation. A derivative of the p₁² cut would invalidate this step.
The test in scale_free examines the active virtual lines and the
specific separating cut power. A failed orbit lookup alone never
implies this zero.

## Nonzero rows

After the scaleless check the energy archive leaves 154 literal labels,
or 130 distinct orbits. The signed maps include both the off-shell
detector convention and cut powers. The Kira denominator (q−p₁)²−1
is the negative of the continued detector at q² = 1. Both the source
and each resulting master acquire the corresponding parity of the
detector power. No p₁² substitution is made on a dotted p₁ cut.
Kira 3.1 with FireFly ran the seeds of catalog.native.prepare on the
exact missing indices. For each intermediate row all signed coefficients
are composed in Q(d), using the known basis and the available pair
identity. The compact archive retains the literal project inputs and
exports, the checksum of its energy base, and reduced rational pairs.

Running python3 -B odd_native.py rebuilds the family momenta, cut
slots and target orders, parses every exported row, resolves the
intermediate integrals and compares the coefficients to the compact
table. It does not repeat the Kira solves. Matching the final tagged
master depths and expanding the physical cut are separate operations.
