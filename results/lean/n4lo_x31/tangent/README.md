# Complete bare five-parton cut in the pure \(C_F^3\) projection

[cut.json](cut.json) gives the Laurent coefficients through \(\epsilon^1\), using the [five-parton source convention](../rrr/README.md) including \(V_5/(d-2)\). In particular the pole part is

\[
\begin{aligned}
[B_3^{\rm RRR}]_{C_F^3}={}&
\frac{24}{\epsilon^4}+\frac{244}{\epsilon^3}
+\frac{4496/5-396\zeta_2+3552\zeta_3/5}{\epsilon^2}\\
&+\frac{-129139/50-3990\zeta_2+22096\zeta_3/25+95552\zeta_2^2/25
+1792\log(2)\zeta_3/5-1024 h_{31}/5}{\epsilon}
+O(1).
\end{aligned}
\]

The coefficients at orders −7 through −5 vanish in the direct sum. The result includes all 705 groups and 7726 numerator terms after collecting the three-gluon and identical-flavor exchange sources. The [diagonal and nested results](../rrr/README.md) are overlapping checks. The other cuts and rate normalization are separate.

The [tangent IBP implementation](../../../../scripts/lean/n4lo_x31/tangent/README.md) maps the whole projected integrand to 27 [inclusive](../catalog/README.md) and 87 [tagged](../tagged/README.md) scalar masters. The pole orders of these coefficients determine the individual expansion depths recorded in `needed`. The maximum through order seven occurs for the volume and [tagged row 71](../rrr/tag71.json). The other tagged masters need at most order three. The result uses the small-energy projection for rows 462 and 653 as described by the tagged calculation. Its assumptions apply to this cut. The same reference defines the HPL and GPL symbols.

[coefficients.json.xz](coefficients.json.xz) includes all generic-d coefficients and the 11 ordinary moments needed in the endpoint subtraction for rows 89, 522, 629 and 631. Additionally, [462.json](462.json) gives the first positive moment for row 462 through order one, for an independent test of the differential solution. Its weights use the same increasing-power rational representation.

## Reproduction

From the checkout root, use Python with python-flint and SymPy and the existing catalog data. The light replay starts at the saved reduction. The tests compare 18 individual moments to direct nesting in Wolfram 15 and the sum of the 99 compatible source groups (691 terms) to their independent exact integrals. Both comparisons agree identically in \(d\).

```sh
export PYTHONPATH=scripts/lean/n4lo_x31
r=results/lean/n4lo_x31
w=$(mktemp -d)
python -B "$PYTHONPATH/sectors.py" 5 "$w/rrr.json" "$r/rrr/exchange.json.gz" "$r/rrr/ggg.json.gz"
cp "$r/tangent/coefficients.json.xz" "$w/"
python -B -m tangent "$w/rrr.json" "$w" --reuse
cmp "$w/cut.json" "$r/tangent/cut.json"
python -B -m tangent.check
python -B -m tangent.check "$w/rrr.json"
python -B -m tangent.check462 > "$w/462.json"
cmp "$w/462.json" "$r/tangent/462.json"
```

Omit `--reuse` for a complete reduction. The coefficient table includes the SHA-256 of the source, with exchange first.
