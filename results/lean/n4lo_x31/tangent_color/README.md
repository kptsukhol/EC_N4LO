# Five-parton contribution to the remaining colors

The Laurent coefficients in [cut.json](cut.json) multiply the following color structures with \(F=C_F\), \(A=C_A\), \(f=T_F n_f\). The normalization is the bare longitudinal rate in powers of \(a=\alpha_s/(4\pi)\). The common factor \(V_5/(d-2)\) is included, as in the [first color](../tangent/README.md).

| Column | Multiplier | Input groups after cancellation | Numerator terms |
|---|---|---:|---:|
| FFA | \(F^2 A\) | 806 | 8679 |
| FAA | \(F A^2\) | 812 | 8943 |
| FFf | \(F^2 f\) | 304 | 2029 |
| FAf | \(F A f\) | 493 | 3979 |
| S | \(d^{abc}d^{abc}(\operatorname{tr} Q)^2/[N_c\operatorname{tr}(Q^2)]\) | 394 | 3785 |

Here \(Q\) denotes the flavor charge matrix. The vector singlet uses the convention of the [four-fermion source](../rrr_pairs/README.md). The two non-Abelian gluonic columns also include the [three-gluon source](../rrr_gluon/README.md). At this multiplicity there is room for at most one extra fermion pair, so no \(F f^2\) term occurs in this cut. The complete \(F^3\) column is the previously published result and enters the new calculation as a check.

[coefficients.json.xz](coefficients.json.xz) stores the source hashes, exact orbit checks, all color coefficients and ordinary moments. Numerators and denominators are given in ascending powers of \(d\). Negative indices mean numerator powers. The [reduction](../../../../scripts/lean/n4lo_x31/tangent_color/README.md) combines the color requests at each denominator support. Separate color weights act on the same triangular IBP bases. The master normalizations and endpoint assumptions follow the [inclusive](../catalog/README.md) and [tagged](../tagged/README.md) calculations. Only the bare RRR contribution is included.

## Checks

The six columns had 2983 sector occurrences, including the terminal volume, corresponding to 710 distinct supports in the main pass. One extra unit reduction resolved the singlet numerator \(s_{13}^3\) over \(x_1 s_{345}s_{125}s_{1245}^2\). Its additional IBP seeds used a dot on \(s_{1245}\) through numerator rank three. The resulting lower sectors were all reduced.

All 114 generic-\(d\) master coefficients of \(F^3\) agree exactly with the previous single-color calculation. A separate solve with only the three pair columns FFf, FAf and S produced identical FFf coefficients. It used a different basis for FAf, with differences on RRRR rows 1 and 3 and tagged rows 77, 433, 443, 496 and 498. Its FAf Laurent series agrees exactly at every order through \(\epsilon^1\).

| Column | Scalar masters | Leading pole | Coefficient of \(\epsilon^1\) |
|---|---:|---:|---:|
| FFA | 114 | \(30/\epsilon^4\) | 162696.2756141884 |
| FAA | 114 | \(9/\epsilon^4\) | 422791.5190369319 |
| FFf | 25 | \(-28/\epsilon^3\) | −107277.7841966681 |
| FAf | 38 | \(-6/\epsilon^3\) | −60956.8773558803 |
| S | 95 | \(O(\epsilon^{-1})\) | −33.6107662213 |

The displayed decimals use the [common GPL evaluator](../constants/README.md). The saved Laurent series are analytic. The 11 ordinary moments required for the endpoint subtractions were already available from the first color. No virtual cut or rate normalization is included in these checks.

## Replay

From the checkout root with python-flint and SymPy, the following evaluates the saved generic-\(d\) coefficients through \(\epsilon^1\). Omit `--reuse` to regenerate the coefficients directly from the source tables.

```sh
export PYTHONPATH=scripts/lean/n4lo_x31
r=results/lean/n4lo_x31/tangent_color
w=$(mktemp -d)
cp "$r/coefficients.json.xz" "$w/"
python -B -m tangent_color "$w" --reuse
cmp "$w/cut.json" "$r/cut.json"
```
