# Six distinct masses with a binary outer split

The [signed trace](../../trace/README.md) yields 237 groups with six
different invariant masses before cancellations. Among 193 nonzero
groups, exactly 100 split into two daughter clusters at the outermost
decay. Their total in the [bare longitudinal normalization](../../gluon/README.md)
is
\[
\begin{aligned}
[B_4^{6,\mathrm{binary}(6)}]_{C_F^4}={}&
 \frac{40}{3\epsilon^4}+\frac{875}{3\epsilon^3}
 +\frac{11459/3-50\pi^2}{\epsilon^2}\\
&+\frac{155677/4-20461\pi^2/18-8386\zeta_3/9}{\epsilon}\\
&+\frac{4091341}{12}-\frac{136856}{9}\pi^2
 -\frac{209075}{9}\zeta_3+\frac{1841}{30}\pi^4+O(\epsilon).
\end{aligned}
\]
This subset excludes the 93 nonzero groups with three or four daughters.
The [result](binary.json) keeps the source hash, zero-based indices in the
sorted 237-key file, exact generic-\(d\) coefficients of the normalized
[inclusive masters](../../../../n4lo_x31/catalog/README.md), their required
expansion depths and the Laurent series. Only the Laurent series include
\(V_6/(d-2)\). The four series add to the expansion of the summed coefficients.

| Label | Daughters | Groups | Method |
|---|---|---:|---|
| five | 12345 and 6 | 79 | Remove \(s_{16}\) from the numerator |
| four | 1234 and 56 | 14 | Remove \(s_{16}s_{56}\), then average the decay of 56 |
| pair | 12 and 3456 | 5 | Cancel \(s_{12}^2\), then average the direction of 3456 relative to the tag |
| three | 123 and 456 | 2 | Cancel one propagator from each daughter |

For the first three blocks we verify the numerator identities exactly and
apply the [same spectator moments](../../near/README.md) and five-particle
tangent IBP as in the five-mass calculation. Eleven inclusive masters
suffice. The coefficients for the four-plus-two block are three times those
for the two-plus-four block, separately for each of the four masters
appearing there.

For the two groups at indices 64 and 65, the right daughter carries
\(s_{45}s_{46}\), and the left carries \(s_{12}s_L\) with \(L=13,23\),
respectively. Each signed numerator equals
\(\sum_{i=45,46}\sum_{j=12,L}s_i s_j P_{ij}\)
by exact polynomial division with zero remainder. After these cancellations
all eight integrals have a nested decay tree, so the
[recursive moments](../../../../n4lo_x31/rrr/README.md) apply directly.

The [unweighted check](sample.json) compares 98,304 six-particle events
at \(d=12\) with the reduction evaluated on an independent sample of
98,304 five-particle events. The four block differences are within
1.06 estimated standard errors. Both sides omit the common Born divisor
and phase-space volume.

## Replay

From the checkout root, use the [trace shards](../../trace/README.md)
and the existing x31 catalog. The direct-sampling step runs two workers.
Reuse the original source file if it exists.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
s=scripts/lean/n4lo_x40/six/m6
r=results/lean/n4lo_x40/six/m6/binary
w=$(mktemp -d)
src=local/cache/n4lo_x40/m6/source.json
if [ ! -f "$src" ]; then
    src="$w/source.json"
    "$py" -B "$s/source.py" local/cache/n4lo_x40/trace/exact "$src" > "$w/list"
fi
for step in reduce three sum sample; do
    "$py" -Bu "$s/binary/$step.py" "$src" "$w"
done
cmp "$w/binary.json" "$r/binary.json"
~~~
