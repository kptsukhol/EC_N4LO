# Integrated three-branch contributions

The [six-mass table](integrated.json) and [seven-mass table](../../m7/outer/integrated.json)
contain all 34 nonzero groups of this type, including \(V_6/(d-2)\). The
inputs are the [15 conditional polynomials](../ternary/README.md) and
[19 four-body averages](../../m7/ternary/README.md). These are
gauge-dependent terms in the bare six-particle cut.

| Distinct masses | Groups | \(\epsilon^{-4}\) | \(\epsilon^{-3}\) | \(\epsilon^{-2}\) | \(\epsilon^{-1}\) | Finite |
|---|---:|---:|---:|---:|---:|---:|
| Six | 15 | 0 | 3.48860697 | 38.0826860 | −45.45174 | −4413.53356 |
| Seven | 19 | 15.19661694 | 370.507963 | 4759.32137 | 43381.00185 | 318808.44724 |

## Tag in the common leg

For \(q=A+p_1+C\) the \(2+1+3\) case reduces to the
[common-leg integral](../../near/README.md) times \(-4/(d-2)\).
In the \(1+1+4\) case write \(r=x_1,\ t=s_{12}/r,\ v=C^2/(1-t)\),
\(z=1-r-v\). The normalized measure is a product of
\(\mathrm{Beta}(h,4h)\) on \(t\) and
\(\mathrm{Dirichlet}(2h,3h,h)\) on \((r,v,z)\), with \(h=1-\epsilon\).
After canceling \(s_{12}\) against the projected numerator the root kernel is
\[
 \frac{C^2s_{12}-2p_1\cdot C\, 2p_2\cdot C}{(C^2)^3x_1 s_{13456}}
 =-\frac{z}{(1-t)^3 v^3(v+r)}.
\]
Its average is
\[
 -\frac{(4h)_{-3}}{(5h)_{-3}}\,
 \frac{(3h)_{-3}h}{(6h)_{-2}}\,
 \frac{(5h-3)_{-1}}{(6h-2)_{-1}} .
\]
Multiplication by the inner master coefficients precedes the Laurent
expansion, so the depth includes the simple pole of this average.

## Tag in a daughter

For six distinct masses we divide the full conditional polynomial by
the [matching crossing](../../cross/README.md) and check exact independence
of all momenta. Every ratio is regular at four dimensions. The coefficient
of master 7 in this ratio starts at order \(\epsilon^3\) or higher.

For seven masses all 14 daughter-tag cases have the same \(n=1\) crossing.
The unit coefficient here multiplies the polynomial with coefficient
\(-4\) on \(axy\), including its \(a^{-3}\) denominator. After the angular
projection this integral has a simple pole. The lowest inner power is
\(-3\) for nine groups. The code evaluates the unit kernel from
\(\epsilon^{-1}\) through \(\epsilon^3\) and the inner averages through
\(\epsilon^1\). Convolution reproduces the earlier six-particle crossing
through the finite term. The three grids use 122, 152 and 168 nodes with
mapping powers 5, 4 and 5. The finite sums differ by at most 0.00033.
This measures quadrature stability. All 34 integrated averages at \(d=12\)
were also checked against the original unweighted six-body samples, using
the independently sampled inner masters.

## Replay

Run after the two conditional tables and the five-mass crossing calculation.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
s=scripts/lean/n4lo_x40/six/m6/outer
w=$(mktemp -d)
mkdir "$w/m6" "$w/m7"
"$py" -B "$s/integrate.py" "$w/m6"
"$py" -B "$s/seven.py" "$w/m7"
~~~
