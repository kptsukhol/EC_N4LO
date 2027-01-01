# Four-branch decays with a singleton tag

The [conditional averages](central.json) cover all 78 nonzero groups with
six distinct masses and four children at the outer decay. They include
the two squared denominators and the tag rescaling \(1/X\) for a composite
tagged child. The [direct check](sample.json) compares every projection
with the signed trace on 98,304 common \(d=12\) events. The largest
difference is 3.23 estimated standard errors. The [seven-mass projection](../../m7/four/README.md)
uses the same convention for cluster labels and dot products.

The [integrated table](integrated.json) gives the following disjoint bare
contributions, including \(V_6/(d-2)\). Each B4 array runs from
\(\epsilon^{-3}\) through \(\epsilon^0\).

| Distinct masses | Groups | \(\epsilon^{-3}\) | \(\epsilon^{-2}\) | \(\epsilon^{-1}\) | Finite |
|---|---:|---:|---:|---:|---:|
| Six | 10 | −0.66666667 | −9.71687811 | −36.3693957 | 524.86004 |
| Seven | 7 | 1.33333333 | 22.7670895 | 158.122774 | 136.03131 |

For all 19 seven-mass groups with a singleton tag and a common triple,
replacing the two distinct pairs inside that triple by the square of its
first pair gives a six-mass group. The ratio of the full projected
integrands is exactly \(-4/(d-2)\), verified symbolically in every case.
Seven of these partners have been integrated. Their Laurent coefficients
are \(-2\) times the running sums of the corresponding six-mass series.
The other 12 identities remain available for future integrations.

## Light-cone measure

Let \(q=p_1+A+B+C\), \(r=2q\cdot p_1\), \(t_i=2p_1\cdot i/r\),
\(u_i=i^2/t_i\). A child with \(n_i\) particles has
\(a_i=n_i-1\). The \(t_i\) have the Dirichlet distribution with shapes
\(n_i h\), \(h=1-\epsilon\). Write \(\xi_i\) for transverse momentum
divided by \(t_i\), with \(\sum t_i\xi_i=0\). Then
\[
 2i\cdot j=t_i u_j+t_j u_i+t_i t_j|\xi_i-\xi_j|^2,\qquad
 1=r+\sum_i u_i+\sum_i t_i|\xi_i|^2 .
\]
For fixed \(t_i\) the last constraint gives Dirichlet shapes
\(2h,a_i h,h,h\) for \(r\), the nonzero \(u_i\) and the two orthogonal
transverse squared lengths. The power \(t_i^{n_i h-1}\) follows from
the longitudinal measure, the mass density and the transverse Jacobian.
For an integrand homogeneous of degree \(-3\) in squared momenta one
can replace this constraint by independent unit-rate gamma distributions,
then multiply the result by \(\Gamma(6h)/\Gamma(6h-3)\).
This makes the transverse variables Gaussian.

## Two coupled directions

[gaussian.py](../../../../../../scripts/lean/n4lo_x40/six/m6/four/gaussian.py)
uses \(A=2\), \(B,C\) equal to \(3,456\) or \(456,3\) or \(34,56\)
for the pairs of indices \((98,100),(99,101),(126,127)\).
Set \(x=t_A,\ y=t_B,\ z=t_C,\ P=x+y,\ Q=x+z\). The two relevant
transverse vectors are
\[
 K=\sqrt{xy/P}(\xi_A-\xi_B),\qquad
 L=\sqrt{xz/Q}(\xi_A-\xi_C).
\]
Their component variances are \(1/2\) and their correlation is
\(\rho=\sqrt{yz/(PQ)}\). The four simple mass denominators are
\(rx,\ P(r+u_B+K^2),\ Q(r+u_C+L^2)\), and either
\(y(r+u_B)\) or \(P(u_B+K^2)\). In the latter case the two factors
involving \(K^2\) are separated by partial fractions in \(r\).

The code verifies the original projected polynomial before integrating.
Its mixed contraction
\(r[x(2B\cdot C)-y(2A\cdot C)-z(2A\cdot B)]\)
equals \(-2r\sqrt{yzPQ}\,K\cdot L\). Schwinger parameters \(a,b\)
on the two transverse lengths give
\[
 D=(1+a)(1+b)-\rho^2 ab,\qquad
 \langle e^{-aK^2-bL^2}(1,K\cdot L,L^2)\rangle
 =D^{-h}\left(1,\frac{h\rho}{D},\frac{h[1+(1-\rho^2)a]}{D}\right).
\]
For group 107 cancel \(s_{23}\) first, set \(A=3,B=2,C=456\), and
use the last two moments. The remaining simple masses are
\(ry,\ P(r+K^2),\ Q(u_C+L^2)\).

The substitution \(a=(1-w)v/w,\ b=(1-w)(1-v)/w\) isolates
\(wD=1+x(1-w)^2v(1-v)/(PQw)\). This is the only factor coupling
the two grids after separating numerator polynomials. The mass factors
\((t_i u_i)^{-a_i}\) shift the nontrivial gamma shapes to
\(-a_i\epsilon\). The remaining simple endpoint is integrated with
\[
 \epsilon\int_0^1 x^{-1-\epsilon}f(x)\,dx
 =-f(0)+\epsilon\int_0^1 x^{-1-\epsilon}(f(x)-f(0))\,dx .
\]
At \(x=0,\epsilon=0\) the first six groups have a common fraction
integral \(-2\). The remaining integrals of \(w(1-w)\) and
\(w(1-w)[1/w-1]\) are \(1/6\) and \(1/3\). With the sign of the
endpoint and the regular prefactors \(1,1,2\) for the three choices of
\(B,C\), the triple poles sum to 4. Group 107 has zero triple pole.

The 88, 116 and 136 point grids use mapping powers 5, 4 and 5.
The [direct test](direct.json) samples the two transverse lengths and
their angle explicitly, bypassing the Gaussian contraction and endpoint
expansion. Each of the seven integrals uses 8,388,608 antithetic samples
at each of \(\epsilon=-0.3,-0.5\). All 14 differences are below 0.85
estimated standard errors. The two methods share the conditional numerators.

## One transverse direction

For [105, 180 and 144](single.json) take \((A,B,C)\) to be
\((2,3,456),(23,4,56),(345,6,2)\) respectively. Put \(a=n_A-1\),
\(b=2-a\), \(t=t_A+t_B\), \(x=t_A/t\), \(u=u_A\), \(w=u_C\).
Use \(Z\) for the squared Jacobi length of \(AB\) and \(Y\) for the
other squared length. The relative cosine drops out by linearity.
With \(H=u+(1-x)Z\), division by all denominators gives
\[
 \frac{K_0\,r[(1-t)H(r+H)+x(1-x)YZ]}
 {(tx)^{a+1}(1-t)^b u^a w^b(r+u)(r+w)(u+Z)(r+u+Z)} .
\]
Here \(K_0/(d-2)^3=4\) for \(a=1\) and \(16(d-3)/(d-4)\) otherwise.
The [code](../../../../../../scripts/lean/n4lo_x40/six/m6/four/single.py)
checks the polynomial identity and shifts the independent beta weights
of \(t,x\) and the Dirichlet weights of \(u,w\). At fixed
\(s=r/(r+u+Z)\) the only remaining conditional integrals have the form
\(\langle (1-l)^j s/[s+(1-s)l]\rangle\) over a beta variable \(l\),
either \(u/(u+Z)\) or \(w/(r+u+Z+w)\). Subtracting the value at zero
keeps the integral regular across \(\epsilon=0\).
The Taylor coefficients after multiplying by \(\epsilon^3\) come from
Cauchy integration on circles of radii 0.027 and 0.04 with 24 and 32
points, using 132 and 180 quadrature nodes. The largest finite difference
is below \(1.1\,10^{-7}\). A [separate integration](check_single.json) of
the three unsimplified root integrands at \(\epsilon=-0.75\) gives the
same averages within 1.03 estimated standard errors on 983,040 antithetic
pairs per group. All convergence comparisons here are estimates.

## Replay

Use the existing signed trace and the seven-mass conditional table.
The checks read the stored conditional and direct data after reproduction.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
s=scripts/lean/n4lo_x40/six/m6/four
r=results/lean/n4lo_x40/six/m6/four
w=$(mktemp -d)
mkdir "$w/four"
"$py" -B "$s/../source.py" local/cache/n4lo_x40/trace/exact "$w/source.json" > "$w/list"
"$py" -B "$s/project.py" "$w/four"
cmp "$w/four/central.json" "$r/central.json"
"$py" -B "$s/check.py" "$w/four" "$w/sample.json"
"$py" -B "$s/single.py" "$w/single.json"
"$py" -B "$s/check_single.py" > "$w/check_single.json"
cmp "$w/check_single.json" "$r/check_single.json"
"$py" -B "$s/direct.py" > "$w/direct.json"
cmp "$w/direct.json" "$r/direct.json"
for ep in -4 -0.3 -0.5; do
    "$py" -B "$s/gaussian.py" 62 4 "$ep" > "$w/seven$ep.json"
done
for pair in "88 5" "116 4" "136 5"; do
    set -- $pair
    "$py" -B "$s/gaussian.py" "$1" "$2" > "$w/seven$1.json"
done
"$py" -B "$s/collect.py" "$w"
~~~
