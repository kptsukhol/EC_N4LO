# Integration of the six remaining crossings

[The numerical calculation](summary.json) completes the [54 groups
with five distinct masses](../near/README.md). Eight vanish. Forty are
known analytically, including the common-leg tag. The six entries here
supply the remaining contribution to the bare \(C_F^4\) longitudinal rate,
with the normalization of the [six-particle source](../gluon/README.md).

| Groups | \(\epsilon^{-3}\) | \(\epsilon^{-2}\) | \(\epsilon^{-1}\) | Finite |
|---|---:|---:|---:|---:|
| Six crossings | −2.87679105 | −50.791543 | −447.87227 | −2655.88855 |
| All five-mass groups | −8.87679105 | −192.458209 | −2137.75536 | −16434.76700 |
| Including the [four-mass diagonals](../diagonal/README.md) | −10.21012438 | −212.458209 | −2281.31431 | −17084.58477 |

Each row includes the one above it. Only the last row includes the
diagonal contribution. No other source groups or virtual cuts enter.
The numbers are estimates of gauge-dependent partial sums.

## Reduction to a common integral

Use the [conditional numerators](../near/central.json) for
\(q=A+B+C\) with \(5-n,1,n\) daughters and the null direction
\(N=p_1/X_A\) in \(A\). Put \(h=1-\epsilon,\ p=4-n\),
\(a=A^2=uv,\ r=(B+C)^2=(1-u)(1-v)\), \(0<v<u<1\).
The two-body measure and daughter volumes give
\[
 C_n\, a^{ph-1} r^{nh-1}(u-v)^{2h}\,du\,dv,\qquad
 C_n=\frac{\Gamma(5h)\Gamma(6h)\Gamma(h)}
 {\Gamma(ph)\Gamma(nh)\Gamma((p+1)h)\Gamma((n+1)h)\Gamma(2h)}.
\]
The factor \(u-v\) in the Jacobian multiplies the square root of the
Källén function to power \(d-3\). The ordered two-variable Selberg
integral normalizes the density.

Let \(k=1-C^2/r\). For \(n>1\) its distribution is
\(\mathrm{Beta}(2h,(n-1)h)\), while \(k=1\) for \(n=1\).
Use independent \(t,J\sim\mathrm{Beta}(h,h)\) for the emission of B
in the recoil rest frame and for the tag direction in the A rest frame.
Then
\[
 b=2A\cdot B=k[v(1-u)+(u-v)t],\qquad
 \ell=2q\cdot N=v+(u-v)J .
\]
Write \(x=2N\cdot B\), \(2N\cdot C=\ell-a-x\). Projecting B along
the direction of q in the A rest frame and averaging the transverse
sphere gives
\[
 E=\frac{(u+v)b-2a(b+kr)}{u-v},\quad
 \bar x=b/2+(J-1/2)E,\quad
 \mathrm{Var}(x)=\frac{J(1-J)(b^2-E^2)}{d-2}.
\]
All six expressions have degree at most two in \(x\).

The [code](../../../../../scripts/lean/n4lo_x40/six/cross/roots.py) extracts
the rational prefactor \(c_i(d)\) by writing each conditional numerator
as \(c_i(d)P/[a^p(C^2)^{n-1}]\). It fixes the coefficient of
\(ax(2N\cdot C)\) in \(P\) to \(-4\) and checks that the polynomial
is common, setting \(C^2=0\) for \(n=1\). The projected polynomial
is \(aF(u,v,k,t,J,d)\), where \(F\) is quadratic in each angle variable
and linear in \(d\). The remaining denominator is \(\ell(a+b)r\).

## Endpoint integrals

Set \(v=uw,\ D_s=w+(1-w)s,\ T=kD_t+(1-k)uw\). Omitting the constants
\(c_i C_n\), the inverse beta normalizations and \(V_6/(d-2)\),
the integral over the unit cube has integrand

\[
 \frac{u^{1-2(p+1)\epsilon}w^{-p\epsilon}
 (1-w)^{2-2\epsilon} k^{1-2\epsilon}
 [t(1-t)J(1-J)]^{-\epsilon} F}
 {(1-uw)^{1+n\epsilon}D_J T}
 (1-u)^{-1-n\epsilon}(1-k)^{-1-(n-1)\epsilon}.
\]

For \(n=1\) omit the final k factor and its integration and use \(k=1\).
For either singular endpoint use
\[
 \int_0^1(1-s)^{-1-\lambda\epsilon}f(s)\,ds
 =-\frac{f(1)}{\lambda\epsilon}
 +\int_0^1(1-s)^{-1-\lambda\epsilon}[f(s)-f(1)]\,ds .
\]
The subtractions commute. At \(w=0\) the two angle integrals give at
most logarithms since \(T\ge k D_t\). Near \(u=k=1\) derivatives
of \(T\) relative to \(T\) stay bounded. Differentiating the recoil
denominator costs at most one extra power of \(1/(1-w)\), absorbed by
the explicit \( (1-w)^2\). All required logarithmic moments converge.
After extracting an overall triple pole, the code multiplies Taylor
series through order three before taking the finite term.

At \(u=k=1\), \(F=4J(1-J)(1-w)^2(1-t)\). The common leading integral
is
\[
 I=4\int_0^1 ds\,s^3
 \int_0^1\frac{x\,dx}{1-sx}
 \int_0^1\frac{y(1-y)\,dy}{1-sy}
 =8\zeta_3-9 .
\]
For instance after the inner integrations one obtains
\(1-4\int_0^1(1-s)[-\log(1-s)-s]^2/s^2\,ds\).
The \(n=1,2,3\) prefactors of \(I/\epsilon^3\) including phase volume
are \(-2,-2,-2/3\). The grid result agrees with
\(-14(8\zeta_3-9)/3\) to \(7\times10^{-12}\).

## Accuracy and replay

The three Gauss–Legendre grids use 104, 116 and 122 nodes per dimension,
with the cumulative beta map of equal shapes 5, 4 and 5 respectively.
The finite terms differ from the 122-node result by \(2.4\times10^{-6}\)
and \(1.3\times10^{-5}\). This measures convergence, with no rigorous
bound on the quadrature error. The [second evaluation](../../../../../scripts/lean/n4lo_x40/six/cross/check.py)
avoids subtractions using Jacobi rules at \(\epsilon=-j/300\),
\(1\le j\le20\). Degree 9 and 10 fits of the sum times \(\epsilon^3\)
recover the finite term within 0.08. This weaker check shares the angular
projection. At \(d=12\) the six direct quadratures also agree within
0.5 percent with the [unweighted events](../near/central_sample.json).
No JTJ coefficient or pole prediction was used to determine an integral.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
s=scripts/lean/n4lo_x40/six/cross
w=$(mktemp -d)
for pair in "104 5" "116 4" "122 5"; do
    set -- $pair
    "$py" -B "$s/roots.py" "$1" "$2" > "$w/grid$1.json"
done
"$py" -B "$s/check.py" "$w"
~~~
