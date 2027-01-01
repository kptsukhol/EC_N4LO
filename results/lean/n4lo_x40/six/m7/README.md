# Seven distinct masses with a binary outer split

Of the 928 seven-mass groups in the [signed trace](../trace/README.md),
204 have a repeated five-particle invariant. This is exactly the condition
for the unique common cluster to leave one spectator in the outermost decay.
All 37 groups with \(s_{23456}^2\) vanish. The remaining 167 have
\(s_{12345}^2\) and a nonzero numerator. They define the subset here.
Of the 569 nonzero groups outside this sum, separate calculations
integrate the [19 three-branch groups](../m6/outer/README.md) and
[seven four-branch groups](../m6/four/README.md).
For the [509 five-branch groups](five/README.md) the constant subtraction
has been integrated separately.

The finite term in the [bare longitudinal convention](../gluon/README.md) is
\[
\begin{aligned}
 [B_4^{6,\mathrm{binary}(7)}]_{C_F^4,\epsilon^0}
 ={}&-\frac{18380101}{12}-\frac{314177\pi^4}{540}-\frac{467036\zeta_5}{15}
 -\frac{148\pi^6}{9}-\frac{6412\pi^2\zeta_3}{9}\\
 &+3392\zeta_3^2+\frac{1769575\zeta_3}{9}+\frac{3067675\pi^2}{36}.
\end{aligned}
\]
The [Laurent series](binary.json) starts at \(-16/(3\epsilon^5)\).

## Reduction

For every nonzero group the exact signed polynomial is divisible by
\(s_{16}\). Its quotient is homogeneous of degree five and has no
dependence on leg 6. Put \(P=p_1+\cdots+p_5\), \(t=P^2\),
\(z=P\cdot p_1/(q\cdot p_1)\), \(q^2=1\). Then \(s_{16}/x_1=1-z\).
The six remaining inner denominators and the common \(t^2\) give the
overall scaling \(t^{-3}\) after the numerator. The
[outer moment](../near/README.md) is therefore
\[
 \left\langle t^{-3}(1-z)\right\rangle
 =\frac{(4h)_{-3}}{(6h)_{-3}}\frac{h}{5h-3},
 \qquad h=1-\epsilon .
\]
The five-body average is inclusive. After cancellation and relabeling,
4,370 terms in 177 sectors enter the [tangent reduction](../../../n4lo_x31/tangent/README.md).
The [result](binary.json) stores the input hash, the zero-based indices
among all 928 sorted keys, the coefficients of the normalized
[inclusive masters](../../../n4lo_x31/catalog/README.md) including the outer
moment, and the expansion orders required by those coefficients.
Only the Laurent series also includes \(V_6/(d-2)\).

## Checks

The [normalization check](../../../../../scripts/lean/n4lo_x40/six/m7/normalization.py)
first applies the five-particle convention to the same 31 masters, then
multiplies the expanded result by the ratio of volumes times the outer
moment,
\[
 \frac{h}{5h-3}\frac{e^{\gamma_E\epsilon}\Gamma(h)\Gamma(4h-3)}
 {\Gamma(6h-3)}.
\]
All Laurent terms agree exactly through the finite part.

The [sampling test](sample.json) uses 131,072 unweighted events per
multiplicity at \(d=12\), before the common factor \(V_6/(d-2)\).
The original six-particle numerator gives \(-897793\pm12552\).
Direct evaluation on independent five-particle events after removing
the spectator gives \(-878230\pm9675\), within 1.16 standard errors.
A further comparison to the permutation-averaged integrands of the
31 master integrals has a standard error of \(455068\). The large
cancellations in that basis limit the precision of this last check.

## Replay

Run from the checkout root with the existing x31 catalog and trace shards.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
s=scripts/lean/n4lo_x40/six/m7
r=results/lean/n4lo_x40/six/m7
w=$(mktemp -d)
"$py" -B "$s/source.py" local/cache/n4lo_x40/trace/exact "$w"
"$py" -Bu "$s/binary.py" "$w"
cmp "$w/binary.json" "$r/binary.json"
"$py" -B "$s/normalization.py" "$w"
"$py" -B "$s/sample.py" "$w"
~~~
