# Projected form-factor masters

The [vertex maps](vertex.json.gz) use the conventions in the
[three-loop source](README.md). The remaining three-loop form factors have
eight or nine distinct denominator lines. For each family the Kira seeds
use \(r=9\), \(d_{\rm dots}=1\) and the actual largest numerator rank
on the union of T and W. Kira's coefficient functions retain the full
space-time dimension d. Repeated contractions in the quantum amplitudes
have already been included in the signed targets.

The [eight-line batch](eight.json) covers 16 topologies and 3,986
distinct family-index targets. Six additional dotted integrals occurred
on right-hand sides after the multi-family export. The collector compares
integrals with the exported left-hand sides and each final master list,
then runs separate Kira reductions for such residuals in their original
families. In each sector it increases both the largest positive index
sum and the largest numerator degree by one. The resulting 12 master
maps use these rows and maximal stripped orders.

| Row | 1 | 2 | 4 | 5 | 6 | 8 | 9 | 10 | 12 | 15 | 19 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Power of ε | 5 | 3 | 5 | 6 | 5 | 3 | 5 | 4 | 4 | 2 | 1 |

The [nine-line checkpoint](nine.json) includes the first six completed
families from a read-only SQLite snapshot. The other 21 families are
listed explicitly under `missing`. The
[combined subtotal](end_current.json) includes each earlier group once.

## Matching the two-particle tables

Use rows 1 through 22 of Magerya and Fekésházy,
[Appendix A](https://arxiv.org/pdf/2503.19837),
[Zenodo 15079434](https://doi.org/10.5281/zenodo.15079434).
These rows have two cuts, with the virtual three-loop scale set to one.
At fixed \(R^2=1\) their normalized two-particle phase space integrates
a constant, so it leaves just the desired form factor divided by the cube
of the timelike bubble. The matching maps send each of
\((l_1,l_2,l_3,l_4,q)\) to a row in the basis
\((p_1,p_3,k,l,m)\). The two oriented cuts map to the first two basis
vectors in either order. The absolute determinant is one. The replay
requires equality of the complete denominator list up to signs and order,
with each propagator at power one. Any master failing these checks remains
a literal unknown.

With \(a=1-\epsilon\), \(b=1-4\epsilon\), and \(G_0\) as in the source
README, each row with projected coefficients \((A,B)\) is multiplied by

\[
 4 e^{4\gamma_E\epsilon}\cos(3\pi\epsilon)
 \frac{\Gamma(a)\Gamma(b)}{\Gamma(2a+b)}
 \left(\frac{G_0}{\epsilon}\right)^3
 \left[\frac{2a}{a+b} A + \frac{2}{a+b-1} B\right].
\]

The charge-reversed word is included in the factor 4. Take the valuation
of the complete rational bracket divided by \(\epsilon^3\) before reading
off the required depth of each stripped row.

## Independent check with ABGCCBAJ

A [separate reduction](ABGCCBAJ.json) of the 185 targets has two masters
\(M_4,M_6\). Strip the common phase but retain the bubble normalization
in the integrals themselves. For \(M_4\) the four lines are \(k,l,m\)
and \(R+k+l+m\). Repeated bubble integration gives

\[
 M_4=\frac{\Gamma(1-\epsilon)^4\Gamma(3\epsilon-2)}{\Gamma(4-4\epsilon)}.
\]

For \(M_6\) the other lines are \(p_1+k+l\) and \(R+k\).
Integrate the m bubble and then the l triangle. Its two external
invariants are \((k+p_1)^2\) and \((k+R)^2\), and the third one
vanishes. Their convex combination with weights \(t,1-t\) equals
\((k+R-tp_3)^2\). The remaining k triangle also has a null leg.
The two simplex integrations leave

\[
 \int_0^1 (1-t)^{\epsilon-1} dt
 \int_0^1 s^{2\epsilon-1}(1-st)^{-3\epsilon} ds
 =\frac{{}_3 F_2(3\epsilon,1,2\epsilon;1+\epsilon,1+2\epsilon;1)}
 {2\epsilon^2}.
\]

This is multiplied by

\[
 \frac{\Gamma(1-\epsilon)^4\Gamma(3\epsilon)\Gamma(1-2\epsilon)
 \Gamma(1-3\epsilon)}
 {\Gamma(2-2\epsilon)\Gamma(2-3\epsilon)\Gamma(2-4\epsilon)}.
\]

The nth summand of the hypergeometric series for \(n\ge1\) is
\(6\epsilon^2 n^{-2}[1+\epsilon(2H_{n-1}-3/n)+O(\epsilon^2)]\).
Using \(\zeta(2,1)=\zeta(3)\) gives
\(1+6\zeta_2\epsilon^2-6\zeta_3\epsilon^3+O(\epsilon^4)\).
After multiplication by \((\epsilon/G_0)^3\), \(M_4,M_6\)
match rows 5 and 10 through ε⁵ and ε³ respectively. The resulting
finite term of ABGCCBAJ plus its reversed partner is
\(7064\zeta_2/3+240\zeta_3-15455/2\).
Count this pair only once when using a larger batch.

## Ward check for the ABBCCA insertions

Insert G into the open line ABBCCAJ. Contracting it with the emitted
momentum gives the difference of the adjacent inverse fermion
propagators. The terms telescope when G moves along the line. The
external on-shell self energy is scaleless, so the six remaining
insertions must sum to zero in the gluon-tag projection.

The two Kira reductions ABBCGCAJ and ABGBCCAJ can be checked with four
gamma-function integrals. Write \(P_{ij}\) for the gluon projection of
the triangle in the [source conventions](README.md) with the dressing
coefficient \(c_i c_j\) removed. The words ABBCCGAJ, ABBGCCAJ and
AGBBCCAJ use \(c_1^2 P_{20}, c_1^2 P_{11}, c_1^2 P_{02}\).
The remaining GABBCCAJ contains a vector bubble with indices
\((1,1+2\epsilon)\). Its scalar integral coincides with \(M_{10}\)
at \(i=0,j=2\). Integrating the shifted vector numerator gives
\((2-d)(1-3\epsilon)/(2-4\epsilon)\), while the corresponding triangle
factor is \((d-2)(1-\epsilon)/(2-4\epsilon)\). The bubble therefore
contributes \(-c_1^2(1-3\epsilon)P_{02}/(1-\epsilon)\).
The independent sum vanishes at every order through ε⁰. The full
vertex check in the same script uses all the projected words once
their reductions are available.

## Replay

Use the same paths as in the source README, Kira 3.1, Fermat, Wolfram
15, and the verified Zenodo inputs in the
[tagged moment replay](../../n4lo_x31/tagged/README.md).
Use a dedicated scratch parent directory. The runner checks the size of
that directory throughout reduction.

```sh
export FERMATPATH=$HOME/programs/fermat/ferl64/fer64
python3 -B "$d/ibp.py" "$w/pilot" ABGCCBAJ 0
VVDIR="$w/pilot" WolframKernel -noprompt -script "$d/collect.wls"
cmp "$w/pilot/reduced.json" "$r/ABGCCBAJ.json"
python3 -B "$d/evaluate.py"
python3 -B "$d/combine.py" "$r/eight.json" "$r/nine.json" | cmp - "$r/end_current.json"
python3 -B "$d/batches.py" "$w/eight" 8 2 3
bash "$d/finish.sh" "$w/eight"
cmp "$w/eight/integrated.json" "$r/eight.json"
cmp "$w/eight/subtotal.json" "$r/eight_subtotal.json"
python3 -B "$d/batches.py" "$w/nine" 9 2 3 4
bash "$d/finish.sh" "$w/nine"
python3 -B "$d/combine.py" "$w/eight/integrated.json" "$w/nine/integrated.json"
```

For intermediate results, give the snapshot collector its own scratch
parent on the same filesystem. It performs a read-only SQLite backup
and requests the already completed topologies. A family is counted
only after checking the exported reductions, literal master maps and
the Laurent sums. Its auxiliary reductions are copied into a separate
collection directory under the live run, keyed by the graph digest and
signed index list. Kira keeps its original database throughout.
The following can run alongside the nine-line reduction.

```sh
snap=$(mktemp -d)
python3 -B "$d/checkpoints.py" "$w/nine" "$snap/export" "$r/eight.json" 5 10 14 18 22 25
```
