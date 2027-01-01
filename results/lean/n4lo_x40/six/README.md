# Six-particle cut of the bare longitudinal rate at \(C_F^4\)

The [signed trace](trace/README.md) contains 3,115 nonzero groups. The
[partial sum](partial.json) includes 374 of them, integrated through the
finite term in the [bare longitudinal normalization](gluon/README.md).
\[
 \begin{aligned}
 [B_4^{6,\mathrm{partial}}]_{C_F^4}
 &\simeq -\frac{16}{3\epsilon^5}
 -\frac{108.80338306}{\epsilon^4}
 -\frac{1128.241730}{\epsilon^3}
 -\frac{7730.629025}{\epsilon^2}\\
 &\qquad -\frac{36669.76828}{\epsilon}-95736.283+O(\epsilon).
 \end{aligned}
\]
This subset is gauge dependent. Pole cancellation and a comparison with
JTJ require the other cut contributions and physical rate normalization.
The decimals are quadrature estimates. No observable was used to fix a
coefficient or determine a master.

| Distinct masses besides the tag | Raw groups | Zero | Nonzero integrated | Nonzero open |
|---|---:|---:|---:|---:|
| 4 | 11 | 1 | 10 | 0 |
| 5 | 54 | 8 | 46 | 0 |
| 6 | 237 | 44 | 125 | 68 |
| 7 | 928 | 192 | 193 | 543 |
| 8 | 2,726 | 596 | 0 | 2,130 |
| Total | 3,956 | 841 | 374 | 2,741 |

* The [diagonals](diagonal/README.md), [analytic five-mass terms](near/README.md)
  and [six crossings](cross/README.md) exhaust the first two rows.
* Binary outer decays give [100 six-mass groups](m6/binary/README.md)
  and [167 seven-mass groups](m7/README.md) analytically by inclusive
  five-body IBP and spectator integration.
* The [three-branch integrations](m6/outer/README.md) exhaust the next
  15 and 19 groups, respectively.
* The [four-branch calculation](m6/four/README.md) integrates 10 and 7
  groups, respectively. All remaining 68 six-mass groups and 34 of the
  seven-mass groups already have conditional polynomials. Twelve of the
  latter can be obtained by multiplying their six-mass partners by
  \(-4/(d-2)\) before expansion.
* For the other [509 seven-mass groups](m7/five/README.md) the pair
  averages and exact cancellation of one power of the repeated pair mass
  give a common subtraction. Its [constant boundary term](m7/five/term.json)
  is known through the finite order. It is excluded from the subtotal
  because the mass-dependent remainder remains open.

[Assembly](../../../../scripts/lean/n4lo_x40/six/partial.py) validates the
four original trace hashes and the group identities, excludes vanishing
traces and checks disjointness. Counts do not measure the remaining CPU
time. Run from the checkout root after the block calculations.

~~~bash
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
"$py" -B scripts/lean/n4lo_x40/six/partial.py local/cache/n4lo_x40/trace/exact
~~~

## Highest sectors and numerical comparison

The [maximal projections](maximal.json) cover all 2,130 nonzero groups
with nine distinct denominators including the tag. In 112 cases the
mass forms obey a linear dependence. Among the 2,018 independent groups,
688 have zero numerator modulo the denominator ideal. Those groups still
feed lower sectors. The other 1,330 give 81,121 monomials before tangent
IBP. The [projector](../../../../scripts/lean/n4lo_x40/six/maximal.py)
tests the inverse coordinate map and saves the five remaining scalar
products in order, with \(q^2=1\). For a dependent group the entry records
one exact linear relation. The projection table alone cannot reconstruct
the terms that cancel propagators. Keep the four signed source files.

After the [trace replay](trace/README.md), with the full output directory
in the shell variable trace, the following command writes a new table.

~~~bash
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
"$py" -B scripts/lean/n4lo_x40/six/maximal.py "$trace" "$(mktemp -d)/maximal.json.gz"
~~~

One eight-mass group has undergone a complete transfer out of its highest
sector. Of its 392 lower supports we evaluated two disjoint sets.

* The [five-loop Kira calculation](five_loop/README.md) reduces all
  45 terms with only triple masses and a possible tag to 13 basis
  entries. Their integrals agree with the [direct numerical sum](finite/README.md)
  \(15.571806\pm0.000011\) in the bare normalization. The uncertainty
  is estimated from independent scrambles. These terms cover nine supports.
* The remaining example below evaluates seven terms on one more support.
  These ten supports together leave the group incomplete. Neither example
  enters the partial sum above.

## Square of pair denominators

The seven terms with denominator \(x_1 s_{23}s_{24}s_{35}s_{45}\)
have been integrated together.
In the [Born normalization](gluon/README.md) their contribution is

\[
\begin{aligned}
&\frac{28}{3\epsilon^4}+\frac{532}{3\epsilon^3}
 +\frac{6026/3-364\pi^2/9}{\epsilon^2}
 +\frac{17833-6916\pi^2/9-9016\zeta_3/9}{\epsilon}\\
&\quad+\frac{828335}{6}-\frac{78338}{9}\pi^2
 -\frac{170728}{9}\zeta_3+\frac{1078}{27}\pi^4+O(\epsilon).
\end{aligned}
\]

The finite term is \(33234.99920478320227\ldots\).
The [numerical check](square.json) uses [AMFlow data](square.wl) and the
same [generic-d Kira reduction](square.m). The absolute difference in the
finite term is \(4.9\times 10^{-18}\). This split is gauge and reduction
dependent. Other reductions can feed this denominator set. The full six-body
cut, virtual cuts and the physical coefficient remain open in this calculation.

## Source and six-cut IBP

The [inventory](exchange/inventory.json) contains 3,956 distinct groups before
numerator cancellations. For the pilot group, add the four [four-gluon](gluon/README.md)
products to the four signed [two-pair](exchange/README.md) products.
There is no three-pair product for this key. The denominator is
\(x_1s_{123}s_{124}s_{23}s_{24}s_{35}s_{356}s_{45}s_{456}\).
All signs, tags and relabelings are fixed before integration.

The [reduction](../../../../scripts/lean/n4lo_x40/six/reduce.py) changes all
15 pair invariants by an invertible linear map and checks the inverse before
setting \(q^2=1\). Of 11,532 signed polynomial terms, the new coordinates
give 43 terms retaining all nine denominators and 11,474 missing at least one.
They have maximal numerator rank six. We use tangent IBP directly on the
positive-energy cut, as in the [five-particle reduction](../../n4lo_x31/tangent/README.md).
Six dilations and 60 null rotations generate 248 logarithmic fields at grade
two. As a separate check, in coordinates \(y\) at fixed \(q^2\), the density
is proportional to \((\det G)^{(d-7)/2}\), with \(G_{ij}=2p_i\cdot p_j\).
For every field the [polynomial test](../../../../scripts/lean/n4lo_x40/six/gram.py)
verifies both coefficients in
\(2\,\mathrm{div}\,V+(d-7)V(\log\det G)\) against the cut IBP divergence.

The [exact transfer](top.json) uses 4,536 identities and 426 pivots.
The 43 terms have zero remainder in the highest sector. Their lower-sector
images plus the direct terms give 13,810 terms on 392 supports before
permutations. The replay took 58 seconds on one core and reproduced the
same compressed transfer as the first run. Its hash covers the uncompressed
JSON. Each term has indices \(\nu\) for \(\prod_i D_i^{-\nu_i}\) and an
integer polynomial divided by the common denominator. Both polynomials use
ascending powers of \(d\).

## Two spectator integrations

Set \(h=(d-2)/2=1-\epsilon\), \(x=x_1\), \(t=1-x\), \(r=P_{2345}^2/t\).
Successive massless two-body decays give independent
\(x\sim\mathrm{Beta}(2h,4h)\), \(r\sim\mathrm{Beta}(3h,2h)\).
For active legs \(2,3,4,5\) write \(y_{ij}=s_{ij}/(tr)\),
\(X_i=\sum_{j\ne i}y_{ij}\). Two rotations, first inside the four-body
cluster and then in the recoil against leg 1, replace \(s_{1i}/x\) by
\((1+r)X_i/4\) in linear moments.

Use unit-volume four-body averages with \(D=y_{23}y_{24}y_{35}y_{45}\),
\(b=y_{34}\) and \(a=y_{25}\). Let \(M,B,C,E,G\) be the averages of
\(1,b,b^2,y_{23}b,y_{23}\), respectively, divided by \(D\).
Then \(B+2G=M/2\) and \(F=\langle ab/D\rangle=B-C-4E\).
Kira imposes four cut propagators in the order \(2,3,4,5\).
The three-edge path gives separate checks of \(G,E\) by angular integration.
At \(d=5\) the convolution of opposite edges on \(S^3\) is
\(8(\pi-\theta)/\sin\theta\). Squaring and integrating with the
\(\sin^2\theta\) density gives \(M=2100\pi^2\) and \(C=700\pi^2-5250\)
after restoring energies and scale.

Define \(H_1=\langle t^{-3}\rangle\langle r^{-3}+r^{-2}\rangle/4\)
and \(H_2=\langle x^{-1}t^{-2}\rangle\langle r^{-2}\rangle\).
The [weights](square.json) multiply the following six-body averages.

| Numerator over \(x_1 s_{23}s_{24}s_{35}s_{45}\) | Average |
|---|---|
| \(s_{123}s_{25}\) or \(s_{124}s_{25}\) | \(H_1 B+H_2 E\) |
| \(s_{12}s_{25}\) or \(s_{15}s_{25}\) | \(H_1(2E+C)\) |
| \(s_{12}s_{34}\) | \(H_1(2E+F)\) |
| \(s_{25}s_{34}\) | \(H_2 F\) |
| \(s_{34}^2\) | \(H_2 C\) |

The sum has form \(A(d)M+B_0(d)\) with the rational functions saved
alongside the weights. Multiply once by \(V_6/(d-2)\) from the source.

## Independent angular calculation of the master

Integrate the total momentum against \(e^{-q^0}\). The four momenta become
independent with gamma-distributed energies of shape \(2h\) and directions
on \(S^{2h}\). Write \(s_{ij}=4E_i E_j z_{ij}\), with
\(z_{ij}=(1-\hat n_i\cdot\hat n_j)/2\). In the normalized angular measure,
the Funk–Hecke eigenvalue of \(1/z\) at degree \(\ell\) is
\((2h-1)\ell!/[(h-1)(2h-1)_\ell]\). With \(u=2h-1\), the multiplicity
is \((1+2\ell/u)(u)_\ell/\ell!\). The cycle is the trace of the fourth
power. The energy moments give \([\Gamma(2h-2)/\Gamma(2h)]^4\).
Restoring fixed \(q^2\) uses the ratio of Laplace transforms of
\((q^2)^{3h-1}\) and \((q^2)^{3h-5}\). Thus, initially for \(\Re h>4/3\),

\[
 M=\frac{\prod_{j=1}^4(3h-j)(4h-j)}{16(h-1)^8}S(u),\qquad
 S(u)=\sum_{\ell\ge0}(1+2\ell/u)\left[\frac{\ell!}{(u)_\ell}\right]^3 .
\]

Write \(T_j(u)=\sum_{\ell\ge0}\ell^j[\ell!/(u)_\ell]^3\). Shifting the
index by one gives, for \(k=0,1,2\),

\[
\sum_{\ell\ge0}[\ell^k(\ell+u)^3-(\ell+1)^{k+3}]
 \left[\frac{\ell!}{(u+1)_\ell}\right]^3=u^3\delta_{k0}.
\]
Eliminating \(T_2,T_3,T_4\) at \(u+1\) gives the continuation
\[
 S(u)=\frac{(u-1)^2[10u^3-(u-1)^3T_0(u+1)]}{3u^4(3u-5)}.
\]
Only \(T_0(2)=\zeta_3\) and
\(T'_0(2)=-3\sum_{k\ge1}(H_k-1)/k^3=3\zeta_3-15\zeta_4/4\)
are needed through the finite term. This yields
\[
 M=\frac{60}{\epsilon^4}-\frac{590}{\epsilon^3}
 +\frac{2030}{\epsilon^2}+\frac{48\zeta_3-2880}{\epsilon}
 +1440-472\zeta_3+4\pi^4+O(\epsilon).
\]

## Numerical test and replay

The [AMFlow calculation](../../../../scripts/lean/n4lo_x40/six/square.wls)
uses the ratio of the cut square to the phase volume. It took 124 seconds
on one local core. At \(\epsilon=-2/5,-3/7\) and \(\pm j/10000\) for
\(1\le j\le6\), all 14 complex ratios agree with the angular recurrence
to relative error below \(4.6\times10^{-40}\). Interpolating the 12 nearby
values after multiplying by \(\epsilon^4\) gives the five displayed
coefficients independently of the analytic expansion. The master finite
terms agree within \(8\times10^{-23}\). The sector check shares its
source, spectator factors and Kira coefficients with the analytic evaluation.
No input from the conformal prediction enters either calculation.

The first [20-index test](../../../../scripts/lean/n4lo_x40/six/flow.wls)
reached the 240-second limit in Kira's search for trivial sectors. The
[later reduction](five_loop/README.md) uses an explicit cut-sector list,
validated against the four-cut example. It completes the symmetry step
in about one minute and reconstructs the 45 targets in about one more.

Run from the repository root with python-flint, SymPy and mpmath.

~~~sh
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
s=$PWD/scripts/lean/n4lo_x40/six
g=$PWD/results/lean/n4lo_x40/six
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
w=$(mktemp -d)
"$py" -B "$s/reduce.py" "$w/reduction"
cmp "$w/reduction/summary.json" "$g/top.json"
"$py" -B "$s/spectrum.py"
"$py" -B "$s/sector.py" "$w/reduction/transfer.json.gz" | cmp - "$g/square.json"
~~~

The two source directories give FORM replay instructions. To regenerate the
master data, configure Kira and Fermat paths in the Kira interface of
[AMFlow](https://gitlab.com/multiloop-pku/amflow).
The tested AMFlow.m SHA-256 is
~~~text
95b8d9e6f68affaf0d5e6d5a57ee2d8092b7d0d16608102f917053badefe44b1
~~~

~~~sh
cp -r "$s/square" "$w/kira"
export FERMATPATH=$HOME/programs/fermat/ferl64/fer64
(cd "$w/kira" && "$HOME/programs/kira-3.1/bin/kira" --parallel=1 jobs.yaml)
sed 's/[[:space:]]*$//' "$w/kira/results/square/kira_target.m" | cmp - "$g/square.m"
export AMFLOW=$PWD/local/cache/n4lo_x40/amflow-master/AMFlow.m
mkdir "$w/flow"
(cd "$w/flow" && "$HOME/programs/WolframEngine/15.0/Executables/WolframKernel" -noprompt -script "$s/square.wls")
sed 's/[[:space:]]*$//' "$w/flow/raw.wl" | cmp - "$g/square.wl"
~~~
