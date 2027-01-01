# Five-parton longitudinal cut, pure CF³

The two source tables cover **all** tree products in this color. The integral
reported here covers the **120 diagonal tagged products** of the three-gluon
source in Feynman gauge. These are part of the full source, so never add
them a second time. Their pole and finite coefficients need not be physical
separately. A separate calculation below integrates 99 groups of the
combined source after propagator cancellation.

With \(a=\alpha_s^{\overline{\mathrm{MS}}}(Q)/(4\pi)\), the diagonal
contribution to \([B_3]_{C_F^3}\) in the task's convention is
\[
 \frac{2}{\epsilon^2}+\frac{45}{2\epsilon}
 +175-\frac{11\pi^2}{2}
 +\epsilon\left(\frac{9269}{8}-\frac{495\pi^2}{8}-118\zeta_3\right)
 +O(\epsilon^2).
\]
See [diagonal.json](diagonal.json) for each group. This split places the
2760 off-diagonal tagged products and 500 tagged exchange products outside
the diagonal check.

## Source and normalization

All five momenta are outgoing positive-energy massless cuts, \(q=\sum p_i\),
\(q^2=1\), \(s_A=(\sum_{i\in A}p_i)^2\) and \(x_i=2q\cdot p_i\).
The JSON keys are comma-separated denominators with repetitions indicating
powers. Divide each numerator by their product and take the uniform
five-body phase-space average. The numerator variables use \(s_{ij}=2p_i\cdot
p_j\). Multiply by \(V_5/(d-2)\), where \(h=(d-2)/2=1-\epsilon\) and
\[
 V_5=(16\pi^2 e^{\gamma_E\epsilon}/(4\pi)^\epsilon)^3\Phi_5/\Phi_2
 =\frac{e^{3\gamma_E\epsilon}\Gamma(h)^4\Gamma(2h)}
 {\Gamma(4h)\Gamma(5h)} .
\]
This follows by recursive two-body phase space, which gives
\(\prod_{i=1}^3 B(ih,2h)\) times
\((e^{\gamma_E\epsilon}\Gamma(h)/\Gamma(2h))^3\). The full Born trace
is \(2(d-2)\). The projector supplies \(2/x_i\) and a pair of
\(\slashed p_i\) insertions. No further tag weight enters.

* `ggg` labels \(q_A(1)\bar q_B(2)g(3)g(4)g(5)\). Sum all 24 permutations
  of the current J and gluons abc along the fermion line in each amplitude.
  The factor \(-1/6\) includes the three polarization metrics and \(1/3!\).
* `exchange` uses a charged vector current with \(A\ne B\), isolating the
  nonsinglet. In \(q_A(1)\bar q_B(2)q_A(3)\bar q_A(4)g(5)\), the primary
  pair 12 connects to 34 through a virtual gluon l. Interfere with 32
  connected to 14 through r. Each amplitude has six primary emissions and
  four secondary emissions of gluon a. The interference and \(1/2!\) give
  \(-1\) per identical flavor. The identical-antiquark case contributes
  equally by charge conjugation and full tag summation. The external gluon
  adds a minus sign, so the net factor is \(+2\). The spin sum closes one
  trace with \(\mathrm{tr}\,1=4\). Direct pair squares sum to an explicit
  \(n_f\) and the vector singlet is excluded by the current.

For these single-trace products normalized by the Born color, the
\(N_c^{-3}\) coefficient isolates \(C_F^3\). Only three singlet terms of
the SU(\(N_c\)) Fierz identity can supply that power. This gives the same
unit Abelian coefficient for every ordering and kills all commutator
vertices. The complete Abelian sum permits covariant gluon polarization
sums. Tree propagators carry the usual amplitude and conjugate prescriptions
with real interior values on these cuts.

The maps store [left word, right word, original tag, sign of the slashed
propagators, image of 12345, denominator key]. A slash in a word separates
the two open lines. Permuting all numerator and denominator momenta together
sets the tagged leg to 1. In [checks.json](checks.json) the orbit averages
agree with physical-polarization amplitudes in four and six dimensions to
relative error below \(6\times10^{-15}\). The comparison also tests the
current Ward identity.

## Integration of the diagonal terms

Each diagonal product has three nested or disjoint invariant masses. For a
branch \(Q\to P+R\), let \(P\) contain the tag and \(m\ge2\) particles,
and let \(R\) contain \(n\ge1\). Write \(A=P^2/Q^2\), \(B=R^2/Q^2\),
\(z=P\cdot p_1/(Q\cdot p_1)\). The joint normalized moments are
\[
 \left\langle A^i B^j z^k\right\rangle=
 \frac{((m-1)h)_{i+k}(nh)_j}{((m+n-1)h)_{i+j+k}}
 \frac{(mh)_i((n-1)h)_j}{((m+n)h)_{i+j}}.
\]
Indeed, put \(A=za\), \(B=(1-z)b\) in the two-body decay with direction
defined by the null tag in the rest frame of \(P\). If \(\theta\) is the
angle with the spatial part of \(Q\) there, then
\(2A/z=1+A-B-\sqrt{(1-A-B)^2-4AB}\cos\theta\).
The angular density is proportional to \((1-\cos^2\theta)^{h-1}\).
Changing variables gives independent
\(z\sim\mathrm{Beta}((m-1)h,nh)\) and
\((a,b,1-a-b)\sim\mathrm{Dirichlet}(mh,(n-1)h,h)\).
Take \(b=0\) for \(n=1\). Remaining azimuths reduce linear scalar
products by rotation about the tag. The script checks that each replacement
is linear where required, and continues the resulting beta integrals
meromorphically. The direct unweighted check at \(d=12\) uses 262144 events
and agrees within 1.3 standard errors in each group, see [sample.json](sample.json).

For a separate slope check take the group with squared invariants 1234,
234 and 23. Its numerator reduces to
\(4(d-2)^3 s_{13}s_{15}s_{23}s_{234}^2\). Write
\(S=s_{1234}, y=s_{234}/S,w=s_{23}/s_{234}\). Averaging the two innermost
angles replaces \(s_{13}\) by \(S(1-y)(1+w)/4\). The remaining angular
average of \(s_{15}/x_1\) in the 1234 frame is
\(1-S\,{}_2F_1(1,h;2h;1-S)\). Integrate it against
\(S^{3h-3}(1-S)^{2h-1}\), times \(4h^2\), the three recursion prefactors,
\(B(2h-1,2h+1)\) and \(B(h-1,2h)+B(h,2h)\).
High-precision quadrature at seven negative regulators and a one-sided
second derivative of \(\epsilon B_3\) divided by two reproduce
\(-5317/108+11\pi^2/12\) to absolute error below \(5\times10^{-22}\),
see [slope.json](slope.json).

## Replay from the repository root

```sh
s=$PWD/scripts/lean/n4lo_x31/rrr
r=$PWD/results/lean/n4lo_x31/rrr
w=$(mktemp -d)
for f in "$r"/*.json.gz; do gzip -dc "$f" > "$w/$(basename "$f" .gz)"; done
# Optional full FORM regeneration in place of the decompression above
# scripts/run_py312.sh -B "$s/source.py" "$w"
export OPENBLAS_NUM_THREADS=1
scripts/run_py312.sh -B "$s/check.py" "$w"
kernel=/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel
(cd "$w" && "$kernel" -noprompt -script "$s/diagonal.wls")
scripts/run_py312.sh -B "$s/sample.py" "$w"
(cd "$w" && "$kernel" -noprompt -script "$s/slope.wls")
cmp "$r/diagonal.json" "$w/diagonal.json"
```

## Exact averages after collecting the full source

[covered.json](covered.json) gives exact rational functions in \(d\) for
all **64 of 705 groups** (394 scalar terms) whose positive invariant
powers form a tree after cancellation and collection. Keys are zero-based
row numbers of the sector file below. The sector polynomial coefficients
are included. The common \(V_5/(d-2)\) still multiplies the result. The
diagonal cross-check above overlaps these groups and must be kept separate
from the assembly. [star.json](star.json) covers a further **35 groups**
(297 scalar terms) with crossing invariant sets sharing a null leg. The
remaining 606 groups need other reductions.

The general routine `nested.averages([{"123":2, "45":1, "x1":1, "14":-2}])`
returns strings of exact uniform phase averages using Wolfram powers.
The example integrand is \(s_{14}^2/(s_{123}^2 s_{45} x_1)\).
Any integer power of \(x_1\) is allowed. Arbitrary numerator powers are
expanded into scalar products unless their invariants also fit the tree.
The positive subset indices must describe disjoint or nested sets after
removing the permitted crossing pairs. For these pairs use
\(s_{1j}=x_Q(1-z)\) when the emitted sibling is the single particle
\(j\), and \(x_Q=2Q\cdot p_1\). An index \(t\) on this factor decreases
the power of \(x_Q\) by \(t\) and shifts the beta moment of \(1-z\)
by \(-t\). In the absence of an explicit detector factor the routine may
choose any final leg as the null axis.

For tensor numerators, first merge each off-tag sibling pair of daughters
\(a,b\) into \(P=a+b\). Write
\(a=(P^2+a^2-b^2)P/(2P^2)+v\), with \(P\cdot v=0\), and average the
direction of \(v\) in \(d-1\) dimensions. Along the tag path peel off
each outer sibling \(R\) in the frame of the remaining cluster \(P\).
At fixed \(z\) its projection onto \((P,p_1)\) is
\[
 R_\parallel = rP+
 \frac{Q^2-P^2-R^2-2rP^2}{2P\cdot p_1}\,p_1,
 \qquad r=1/z-1 .
\]
Average the azimuth in \(d-2\) dimensions. Both sphere averages kill odd
tensors and contract even rank \(2l\) by summing pairings of the projected
metric, multiplied by \((v^2)^l/[D(D+2)\cdots(D+2l-2)]\), where \(D\) is
the corresponding sphere's ambient dimension. Applying the joint moments
above leaves just the final branch with a single tagged particle. There
\(x_Q/Q^2=1-B\) and \(B\sim\mathrm{Beta}((n-1)h,2h)\), with \(B=0\)
when the other daughter is massless.

The exact test uses 56 scalar and tensor requests at \(d=16,20\) and
the identities \(\sum_{i<j}s_{ij}=1\) and \(\sum_{j>1}s_{1j}=x_1\).
Independently integrating all 99 source groups on 262144 unweighted events
at \(d=16\) gives a largest discrepancy of 2.27 standard errors (group 682)
for the 64 nested groups and 1.98 (group 648) for the 35 crossing groups.
The raw sector file SHA-256 is
`68e1c327bfaca23a4a2bc5354a7d258535020030d33625c0d6a3755830b533f4`.

Continuing the replay above with the same paths and **exchange first**,

```sh
/home/anjie/programs/venvs/top-eeec-v3/bin/python -B "$s/../sectors.py" 5 "$w/rrr.json" "$w/exchange.json" "$w/ggg.json"
sha256sum "$w/rrr.json"
scripts/run_py312.sh -B "$s/test_nested.py"
scripts/run_py312.sh -B "$s/covered.py" < "$w/rrr.json" > "$w/covered.json"
cmp "$r/covered.json" "$w/covered.json"
scripts/run_py312.sh -B "$s/check_covered.py" "$w/rrr.json" "$w/covered.json"
scripts/run_py312.sh -B "$s/covered.py" --star < "$w/rrr.json" > "$w/star.json"
cmp "$r/star.json" "$w/star.json"
scripts/run_py312.sh -B "$s/check_covered.py" "$w/rrr.json" "$w/star.json"
```

## Tagged master 71 through order seven

The normalized five-body moment at \(q^2=1\) is
\(T=\langle (x_1 s_{45}s_{135})^{-1}\rangle\). Use
\(h=1-\epsilon\) and the uniform CDR phase-space average with no coupling,
Born factor or physical volume. In [tag71.json](tag71.json), \(z_k=\zeta(k)\) and
`mz53`, `mz73`, `mz533` mean \(\zeta(5,3),\zeta(7,3),\zeta(5,3,3)\)
with strictly decreasing summation indices.

For row 71 of the four-loop tagged table take
\((p_1,p_2,p_3,p_4,p_5)=(l_4,-l_1+l_2+l_3+l_4-q,
q-l_2-l_4,l_1+q,-l_3-l_4)\). Their sum is \(q\). The two propagator
momenta are \(-p_1-p_3-p_5\) and \(p_4+p_5\). The measured leg is \(p_1\).

Split \(q\to U+p_2\), \(U\to P+p_4\), \(P\to p_1+K\),
\(K\to p_3+p_5\). Use \(A=U^2\), \(S=P^2/U^2\),
\(y=1-K^2/P^2\) and \(b=(1-\cos\theta_{14})/2\) in the \(P\) frame.
The outer branch gives
\[
 J=\left\langle A^{-3}\frac{U\cdot p_1}{q\cdot p_1}\right\rangle
 =\frac{(3h)_{-2}}{(4h)_{-2}}\frac{(4h)_{-3}}{(5h)_{-3}} ,
\]
by the joint moments of the tagged two-body split. The remaining independent
variables are \(S\sim B(2h,2h), y\sim B(2h,h), b\sim B(h,h)\).
In these variables \(2U\cdot p_1=A y[S+(1-S)b]\) and
\(2p_4\cdot K=A(1-S)(1-yb)\). The ratio
\(s_{45}/(2p_4\cdot K)\sim B(h,h)\) is independent by isotropic decay.
Its inverse average gives \((2h-1)/(h-1)\). Integrating \(S,y\)
by the Euler integral gives the exact representation
\[
 T= J\,\frac{(4h-1)(4h-2)}{(2h-1)^2}\frac{3h-1}{h-1}
 \frac{\int_0^1 [b(1-b)]^{-\epsilon}
 F_4(1-b)F_3(b)\,db}{B(h,h)},\qquad
 F_r(t)={}_2F_1(1,1-2\epsilon;2-r\epsilon;t).
\]
The integration starts at \(\epsilon<0\) and continues meromorphically.

For the expansion define
\(U_r(t)=t(1-t)^{-\epsilon}F_r(t)/(1-r\epsilon)\). Its hypergeometric
series yields
\[
 U'_r=\frac{(1-t)^{-\epsilon}}{1-t}
 +\epsilon\left(\frac r t+\frac{r-1}{1-t}\right)U_r,
 \qquad U_r(0)=0 .
\]
In the HPL alphabet \(0=dt/t,1=dt/(1-t)\), the coefficient of a word
\(w\) ending in 1 first appears at order \(\epsilon^{|w|-1}\) and has
no other orders. Write it as \(c_r(w)\). Then \(c_r(1)=1\),
\(c_r(iw)=(r-i)c_r(w)+[iw\text{ consists solely of ones}]\).
Combining the iterated integrals on both sides of \(b\) gives
\[
 \int_0^1 H_u(1-b)H_v(b)\frac{db}{b(1-b)}
 =H_{\tilde u0v}(1)+H_{\tilde u1v}(1),
\]
where the tilde reverses the word and complements each bit. Every resulting
word starts with 0 and ends with 1. The overall prefactor has a simple pole,
so order seven requires words through weight eleven.

`reduce71.wls` uses duality, shuffle, stuffle and the convergent difference
of the two products by \(\zeta(1)\). It checks full column rank modulo
1000003 as a lower bound and checks the complete linear system exactly over
the rationals. The integrated coefficient at order seven is approximately
\(-24309925.413825634602027\). `check71.wls` directly integrates the two
hypergeometric functions at four negative regulators and evaluates all
MZVs independently by splitting at \(1/2\). The order-seven coefficient
obtained by extrapolation differs by \(1.57\times 10^{-13}\) in absolute
value or less. Orders \(-1\) through 4 agree exactly with the tagged
table on replacing \(\zeta(5,3)\) by the supplied weight-eight reduction
of \(H_{00001001}(1)\).

The following standalone replay checks the current [tagged moment
table](../tagged/moments.json.xz) and writes [the independent numerical
comparison](check71.json). Run from the repository root.

```sh
s=$PWD/scripts/lean/n4lo_x31/rrr
r=$PWD/results/lean/n4lo_x31/rrr
w=$(mktemp -d)
kernel=/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel
export TAGGED71=$(xz -dc "$r/../tagged/moments.json.xz" | jq -c '."71"')
(cd "$w" && "$kernel" -noprompt -script "$s/tag71.wls" && "$kernel" -noprompt -script "$s/check71.wls")
cmp "$r/tag71.json" "$w/tag71.json"
```
