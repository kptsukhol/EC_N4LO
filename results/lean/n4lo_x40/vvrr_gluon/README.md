# Two-loop/tree interference for the four-particle gluon channel

The signed source covers the \(C_F^4\) part of
\(2\operatorname{Re}M_2 M_0^*\) for \(q\bar q gg\). The
[diagonal result](diagonal.json) integrates **168 tagged products** with
self energies through the finite coefficient of the bare longitudinal
rate. It is
\[
 B_{4,\rm diag}=-\frac{14}{3\epsilon^3}-\frac{69}{\epsilon^2}
 +\frac{-660+68\pi^2/3}{\epsilon}
 -5217+\frac{1003\pi^2}{3}+\frac{3272\zeta_3}{9}+O(\epsilon).
\]
This subset overlaps the complete source. Other orderings, the identical
four-quark channel, the one-loop square and other cuts are separate.

## Source

Read the open line from the quark to the antiquark. J carries \(-q\),
a,b carry \(p_3,p_4\) and the two occurrences of c and h carry
\((k,-k)\) and \((l,-l)\), respectively. The first c precedes the
first h. This gives \(7!/(2!^3)=630\) words with coefficient one.
An intermediate fermion momentum equal to \(p_1\) or \(-p_2\) identifies
an on-shell external self energy, scaleless in dimensional regularization.
This removes 138 words, listed in [routing.json.xz](routing.json.xz).
Interfere each survivor with all six tree words and use all four detector
tags, yielding 11808 products.

The single trace spans 88 distinct ordered four-chord patterns in the
[generic color table](../../n4lo_cf4/reuse/all_chords.json), each with
unit \(C_F^4\) coefficient. A gluon commutator has zero projection by
linearity. Closed sea loops carry flavor factors or different color
invariants, and a disconnected vector current belongs to the singlet.
Both physical gluon sums reduce to \(-g\) by the Ward identities of the
summed Abelian amplitudes. The two negatives multiply to a plus.
The factor two from interference cancels the identical-gluon factorial.
Use \(\mathrm{tr}\,1=4\), \(d=4-2\epsilon\) and \(q^2=1\).

The routing file lists the source words, original tag, reversal flag and
a permutation `order` giving the old vector at each new position.
On simultaneous reversal of both words, also negate both loop vectors
in this map. The six virtual and two tree fermion momenta all reverse,
giving a positive net sign. Full numerator and denominator maps travel
together. The 2560 adjacent null slashes have `zero=true` and contribute
nothing. Other products are collected in 2516 groups. A shared FORM
calculation orders the four contracted Lorentz pairs and computes all
10395 pairings of the remaining twelve slashes. The signed contraction
kernel uses both loop squares and the mixed loop dot product. Integer
overflow checks are enabled.

Each row of the generated `projected.json.xz` has a string `id` matching
the routing file's `group`, plus `num`, `den`, and `tag=1`. Each entry
of `den` is a coefficient vector on \((p_1,p_2,p_3,p_4,k,l)\).
Use the product of the ten Minkowski squares with powers indicated by
repetitions. The first eight propagators belong to the two-loop side with
\(+i0\), the final two to the conjugate tree. The numerator variables
are \(s_{ij}=2p_i\cdot p_j\), \(t_i=2p_i\cdot k\),
\(w_i=2p_i\cdot l\), \(u=k^2,v=l^2,z=2k\cdot l\).
Divide by the propagators and \((d-2)x_1\), where \(x_1=2q\cdot p_1\).
Use the real part with
\(e^{2\gamma_E\epsilon} d^dk\,d^dl/(i\pi^{d/2})^2\). Each virtual
gluon has contributed \(-ig_0^2\) relative to the ordinary loop
measure. This prescription includes the timelike phase. Average over
uniform four-body phase space and multiply by
\[
 V_4=e^{2\gamma_E\epsilon}
 \frac{\Gamma(1-\epsilon)^3\Gamma(2-2\epsilon)}
 {\Gamma(4-4\epsilon)\Gamma(3-3\epsilon)} .
\]

## Integration of internal self energies

On both sides choose the same tree ordering. There are two internal
fermion propagators. Insert both loops on either one in each of the
orders cchh, chhc, chch, or one loop on each propagator (cc and hh).
The 168 products are \(6\times(2\times3+1)\times4\). The quark
self energy has the single tensor \(\not P\), so its insertion multiplies
the tree by a scalar. The three [already reduced one-scale
traces](../../n4lo_x31/vvr/vertex.json) GAABBJ, GABBAJ and GABABJ give
the first three multipliers after division by \(2(2-d)\).
These words place every loop between the external gluon and the current,
which leaves the self energy on the propagator of momentum \(P\).
The product on two lines has the same scalar constant as the iterated
cchh insertion. Restore
\(e^{2\gamma_E\epsilon}\cos(2\pi\epsilon)/\Gamma(1-\epsilon)^2\)
for the stripped two-loop masters. Both loops sit on the same side.

The [one-loop diagonal calculation](../../n4lo_x31/vrr/README.md)
provides the same tree angular variables. Here let \(a+b=2\epsilon\),
with \((a,b)=(2\epsilon,0),(0,2\epsilon)\) or
\((\epsilon,\epsilon)\). For a middle current, after relabeling,
the integral multiplying the scalar factor is
\[
 4(d-2)\left\langle(1-s_{12}/x_1)\,s_{12}^{-a}s_{34}^{-1-b}\right\rangle .
\]
The two gluon tags vanish for this tree. For an end current define
\(T=s_{134}, (S,U,W)=(s_{13},s_{14},s_{34})/T\), \(h=1-\epsilon\).
The three nonzero tags combine by
\(UW+(S+W)^2+US=S+W\). The end-current sum becomes
\[
 8(d-2)\left\langle S^{-a}(1+W/S)\right\rangle
 \left\langle T^{-1-2\epsilon}\frac{(1-T)r}{T+(1-T)r}\right\rangle .
\]
The Dalitz fractions have Dirichlet parameters \((h,h,h)\),
\(T\sim B(2h,2h)\) and \(r\sim B(h,h)\).
Expanding the angular denominator in \((1-T)(1-r)\) and applying
the Gauss sum gives the second mean as
\[
 \frac{B(2h+1,2h-1-2\epsilon)}{B(2h,2h)}
 \frac{4h-2\epsilon-1}{2(3h-2\epsilon-1)} .
\]
The [independent finite check](finite_check.json) uses a regulator
circle to recover the split contribution. It integrates the middle
current in a different set of variables and the end current by
quadrature of the remaining Gauss function. It reproduces
\(-4149/2+419\pi^2/3+512\zeta_3/3\) to within \(3\times10^{-32}\).

## Replay

The 69 MB compressed polynomial table is generated locally. Its routing
and SHA-256 are retained in the compact results. Zero groups from adjacent
massless slashes are omitted from the polynomial table. The other 2516
groups include 96 additional exact zeros, leaving 2420 nonzero groups.
The [matrix comparison](checks.json) uses integer Minkowski vectors,
a direct Clifford trace and exact evaluation of each numerator multiplied
by 16. It checked all 2516 groups at \(d=4\) and 89 at \(d=6\), including
the diagonal representatives. The explicit generator also checks the
sign and routing of every original graph and its tree partner. The optional
`direct.py` gave exact generic-\(d\) agreement on groups 964, 1060, 1108,
1732 and 1400 using literal FORM traces. These cover each self-energy
topology and a non-diagonal graph.

The first four commands below after setting the paths replay the diagonal
calculation and independent check. The remaining commands regenerate the
complete scalar source and tests. Use an empty scratch directory.

```sh
s=$PWD/scripts/lean/n4lo_x40/vvrr_gluon
r=$PWD/results/lean/n4lo_x40/vvrr_gluon
w=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1
(cd "$w" && /home/anjie/programs/form/bin/form -q "$s/tree.frm" && /home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$s/diagonal.wls")
cmp "$r/diagonal.json" "$w/diagonal.json"
scripts/run_py312.sh -B "$s/check_diagonal.py" > "$w/finite_check.json"
cmp "$r/finite_check.json" "$w/finite_check.json"
scripts/run_py312.sh -B "$s/source.py" "$w/full"
scripts/run_py312.sh -B "$s/check.py" "$w/full"
cmp "$r/routing.json.xz" "$w/full/routing.json.xz"
cmp "$r/checks.json" "$w/full/checks.json"
scripts/run_py312.sh -B "$s/direct.py" "$w/direct"
```
