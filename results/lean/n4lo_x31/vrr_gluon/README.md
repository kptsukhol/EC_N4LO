# Four-parton gluon and ghost sources

The [generator](../../../../scripts/lean/n4lo_x31/vrr_gluon/) projects the
bare one-loop × tree cut of the massless vector current into
\(q_1\bar q_2g_3g_4\), including the ghost cut required when using
covariant polarization sums. The table includes \(2\operatorname{Re}\)
and \(1/2!\). The common Born divisor and phase-space conventions are
[those of the pure CF³ source](../vrr/README.md). One row contributes
\(\mathrm{num}/[(d-2)x_1\prod_{v\in\mathrm{den}}(v\cdot p)^2]\)
with \(p=(p_1,p_2,p_3,p_4,l)\) and \(x_1=2q\cdot p_1\) at \(q^2=1\).
The loop denominators have +i0, including when an overall momentum sign
was reversed. Each repeated vector denotes another power. The color
coefficients and external tag sum are already included.

| Source | Color stripped | Tagged rows with nonzero color | Collected groups |
| --- | --- | ---: | ---: |
| [FFF](FFF.json.xz) | \(C_F^3\), overlapping check | 1152 | 170 |
| [FFA](FFA.json.xz) | \(C_F^2 C_A\) | 2216 | 184 |
| [FAA](FAA.json.xz) | \(C_F C_A^2\) | 2880 | 150 |
| [FAf](FAf.json.xz) | \(C_F C_A T_F n_f\) | 144 | 22 |
| [S](S.json.xz) | \(d^{abc}d^{abc}(\operatorname{tr}Q)^2/[N_c\operatorname{tr}(Q^2)]\) | 72 | 15 |

These are source terms only. Add the four-quark state separately. The FFF
entry checks the earlier result and must enter the total only once. The
files [adjoint_routing](adjoint_routing.json.xz) and
[flavor_routing](flavor_routing.json.xz) retain the graph words on both
sides, the original tag, the new order of external legs, the image of
the old loop, the exact color weights, and each nonzero spin trace's
zero-based group. A zero spin trace retains its label. The 70 vanishing
adjoint color contractions per tag are determined by applying
`adjoint.colors` to `adjoint.blocks` before projection.

## Graph construction

Read the quark line from quark to antiquark. Use outgoing momenta
throughout. A word includes J at the current (momentum −q), a,b at
the external gluons and c,C at a virtual chord with momenta l,−l.
For a pair of virtual gluons leaving the line, c,e have momenta
l and the total momentum carried by the pair minus l. Fix the first
attachment to c, counting each ordering once. On-shell external
self energies and massless tadpoles are scaleless. All vertices on
the closed adjoint loop have outgoing momenta summing to zero.

The number m of quark-gluon vertices plus the number of cubic
adjoint vertices plus twice the number of quartic vertices is four.
The table counts amplitudes for labeled final momenta. The ghosts in
the right column are external.

| m | Class | gg | ghost pair |
| ---: | --- | ---: | ---: |
| 4 | G, directly emitted gluons with a chord | 48 | 0 |
| 3 | R, one gluon emitted at a cubic vertex on the loop | 24 | 0 |
| 3 | C, virtual chord before or after an off-shell emission or crossing it | 8 | 8 |
| 2 | V, two currents joined at a cubic vertex before splitting | 3 | 3 |
| 2 | D, two external attachments and one exchanged line | 6 | 6 |
| 2 | Q, four-gluon vertex | 3 | 0 |
| 1 | Bg,Bh, gluon and ghost self energies on the parent gluon | 4 | 4 |
| 1 | Tg,Th,Ti or Ha,Hb, all triangle orientations | 6 | 4 |
| 1 | W, cubic and quartic joined by two parallel lines | 2 | 0 |
| | Total | 104 | 25 |

Each Q,W has three color products and two metric products per color,
giving 129 gluon terms. A W with a single on-shell gluon attached at
the cubic end is a tensor bubble at zero invariant and drops out.
Bg and W have symmetry factor 1/2. The right-hand trees comprise six
direct words and two splittings for gluons, and two splittings for ghosts.

Write \(F^{abc}=if^{abc}\). The outgoing cubic vertex uses
\(iF^{abc}[g_{ab}(p_a-p_b)_c+\text{cyclic}]\), the ghost vertex uses
\(iF^{abc}p_{a,b}\) with a the antighost, b the gluon and c the ghost,
and the quartic contains
\(iF^{abw}F^{cew}(g_{ac}g_{be}-g_{ae}g_{bc})\) plus two cyclic terms.
The generator counts the i factors of the open quark line, internal
gluons and ghosts, adjoint vertices and virtual measure, and the closed
ghost-loop minus sign. The conjugate tree reverses the generator order
and changes the sign of F. FORM replaces \(F^{abc}T^a=[T^b,T^c]\),
applies the fundamental Fierz identity with \(T_F=1/2\), and divides the
trace by \(N_c\). The final-state ghost cut has the antighost on p3
on the left and p4 on the right. Its factor −2 relative to the gluons
includes the closed-loop minus sign and the absence of a Bose divisor.
Every originally tagged momentum follows the same map as all propagators.

## Quark loops

With the current on the open line, the two-gluon splitting has a quark
bubble B or a quark triangle T. H denotes the bubble feeding the ghost
cut. All are proportional to \([T^a,T^b]T_F n_f\) since reversal of
the triangle gives the commutator. The contraction with the two direct
tree orderings is \(\pm C_F C_A T_F n_f/2\). The splitting tree
contributes \(-C_F C_A T_F n_f\) with the B convention. Thus no FFf
or Fff term occurs here. The bubble insertion relative to the tree
has the minus sign of the closed fermion loop. With \(P=p_3+p_4\),
the B and T color-stripped tensors enter with opposite signs,
\(+\operatorname{tr}(\gamma^r\not l\gamma^s(\not l+\not P))V_{sab}\)
and \(-\operatorname{tr}(\gamma^r\not l\gamma^a(\not l+\not p_3)
\gamma^b(\not l+\not P))\). Contracting T with p3 cancels adjacent
propagators, giving the P-channel bubble plus a scaleless bubble.
This is the longitudinal term required by the relative sign.

The vector singlet starts with a closed current loop emitting three
gluons. One ends on the external quark pair. Lower-point vector loops
vanish by color or charge conjugation. Reversal pairs the six orderings
into three, retaining
\(\operatorname{tr}(T^a T^b T^r)+\operatorname{tr}(T^b T^a T^r)
=d^{abr}/2\). Either tree order contracts this tensor to
\(d^{abc}d^{abc}/8\). The cubic tree is orthogonal. The loop has
three quark-gluon vertices and four quark propagators. Including the
fermion sign, the open vertex, the gluon propagator and loop measure
gives the signed coefficient −1/8 in the S convention. This singlet
is transverse in both external gluons and requires no ghost subtraction.

## Checks and replay

The 115 independent adjoint color traces agree with explicit matrices
at \(N_c=2,3,4\), as do the triangle, box and cubic contractions above.
At d = 4 and d = 6 independent Clifford matrices with trace of the
identity normalized to four reproduce all 4048 adjoint and 216 flavor
traces, their momentum maps and the group sums. The largest
\(|\Delta|/\max(1,|\mathrm{trace}|)\) is below \(1.8\times10^{-15}\).
Wolfram 15 verifies all 170 CF³ supports identically at generic d.
The independent two-body angular average in the P rest frame tests
the gluon plus ghost and quark vacuum polarizations at d = 4,6,8,10.
Their transverse scalar factors relative to a massless bubble are
\((3d-2)/(2(d-1))\) and \(-2(d-2)/(d-1)\) respectively, and both
longitudinal components vanish. The signed coordinate axes integrate
these degree-two angular numerators exactly.

Use a fresh directory. The adjoint trace stage runs four single-threaded
FORM processes. The other checks each use one worker.

~~~sh
src=scripts/lean/n4lo_x31/vrr_gluon
res=results/lean/n4lo_x31/vrr_gluon
work=$(mktemp -d)
scripts/run_py312.sh -B "$src/flavor.py" "$work"
scripts/run_py312.sh -B "$src/adjoint.py" "$work"
OPENBLAS_NUM_THREADS=1 scripts/run_py312.sh -B "$src/check.py" "$work" colors flavor adjoint
xz -dc "$res/../vrr/projected.json.xz" > "$work/ab.json"
/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script "$src/control.wls" "$work/FFF.json" "$work/ab.json"
for f in FAA FFA FFF FAf S flavor_routing adjoint_routing; do
  xz -dc "$res/$f.json.xz" | cmp - "$work/$f.json"
done
~~~
