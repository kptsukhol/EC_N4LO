# Connected three-loop vector and odd detector vertices

Use a fresh scratch directory outside the repository. The driver uses a single
guarded worker, FORM, Python 3, NumPy and SymPy. It finds the memory guard
under `scripts/lean/n4lo_x40/dis` in this checkout or in `~/EC_N4LO`.
Set `FORM` to override the executable.

```sh
python -B replay.py /tmp/va-three-loop
```

Pass `--fermionic` for the one-sea-loop colors alone. The first 23 rows go to
`vertices.json`. The default run also writes `all_vertices.json` with 84 rows
for FFf, FAf, FFF, FFA and FAA. Lowercase f includes the trace factor
$T_F n_f$. Use `--verify-only` to reconstruct the joint files and verify the
matrix and diagram checks from existing component files.

Each row contains a graph ID and a record. The 12 entries of `den` represent
positive momentum squares in the order $(p_1,p_2,k,l,m)$, with $p_i^2=0$ and
$2p_1\cdot p_2=1$. The entries of `D` and `V` already include shifts from the
`base` powers. Read a key as $I(\nu)=\int\prod_j D_j^{-\nu_j}$.
Multiply by the corresponding entry of `colors` once. Each projected form
factor has tree value 1. With $p=p_1$, $b=p_2$, use

$$
V=\frac{-\mathrm{tr}(\not p A_V\not b\gamma_\mu)}{2(d-2)},\qquad
D=\frac{\mathrm{tr}(\not p A_{\Gamma}\not b\gamma_\mu)}{d-2},
\quad \Gamma^\mu=\frac{\not b\gamma^\mu\not p-\not p\gamma^\mu\not b}{2}.
$$

The spin trace of the identity is 4 on each loop. Strip the common timelike
phase and the coupling. In the Euler-normalized convention, multiply a
three-loop integral in units of $G(1,1)^3$ by
$[e^{\gamma_E\epsilon}\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2/
(\epsilon\Gamma(2-2\epsilon))]^3$.
The two-body interference with tree is $\cos(3\pi\epsilon)(V_3+D_3)$.
The separate product $\cos(\pi\epsilon)(V_1D_2+V_2D_1)$, two-sea-loop
color, singlets, real cuts and renormalization are outside this source.

| Rows | Connected contributions |
| --- | --- |
| 001 | Serial gluon and quark polarizations in both orders |
| 002–013 | Quark bubble on either exchanged gluon, crossed and nested words |
| 014–021 | Cubic with a bubble on any of its three legs, or a closed quark triangle with the two orientations combined by charge conjugation |
| 022–023 | Proper gluon polarization with two loops, reduced to $A=G(1,1)G(1,\epsilon)$ and $C=G(1,1)^2$ |
| 024–051 | Three gluon chords, 50 words after counting reflections |
| 052–067 | Cubic vertex plus a gluon chord, 32 words after counting reflections |
| 068–084 | Four attachments joined by cubic or quartic vertices and the proper one-loop correction to a cubic including ghosts |

The pure-glue bubble entries added by `reweight.json` use the integrated
transverse one-loop ratio $B_g/B_f=-(3d-2)/(4(d-2))$ verified in
`polarization.py`. Use half the ratio on row 001 to count the identical
bubbles once. The two pure-glue proper coefficients from `pure.json` augment
rows 022 and 023. Both files are merged into `all_vertices.json`.
The proper kernels are direct two-loop contractions. A single
$\partial_l\cdot(l-m)$ identity reduces the five-denominator unit integral,
and rank-zero to rank-two massless bubbles reduce the pinches. The longitudinal
coefficient vanishes separately for each color at generic $d$.

The independent pairing census covers all QCD vertex degrees at coupling
power six, keeping at most one closed quark loop. It excludes vacuum
tadpoles and on-shell external self-energies by scalelessness and one-leg
components by color. Three zero-color four-leg crossings drop out. The
remaining 187 graphs in 27 classes agree with the source counts.
Explicit Clifford matrices at $d=4,6$ check every unreduced numerator and
the omitted reflection partners of the chord and cubic-plus-chord rows.
