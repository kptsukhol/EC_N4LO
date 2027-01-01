# One-point charge flow from the first DIS moment

For the parity-even [flavor-changing current](even.md) and the parity-odd
[connected vector–axial current](odd.md), the first DIS moment gives all
12 connected coefficients of the critical detector at fourth order.
The [even](even.json) and [odd](odd.json) results give exact expressions.
The [timelike charge cuts](../../../n4lo_x31/charge/README.md) give
[all twelve physical even coefficients](physical_even.json) and
[all twelve physical odd coefficients](physical_odd.json). The
[endpoint assumption](../../../n4lo_x31/charge/README.md#endpoint-dependence)
affects individual coefficients in both results.

Use $a=\alpha_s^{\overline{\rm MS}}(Q)/(4\pi)$, $d=4-2\epsilon$,
$F=C_F$, $A=C_A$, $f=T_Fn_f$, $QFA=d_F^{abcd}d_A^{abcd}/N_F$ and
$QFF=n_f d_F^{abcd}d_F^{abcd}/N_F$. Both $X$ have tree value one.

* The even moment is $X=1-(d-1)L_Q/R$ with the net detector charge divided out.
  The four-dimensional angular coefficient is $a_Q=-3X/2$. For equal
  masses the two off-diagonal currents must share a fermion loop. If the
  detector is on a separate loop, reversing all lines flips the three
  vector vertices and preserves the flavor trace, so those terms cancel.
* The odd dipole is $X=F_A/F_{A,\mathrm{Born}}$ for the single trace
  $\operatorname{tr}(Q\{R,T\})$ in the three-form prescription, without
  inclusive rate division. Disconnected flavor traces, singlet axial
  mixing and massive quarks require separate calculations. The
  [ordered continuation](phase.md) fixes the real interference phase.
  The maximal-flavor absorptive test checks its linear term through
  fourth order. The quadratic term follows from Hermitian averaging.
* The critical column is $[a^4]X(a,\epsilon_*)$ with
  $\epsilon_*=-\beta_0a-\beta_1a^2-\beta_2a^3+\cdots$. The physical column
  is $[a^4]X(a,0)$.

| Color | Even critical | Even physical | Odd critical | Odd physical |
|---|---:|---:|---:|---:|
| FFFF | 558.737830 | 558.737830 | 0.000000 | 0.000000 |
| FFFA | -5014.976123 | -5616.842736 | 3617.425391 | 2265.547730 |
| FFAA | 6692.010294 | 30895.681345 | -3813.966150 | -3000.477741 |
| FAAA | -2508.748241 | -70126.889454 | 191.401055 | -30296.779912 |
| FFFf | 2082.305603 | 1483.840665 | -1502.999132 | -955.419312 |
| FFAf | -4244.949927 | -18618.436186 | 1042.016188 | 3222.365967 |
| FAAf | 2241.256512 | 82652.491998 | 863.068722 | 37174.644113 |
| FFff | 190.120239 | 1993.341766 | 135.274746 | -759.532304 |
| FAff | -346.737297 | -28151.797233 | -233.864501 | -12898.386355 |
| Ffff | -25.895545 | 2731.167356 | -16.981413 | 1261.786514 |
| QFA | 800.223454 | 800.223454 | 0.000000 | 0.000000 |
| QFF | -240.523244 | -240.523244 | 0.000000 | 0.000000 |

Both intermediate DIS files give three checks in `physical_beta0_zero`. Substitute $f=11A/4$ in the nonquartic terms after matching and read
off the $F^3A,F^2A^2,FA^3$ coefficients. For example the first is
$X_{FFFA}+(11/4)X_{FFFf}$. This projection retains the $\beta_1,\beta_2$
shifts. It eliminates the $\beta_0 x_{31}$ terms.

## Leading color

The [generic-dimensional cancellation](../../../n4lo_x31/charge/README.md#color-cancellation-before-integration)
removes all six projected moments from
$P=x_{31,FFF}+2x_{31,FFA}+4x_{31,FAA}$ for either parity. The only
fourth-order term sensitive to those moments is $\beta_0 x_{31}$.
In terms of the physical coefficients in the table, form
$$
 \begin{aligned}
 H_0&=X_{FFFF}+2X_{FFFA}+4X_{FFAA}+8X_{FAAA}+X_{QFA}/3,\\
 H_1&=X_{FFFf}+2X_{FFAf}+4X_{FAAf}+X_{QFF}/6,\\
 H_2&=X_{FFff}+2X_{FAff},\qquad H_3=X_{Ffff}.
 \end{aligned}
$$
The terms from the three pure-color slopes in $H_0$ and $H_1$ are
$22P/3$ and $-4P/3$ respectively. Neither $H_2$ nor $H_3$ needs those
slopes.

For fundamental quarks in $SU(N_c)$ with $t=n_f/N_c$ fixed,
$QFA\sim N_c^4/48$ and $QFF\sim tN_c^4/96$. Retaining both quartics,
$$
 \lim_{N_c\to\infty}\frac{X_{40}}{N_c^4}
 =\frac{H_0+tH_1+t^2H_2+t^3H_3}{16}.
$$
For the even moment the right-hand side is
$-27990.03729651 +18426.05306738 t-3394.39079378 t^2+170.69795972 t^3$
in the $a=\alpha_s/(4\pi)$ convention. For the odd dipole it is
$-15615.31592501+9636.74306704 t-1659.76906342 t^2+78.86165709 t^3$
in the same convention. The cancellation applies at leading color. Subleading powers at finite $N_c$ still use the projected inputs.

## What was computed

[The graph builder](../../../../../scripts/lean/n4lo_x40/dis/charge/graphs.py)
opens the ordered current loop of the signed JJ parents. At spin one
the external quark supplies one target slash and no derivative of a
propagator is needed. The transverse and antisymmetrized three-form
traces are divided by $4(d-1)$ and $4(d-1)(d-2)$ respectively. The
longitudinal Ward projection vanishes beyond Born in all ten lower
coefficients and both fourth-order quadratic-flavor terms checked.

There are 21,169 directed openings on 94 four-loop topologies in the
[graph table](4.json.gz). Exact elimination of dependent color columns
per topology reduces 484 sums per parity to 457. The shared scalar
reducer and [compact archives](reductions/) give 913 of these 914
independent sums. MIT arrays 8155269–8155271 ran 912 tasks after two
pilots. The empty master vector for `cVFFff/4q/Md288` failed the
nonempty check. [FORCER](controls.json) reduced its 203 rows separately
to zero through the finite term. It also reproduced both nonzero Md269
pilots. All sources, openings and projections are checked at assembly.

* The [even bare rows](B4.json) and [odd bare rows](V4.json) include
  $\epsilon^{4-n}$ at order $n$. Coupling subtraction, plus axial
  renormalization for the odd case, cancels all poles. The calculations
  recover both earlier charge results through third order. They share
  prior timelike lower inputs. Four-loop DIS is evaluated from graphs
  in both cases. The odd normalization also uses published vector
  polarization data and nonsinglet axial counterterms as described in
  [the odd derivation](odd.md).
* We checked all 12 finite odd Wilson coefficients against the
  [nonsinglet Bjorken result](https://arxiv.org/abs/1001.3606).
  The ordered continuation gives a $\cos(\pi t)$ in the odd kernel.
  Its first contribution is $-48\zeta_2 C_F^2\beta_0^2$ at order four.
  It contributes to FFAA, FFAf and FFff and cancels in the
  $\beta_0=0$ combinations.
* The [even DIS check](even.md) has one discrepancy with the printed
  $n_f^2$ coefficient in [Eq. (6.14)](https://arxiv.org/pdf/1605.05541#page=31).
  For SU(3) and $\alpha_s/\pi$ we obtain
  $\zeta_3^2/3+29\zeta_3/24-55\zeta_5/18-548725/93312
  =-7.11479855760\ldots$ versus $-7.11450$.
  A second [full FORCER reduction](nf2.json) agrees exactly for both
  contributing colors, including all poles. It shares the trace source.
  The full polynomial at $n_f=3,4$ gives $-162.4364646,-96.6032084$,
  consistent with the rounding in Eqs. (6.15) and (6.16). We retain the
  discrepancy in `su3_B_alpha_s_over_pi.a4_nf2.agrees`.
* Direct leading-flavor timelike cuts, [even](even_chain.md) and
  [odd](odd_chain.md), agree with the critical results after expansion
  at $\epsilon_*$. They supply the lower slopes used to match $Ff^3$.
  The [even NNLO cuts](../../../../../scripts/lean/n4lo_x40/dis/charge/even_x22/even_x22.md)
  and [odd NNLO cuts](../../../../../scripts/lean/n4lo_x40/dis/charge/odd_x22/x22.md)
  give all three $x_{22}$ for each detector.

The original matching files retain all five $[a^3\epsilon]X$ symbols for
diagnostics. Each enters with the color projection of $\beta_0 x_{31}$.
The [even assembly](../../../n4lo_x31/charge/even_x31.json) fixes all
six slopes. The [odd assembly](../../../n4lo_x31/charge/odd_x31.json)
also fixes all six slopes. A second Wolfram calculation reconstructs
the bare coupling and axial renormalization from their RG equations and
verifies all 12 physical odd coefficients. It shares the cut integrals
and the critical kernel.

## Replay

Run from the checkout root with Python 3.12, SymPy and Wolfram 15.
Use the existing DIS environment with python-flint for the scalar replay.

~~~sh
set -eu
s=scripts/lean/n4lo_x40/dis
v=results/lean/n4lo_x40/dis/charge
w=$(mktemp -d)
python3 -B "$s/charge/even.py" "$v/B4.json" > "$w/even.json"
python3 -B "$s/charge/odd.py" "$v/V4.json" > "$w/odd.json"
cmp "$w/even.json" "$v/even.json"
cmp "$w/odd.json" "$v/odd.json"
python3 -B "$s/charge/check_charge.py"

# Reconstruct the two bare files from the saved scalar fields.
cp "$v/reductions/"*.gz "$w/"
python3 -B "$s/weighted/charge_tasks.py" --assemble "$w"
for name in B4 V4; do cmp "$w/$name.json" "$v/$name.json"; done
~~~

For a fresh calculation of the 30 lower sums and nine FORCER checks,
including the Ward projection, use a new empty directory. The graph
builder checks the parent hashes and the solver pins the decompressed
table digests. The following commands also emit the ordered Slurm
manifest for the [weighted solver](../weighted/README.md).

~~~sh
w=$(mktemp -d)
src=$PWD/$s
(cd "$w" && python3 -B "$src/charge/graphs.py" 1 2 3 4)
for n in 1 2 3 4; do cmp <(gzip -dc "$w/$n.json.gz") <(gzip -dc "$v/$n.json.gz"); done
export DIS_GLUE="$w/glue" DIS_PLAIN="$w/plain"
g++ -O3 -std=c++17 "$s/colors/glue.cpp" -o "$DIS_GLUE"
g++ -O3 -std=c++17 "$s/spin.cpp" -o "$DIS_PLAIN"
python3 -B "$s/charge/moments.py" "$w"
for name in B V W controls nf2; do cmp "$w/$name.json" "$v/$name.json"; done
python3 -B "$s/weighted/charge_tasks.py" "$w/tasks.tsv"
~~~
