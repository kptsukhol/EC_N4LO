# Finite N⁴LO shifts

[shifts.json](shifts.json) gives the lower-order terms for two separate
ways of computing $X_{40}$. Use $d=4-2\epsilon$, $a=\alpha_s(Q)/(4\pi)$
in MS-bar and the full dimensional Born rate. The [third-order notation](../n4lo_x31/README.md)
uses $F=C_F$, $A=C_A$, $f=T_F n_f$ and
$S=d^{abc}d^{abc}(\operatorname{tr}Q)^2/[N_c\operatorname{tr}(Q^2)]$.
QFA and QFF are $d_F^{abcd}d_A^{abcd}/N_c$ and
$n_f d_F^{abcd}d_F^{abcd}/N_c$ with averaged symmetric traces. Both
shifts vanish for any new invariant absent at lower orders.
Entries using the affected third-order cuts inherit the
[six-row endpoint assumption](../n4lo_x31/tagged/README.md#small-x-projection-and-its-checks).
The leading-flavor Mellin calculation is independent of these rows.

## Direct cuts

Write $B_n$ for the bare measured longitudinal numerator, $L$ for its
coupling-renormalized value and $\ell=L/R$ for the ratio to the total rate.
With $z_i$ the coefficients of the MS-bar coupling replacement in the
[order-four plan](../../../docs/one_point_ec_n4lo_plan.tex#L138-L159),

$$
L_4-B_4=3z_1 B_3+(2z_2+z_1^2)B_2+z_3 B_1 .
$$

The file records every counterterm from the triple pole through the
finite term. These come from the saved $B_1,B_2,B_3$ through
$\epsilon^3,\epsilon^2,\epsilon$ respectively. The code checks the same
terms using renormalized lower orders. In JSON expressions z2, z3 and
z5 denote zeta values.

For the finite rate, the Euclidean Adler coefficient is
$g_3+\beta_1p_1+2\beta_0p_2$ in the [normalized current conventions](../soft_nnnlo_other_colors/analytic_inputs.json).
With $L=\log(\mu^2/(-q^2))$, the order-three double logarithm has
coefficient $\beta_0^2g_1$. Its contour average supplies
$-2\zeta_2\beta_0^2g_1$. Add the [first singlet term](../soft_nnnlo_singlet_prepare/analytic_inputs.json)
$S(11/3-8\zeta_3)$. The independent critical current coefficients obey
$v_3^*=R_{30}-\beta_0R_{21}-\beta_1 R_{11}+\beta_0^2R_{12}$ in every column.

$$
\ell_{40}-L_{40}=-\ell_{30}R_{10}-\ell_{20}R_{20}-L_{10}R_{30}.
$$

After cancellation of all renormalized poles, add the entry
**X40_plus_3B40** to $-3 B_{40}$. The shifts alone cannot demonstrate
that cancellation or determine a missing bare integral.

## Critical matching

The separate entry **X40_minus_rho4** is

$$
\beta_0 X_{31}+\beta_1 X_{21}+\beta_2 X_{11}
-\beta_0^2 X_{22}-2\beta_0\beta_1 X_{12}+\beta_0^3 X_{13}.
$$

This follows from evaluating the known lower-order terms of $X$ at
$\epsilon_*=-\beta_0 a-\beta_1a^2-\beta_2a^3$. The script checks the
substitution against the [preparatory algebra](../n4lo_prepare/analytic_inputs.json).
Add this entry only to the independently calculated critical ratio
$\rho_4$. The four-dimensional energy coefficient is $A_4=-X_{40}/2$.

## Replay

Run from the checkout root with SymPy.

~~~sh
python3 -IB scripts/lean/n4lo_x40/shifts.py | diff - results/lean/n4lo_x40/shifts.json
~~~
