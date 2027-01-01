# Parity-even charge flow from the spin-one DIS moment

Use a massless flavor-changing vector source producing $A\bar B$ and divide
by $Q_A-Q_B\ne0$ and the inclusive rate. This projects the flavor
commutator. Reversing the fermion line removes the symmetric flavor
structure. For a neutral source this normalization is undefined. Use
$d=4-2\epsilon$, $a=\alpha_s/(4\pi)$, $\mu^2=Q^2$, $f=T_F n_f$.

The conserved non-singlet vector current has no anomalous dimension.
Project the forward OPE onto its spin-one coefficient with the source
indices transverse to $q$. Divide the trace by the full $d-1$ and by its
fermion tree value. This gives the unpolarized Bjorken coefficient $B$ of
$F_1$ with unit Born term. At first order in the target momentum the
second transverse tensor, proportional to $p_\perp^\mu p_\perp^\nu$, is
absent. The Adler moment of $F_2$ fixes the Ward normalization.

In a CFT, the parity-even conserved three-current structures can be
spanned by a complex scalar and a Dirac fermion. Normalize each by its
own current two-point coefficient. The Ward identity fixes the two
weights to sum to one. They enter the spin-one OPE and the inclusive
normalized detector with identical weights, since both divide by the
same two-point coefficient. The transverse DIS projection gives $B=0$
on the scalar (each transverse vertex is proportional to $p_\perp$,
and the seagull is crossing even) and $B=1$ on the fermion. For the
detector, the scalar pair has purely longitudinal polarization and the
fermion pair purely transverse polarization. Thus for $X=1-(d-1)L/R$
these templates give $2-d$ and $1$ respectively. It follows that

$$
 \rho=X(a,\epsilon_*)=1+(3-2\epsilon_*)[B(a,\epsilon_*)-1],
 \qquad \epsilon_*=-\beta_0a-\beta_1a^2-\beta_2a^3+\cdots .
$$

The angular coefficient in four dimensions is $a_Q=-3X(a,0)/2$.
Write $x_{ij}=[a^i\epsilon^j]X(a,\epsilon)$ for the **timelike**
coefficients. The shifts $X_n-\rho_n$ are

$$
 \begin{aligned}
 \Delta_2&=\beta_0 x_{11},\\
 \Delta_3&=\beta_0 x_{21}+\beta_1 x_{11}-\beta_0^2 x_{12},\\
 \Delta_4&=\beta_0 x_{31}+\beta_1 x_{21}+\beta_2 x_{11}
 -\beta_0^2 x_{22}-2\beta_0\beta_1x_{12}+\beta_0^3x_{13}.
 \end{aligned}
$$

At fourth order the $F^4,QFA,QFF$ shifts vanish. For $Ff^3$ we use
$x_{13}[F],x_{22}[Ff],x_{31}[Fff]$ from the independent timelike chain.
The [NNLO charge cuts](../../../../../scripts/lean/n4lo_x40/dis/charge/even_x22/even_x22.md)
give $x_{22}$ for all three colors. The intermediate file retains five explicit $x_{31}$ symbols
in X_formula and aQ_formula. [Timelike integration](../../../n4lo_x31/charge/even_x31.json)
fixes them all. For SU(3), set $F=4/3$, $A=3$, $f=n_f/2$,
$QFA=5/2$ and $QFF=5n_f/36$. The [physical coefficients](physical_even.json)
then give

$$
[({\alpha_s}/{\pi})^4] X =
 -8071.92447469 + 1749.96487810 n_f -106.50729515 n_f^2 + 1.77810374713 n_f^3 .
$$

This polynomial divides $X_{40}$ by $4^4$. At $n_f=5$ the result is
$-1762.51949467$. Multiply by $-3/2$ for the angular coefficient $a_Q$.


The coefficients of FFFA, FFAA, FAAA under physical_beta0_zero use the
formal substitution $f=11 A/4$ after matching, with both quartic tensors
left separate. The $x_{31}$ terms cancel in these three combinations. The
epsilon coefficients of DIS and the timelike cut slopes differ.

## Replay and checks

From the checkout root run `python3 -B scripts/lean/n4lo_x40/dis/charge/even.py results/lean/n4lo_x40/dis/charge/B4.json` with SymPy. Input rows are
bare Born-normalized Laurent strings in `ep`, `z2` through `z7`, with
`**` for powers, keyed by color. Omit the tree term. Supply orders 1,2,3,4
through epsilon powers 3,2,1,0 respectively. The script includes MS
coupling subtraction, checks the required lower rows and poles, and
returns the renormalized DIS coefficients, critical detector and physical
results. The highest explicit power is treated as the input precision.

The compact reference file records paths and hashes relative to the
one-point-ec-conformal-bridge checkout. Its detector inputs come from
the cut and NNLO detector assemblies, with the three additional slopes
from `even_chain.json`. Soft critical and physical results through N3LO
and the direct fourth-order chain result are used only for comparison
after assembling the detector. The physical checks share lower cut
inputs with those calculations.

Independent checks of $B(a,0)$ use
[Eq. (5) of hep-ph/0207261](https://arxiv.org/pdf/hep-ph/0207261#page=3)
at maximal flavor power and
[Eq. (6.14) of arXiv:1605.05541](https://arxiv.org/pdf/1605.05541#page=31)
for SU(3). For the latter, substitute $F=4/3,A=3,f=n_f/2,QFA=5/2,
QFF=5n_f/36$ and divide order $n$ by $4^n$ for $\alpha_s/\pi$.
Compare each complete power of $n_f$ to the published rounding precision.
This specialization tests linear combinations of general-color results.

At fourth order the individual SU(3) $n_f^2$ coefficient differs from
the decimal in Eq. (6.14). The [full check](README.md#what-was-computed)
includes both published fixed-flavor values and the independent FORCER reduction.
