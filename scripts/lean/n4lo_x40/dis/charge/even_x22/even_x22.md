# Parity-even NNLO charge moment through epsilon squared

For $a=\alpha_s/(4\pi)$, $f=T_Fn_f$, $\mu=Q$, $d=4-2\epsilon$,
use the full dimensional Born divisor and normalize the charge to
$Q_A-Q_B$ for a massless $A\bar B$ source. The coefficients of
$a^2\epsilon^2$ in $X=1-(3-2\epsilon)L/R$ are

$$
\begin{aligned}
x_{22}^{FF}&=13631/4-741\zeta_2-624\zeta_3+96\zeta_2\zeta_3-1400\zeta_4+528\zeta_5,\\
x_{22}^{FA}&=-22784/3+6001\zeta_2/3+4378\zeta_3/3-384\zeta_2\zeta_3+764\zeta_4-888\zeta_5,\\
x_{22}^{Ff}&=7978/3-1796\zeta_2/3-440\zeta_3/3.
\end{aligned}
$$

The separate cut, coupling, and inclusive-normalization terms are in
`even_x22.json`. The fourth-order shift uses $-\beta_0^2 x_{22}$.

## Calculation and checks

`source.json` contains the exact-dimensional charge reductions and hashes
of the original files in one-point-ec-conformal-bridge. The FF and FA
four-particle cuts retain the connected identical-quark exchange with its
original multiplicity. The physical masters B, C, E, Z in the same
full-Born convention come from `results/lean/n4lo_x31/lower/B2.json`.
The charge coefficients start at epsilon powers −3, 1, 0, 1 respectively
or later, so the checked depths 5, 1, 2, 1 suffice. The physical phase
volume is already included. The Ff gamma product is expanded directly.

For RV the exact-dimensional charge kernels multiply the unit bubble,
the $x^{-\epsilon}$ bubble, and the six-dimensional box with
$x=s_{12},y=s_{13},z=1-x-y$. The quark and antiquark charge tags can be
averaged under $y\leftrightarrow z$. The expansion uses the weight-four
box and GPL recurrence of `scripts/lean/n4lo_x31/lower/rv.py` with the
charge coefficients. Weight-five Euler sums reduce algebraically.
The coefficients of the formal endpoint divergence vanish after
$\zeta_2^2=5\zeta_4/2$. The integrated `rv_raw.json` excludes the real
timelike loop prefactor
$4e^{2\gamma_E\epsilon}\Gamma(1+\epsilon)\Gamma(1-\epsilon)
\cos(\pi\epsilon)/\Gamma(1-2\epsilon)$.
A separate tanh-sinh integration of the Feynman-parameter box and bubbles
at step 0.03 agrees with the new RV coefficients within $2.3\times10^{-13}$
in FF and $1.2\times10^{-13}$ in FA. This checks the integration, sharing
the scalar coefficients.

The longitudinal two-particle term vanishes. Form
$L_2^R=RR+RV-\beta_0 L_1/\epsilon$ and
$X_2=-(3-2\epsilon)(L_2^R-L_1R_1)$. The latter product contributes only
to FF. The inclusive real and virtual terms use the dimensional rate
formulas from `scripts/lean/w_charge_even/detector_nnlo/assembly/forward.py`.
All poles cancel. The separate FF and FA cuts reproduce all prior powers
through epsilon, and Ff agrees with the direct timelike chain at epsilon squared.

## Replay

With this directory as the starting point, compact assembly is standalone
with Wolfram 15. Full integration also uses the EC_N4LO GPL library,
SymPy, NumPy and mpmath. Replace the two paths if needed.

```sh
set -eu
src=$PWD
export RV_EXACT_REPO=$HOME/EC_N4LO
wk=$HOME/programs/WolframEngine/15.0/Executables/WolframKernel
cd "$(mktemp -d)"
cp "$src/source.json" "$src/rv_raw.json" .
"$wk" -noprompt -script "$src/assemble.wls"
cmp even_x22.json "$src/even_x22.json"

# Optional full replay starting at the charge scalar reductions
"$wk" -noprompt -script "$src/coefficients.wls"
python3 -B "$src/rv.py" FF
python3 -B "$src/rv.py" FA
python3 -B "$src/reduce.py"
cmp rv_raw.json "$src/rv_raw.json"
python3 -B "$src/check.py"
```
