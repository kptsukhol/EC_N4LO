# Charged-current parity-even one-loop × tree gluon cut

Use the four-parton source in `results/lean/n4lo_x31/vrr_gluon/`
including its ghost cuts, color factors, $2\operatorname{Re}$ and $1/2!$.
Let $x_i=2q\cdot p_i$ at $q^2=1$. The polarization projector gives
$4p_i^\mu p_i^\nu/x_i^2$. For energy, the weight $x_i/2$ gave $2/x_i$.
For charge flow in a massless $A\bar B$ event, initial weights are
$(Q_A,-Q_B,0,0)/(Q_A-Q_B)$. Reflection exchanges the two primary terms.
Their average gives weights $(1,1,0,0)/2$, hence $2/x_i^2$ on each primary.
The factor two cancels against the two in the dimensional Born trace
$2(d-2)$. The existing scalar assembly still divides by $d-2$.

The script reads the FORM spin polynomials **before** summing tags, uses
the original tag in the routing map and verifies every summed energy
polynomial at generic $d$. Across 28 FFF, 90 FFA and 64 FAA denominator
groups the original sums mix primary and gluon tags. Reflection holds
identically in every primary pair except 15 FFF and 14 FFA groups. For
each exception the code finds a unit-Jacobian transformation preserving
the full denominator list including powers and $x_1$, under which the
difference of the two primary polynomials changes sign. The reflection
argument therefore holds for the integrated cut before any IBP reduction.
A closed current loop carrying just one off-diagonal flavor generator has
zero trace. The four-quark state is separate.

Run at the checkout root with python-flint and SymPy. Use the ungrouped
FORM outputs of the existing energy scripts, or regenerate them in fresh
scratch as below.

```sh
s=scripts/lean/n4lo_x31/vrr_gluon
cache=$(mktemp -d)
out=$(mktemp -d)
python3 -B "$s/flavor.py" "$cache"
python3 -B "$s/adjoint.py" "$cache"
python3 -B scripts/lean/n4lo_x31/charge/vrr/gluon.py "$cache" "$out"
```

| Source | Groups | Scalar targets |
|---|---:|---:|
| GFFF | 881 | 5675 |
| GFFA | 1088 | 7554 |
| GFAA | 987 | 6090 |
| GFAf | 77 | 315 |
