# EC_N4LO

This repository contains the one-point energy detector calculation for a massless vector current. It includes the physical cuts for $X_{31}$ and the forward spin-two DIS calculation of $X_{40}$. The DIS amplitudes and stress-tensor correlator provide two ways to compute the same critical coefficient. They share scalar integrals and the conformal interpretation.

The expansion uses $a=\alpha_s^{\overline{\mathrm{MS}}}(Q)/(4\pi)$, $d=4-2\epsilon$ and $f=T_F n_f$. The coefficient $X_{ij}$ multiplies $a^i\epsilon^j$ in $X=1-(3-2\epsilon)L/R$. The fourth-order energy coefficient is $A_4=-X_{40}/2$.

## Results

| Quantity | Status and data |
|---|---|
| $X_{31}$ | [All seven color projections](results/lean/n4lo_x31/README.md) and [exact cut sums](results/lean/n4lo_x31/X31.json) |
| $[C_F f^3]X_{40}$ | [Leading flavor](results/lean/n4lo_x40/README.md), $6414.139249874387$ |
| $[C_F^4]X_{40}$ | [All 99 families](results/lean/n4lo_x40/dis/README.md#four-loop-pure-color), $154.355322208605$. Both detector coefficients agree exactly with the [JTJ reference](results/lean/n4lo_cf4/physics/finite/run1650.json). |
| $[C_F^3 C_A]X_{40}$ | [All 103 families](results/lean/n4lo_x40/dis/colors/README.md), $-6954.865648456987$. The critical coefficient is $-2638.397742190636$. The JTJ comparison remains open. |
| $C_F^2 C_A^2$, $C_F C_A^3$, $d_F^{abcd}d_A^{abcd}/N_F$ | [Exchange sums and interaction inputs](results/lean/n4lo_x40/dis/colors/README.md#four-loop-inputs). The interaction reductions are in progress. |

The [critical-to-physical shifts](results/lean/n4lo_x40/SHIFTS.md) use lower-order detector coefficients. The $C_F^3 C_A$ conversion inherits the [six-row endpoint assumption](results/lean/n4lo_x31/tagged/README.md#small-x-projection-and-its-checks) in $X_{31}$. Its critical result is independent of that assumption. The [direct four-loop cut calculations](results/lean/n4lo_x40/README.md) include partial contributions, with their coverage stated separately.

## Replay from compact inputs

Use Python 3.12 with [the tested packages](requirements.txt). The following checks run from the checkout root without the original working directory, external master tables or a Slurm connection.

~~~bash
set -euo pipefail
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
s=scripts/lean/n4lo_x40
r=results/lean/n4lo_x40
python -B scripts/lean/n4lo_x31/colors.py
python -IB "$s/leading.py" | cmp - "$r/Ffff.json"
python -IB "$s/shifts.py" | cmp - "$r/shifts.json"
python -B "$s/dis/crosscheck.py" "$r/dis" "$r/dis/mixing/mixing.json"
d="$r/dis/colors/adjoint"
python -B "$s/dis/colors/mixing/assemble.py" "$r/dis/raw.json" "$d/raw.json" | cmp - "$d/coefficient.json"
python -B "$s/dis/colors/mixing/check.py" "$d/raw.json" "$d/coefficient.json"
~~~

For the $C_F^4$ family checks and exact JTJ comparison, set `DIS_FORCER` to the FORCER checkout containing `forcer/notation.h` and run

~~~bash
python -B "$s/dis/crosscheck.py" "$r/dis" "$r/dis/mixing/mixing.json" results/lean/n4lo_cf4/physics/finite/run1650.json
~~~

## Working on the calculation

- [X31 code](scripts/lean/n4lo_x31) and [original task](tasks/lean/N4LO_X31.md). Rebuilding the master sums uses the external tables listed in the [catalog](results/lean/n4lo_x31/catalog/README.md).
- [X40 code](scripts/lean/n4lo_x40) and [matching plan](docs/one_point_ec_n4lo_plan.tex). The [weighted solver](results/lean/n4lo_x40/dis/weighted/README.md) includes the build, array IDs and collection commands. A native build uses a C++20 compiler and libzstd. Direct comparisons also use FORM and FORCER.
- [Spin-two mixing](results/lean/n4lo_x40/dis/colors/mixing/higher.md) and [quartic projection](results/lean/n4lo_x40/dis/colors/mixing/quartic.md). Set `WOLFRAM_KERNEL` for the Wolfram 15 calculation and `DIS_FORM` for the FORM executable if installed outside the defaults under `~/programs`.

The directory layout preserves relative imports from the original conformal-bridge project. Only the shared solver and inputs needed here are included from the five-loop work. Historical logs and site-specific paths in the notes describe the original runs. Keep large solver databases, generated routes, binaries and live returns under `local/` or in external scratch space.
