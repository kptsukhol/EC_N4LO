# EC_N4LO

This repository contains the one-point energy detector calculation for a massless vector current. It includes the physical cuts for $X_{31}$ and the forward spin-two DIS calculation of $X_{40}$. The DIS amplitudes and stress-tensor correlator provide two ways to compute the same critical coefficient. They share scalar integrals and the conformal interpretation.

The expansion uses $a=\alpha_s^{\overline{\mathrm{MS}}}(Q)/(4\pi)$, $d=4-2\epsilon$ and $f=T_F n_f$. The coefficient $X_{ij}$ multiplies $a^i\epsilon^j$ in $X=1-(3-2\epsilon)L/R$. The fourth-order energy coefficient is $A_4=-X_{40}/2$.

## Charge flow

The [spin-one DIS calculation](results/lean/n4lo_x40/dis/charge/README.md)
gives all 12 connected fourth-order critical color coefficients for each
of the [parity-even charged current](results/lean/n4lo_x40/dis/charge/even.json)
and [parity-odd vector–axial dipole](results/lean/n4lo_x40/dis/charge/odd.json).
The [timelike cuts](results/lean/n4lo_x31/charge/README.md) give
[all 12 physical even coefficients](results/lean/n4lo_x40/dis/charge/physical_even.json)
and [six physical odd coefficients](results/lean/n4lo_x40/dis/charge/physical_odd.json).
The latter also admit three further linear combinations at $\beta_0=0$.
See the [phase check](results/lean/n4lo_x40/dis/charge/phase.md) for the
Hermitian dipole and the cut notes for the endpoint assumptions.

## Results

The [third-order cut calculation](results/lean/n4lo_x31/README.md) gives [all seven projections of $X_{31}$](results/lean/n4lo_x31/X31.json).
The [exact fourth-order results](results/lean/n4lo_x40/dis/X40.json) cover **all 15 color channels**. The table gives the critical coefficient $\rho_4$ and its physical value $X_{40}$ after matching, rounded to six decimals. Click a color for both longitudinal Wilson coefficients and the subtraction checks.

Use $F=C_F$, $A=C_A$, $f=T_F n_f$, $S=d^{abc}d^{abc}(\operatorname{tr}Q)^2/(N_F\operatorname{tr}Q^2)$, $QFA=d_F^{abcd}d_A^{abcd}/N_F$ and $QFF=n_f d_F^{abcd}d_F^{abcd}/N_F$.

| Color | $\rho_4$ | $X_{40}$ | $A_4$ |
|---|---:|---:|---:|
| [FFFF](results/lean/n4lo_x40/dis/coefficient.json) | 154.355322 | 154.355322 | -77.177661 |
| [FFFA](results/lean/n4lo_x40/dis/colors/adjoint/coefficient.json) | -2638.397742 | -6954.865648 | 3477.432824 |
| [FFAA](results/lean/n4lo_x40/dis/colors/full/FFAA/coefficient.json) | 3672.070680 | 45071.097337 | -22535.548669 |
| [FAAA](results/lean/n4lo_x40/dis/colors/full/FAAA/coefficient.json) | -1121.992489 | -106649.373021 | 53324.686510 |
| [FFFf](results/lean/n4lo_x40/dis/colors/full/FFFf/coefficient.json) | 2267.699742 | 2352.657999 | -1176.329000 |
| [FFAf](results/lean/n4lo_x40/dis/colors/full/FFAf/coefficient.json) | -3816.307007 | -29117.462048 | 14558.731024 |
| [FAAf](results/lean/n4lo_x40/dis/colors/full/FAAf/coefficient.json) | 1992.379342 | 138416.596497 | -69208.298249 |
| [FFff](results/lean/n4lo_x40/dis/colors/full/FFff/coefficient.json) | 204.646150 | 3122.703716 | -1561.351858 |
| [FAff](results/lean/n4lo_x40/dis/colors/full/FAff/coefficient.json) | -397.408782 | -53898.226298 | 26949.113149 |
| [Ffff](results/lean/n4lo_x40/dis/colors/full/Ffff/coefficient.json) | -31.326933 | 6414.139250 | -3207.069625 |
| [FS](results/lean/n4lo_x40/dis/colors/full/FS/coefficient.json) | -91.349787 | -91.349787 | 45.674894 |
| [AS](results/lean/n4lo_x40/dis/colors/full/AS/coefficient.json) | 48.698843 | 299.143903 | -149.571952 |
| [fS](results/lean/n4lo_x40/dis/colors/full/fS/coefficient.json) | 4.372328 | -86.698603 | 43.349302 |
| [QFA](results/lean/n4lo_x40/dis/colors/full/QFA/coefficient.json) | 499.502957 | 499.502957 | -249.751479 |
| [QFF](results/lean/n4lo_x40/dis/colors/full/QFF/coefficient.json) | -369.035345 | -369.035345 | 184.517672 |

### Massless SU(3) with electromagnetic charges

The [exact SU(3) polynomials](results/lean/n4lo_x40/dis/QCD.json) keep $r_Q=(\operatorname{tr}Q)^2/\operatorname{tr}(Q^2)$ symbolic. Here the active flavors are $u,d,s$, then $c$ and $b$ in order. All entries multiply $(\alpha_s/(4\pi))^4$.

| $n_f$ | $r_Q$ | $\rho_4$ | $X_{40}$ | $A_4$ |
|---:|---:|---:|---:|---:|
| 3 | 0 | 11678.532378 | -1342919.410445 | 671459.705222 |
| 4 | 2/5 | 13812.752049 | -914277.323955 | 457138.661977 |
| 5 | 1/11 | 15105.506723 | -566914.863351 | 283457.431675 |

The two calculations of the SU(3) result agree coefficient by coefficient in $n_f$ and $r_Q$. One substitutes the invariants directly. The other forms the symmetrized generator traces, giving $d^{abc}d^{abc}/N_F=40/9$, $QFA=5/2$ and $QFF=5n_f/36$.

### Checks and scope

The [joint calculation](scripts/lean/n4lo_x40/dis/colors/mixing/full.py) checks both Wilson columns and the critical and physical coefficients against the separate color calculations. A [second assembly](scripts/lean/n4lo_x40/dis/review/full.wls) solves directly for the inverse mixing matrix and contracts with the unnormalized null vector. It shares the bare amplitudes and anomalous dimensions.

The [pure $C_F^4$ result](results/lean/n4lo_x40/dis/README.md#four-loop-pure-color) agrees exactly with the [JTJ calculation](results/lean/n4lo_cf4/physics/finite/run1650.json). The [leading flavor result](results/lean/n4lo_x40/README.md) agrees with the independent Mellin integral. The other four-loop JTJ comparisons remain open.

The [critical-to-physical shifts](results/lean/n4lo_x40/SHIFTS.md) use lower-order detector coefficients. A physical result using an affected $X_{31}$ term inherits the [six-row endpoint assumption](results/lean/n4lo_x31/tagged/README.md#small-x-projection-and-its-checks). The critical results are independent of this assumption. The [direct four-loop cuts](results/lean/n4lo_x40/README.md) cover only the stated subsets.

See the [interaction calculation](results/lean/n4lo_x40/dis/colors/README.md), [flavor calculation](results/lean/n4lo_x40/dis/colors/flavor.md) and [MIT jobs and replay](results/lean/n4lo_x40/dis/weighted/README.md).

To regenerate the table's exact inputs with Wolfram 15, run

~~~bash
set -eo pipefail
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
python3 -B "$s/colors/mixing/full.py" | cmp - "$r/X40.json"
python3 -B "$s/../qcd.py" | cmp - "$r/QCD.json"
"${WOLFRAM_KERNEL:-$HOME/programs/WolframEngine/15.0/Executables/WolframKernel}" -noprompt -script "$s/review/full.wls"
~~~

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
