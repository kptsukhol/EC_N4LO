# Parity-odd connected two-gluon VRR, pure color structures

The FFF, FFA and FAA rows multiply $C_F^3,C_F^2C_A,C_F C_A^2$ in
the bare one-loop × tree four-body contribution to the charge dipole.
Use $a=\alpha_s/(4\pi)$, $q^2=1$, $d=4-2\epsilon$,
$\mathrm{tr}(1)=4$. The closed fermion-loop FAf source, four-fermion
interference, other cuts and renormalization enter separately.

## Source

Use the complete EC_N4LO `vrr_gluon/adjoint.py` inventory with
1082 diagram products per tag, including cubic, quartic, bubble and
ghost terms. Recompute the color traces with FORM before selecting the
1012 nonzero products. The signs, $2\operatorname{Re}$ and two-gluon
Bose and ghost factors are included in each coefficient $c$.
Recompute the routing for each signed primary tag and require the original
ID, momentum permutation, loop transformation and color factor to agree
with `adjoint_routing.json.xz`. Every original numerator is recalculated
with both orientations of the parity-odd charge insertion. Gluons and
ghosts are uncharged. A tagged closed current loop would have a separate
flavor trace outside the connected projection.

For charge sign $Q_i=(+1,-1)$ and $x_i=2q\cdot p_i$, let
$V=\gamma^\mu$ and
$G_i=(\not q\gamma^\mu\not p_i-\not p_i\gamma^\mu\not q)/2$.
The spin polynomial is proportional to
$c Q_i(G_{i,L}V_R-V_LG_{i,R})/4$. The minus is conjugation of
the three-form on the reversed right chain. One factor $1/2$ averages
the two insertions, the other comes from the signed VA Born divisor
$4(d-2)$ combined with $1/(q\cdot p_i)$. Each of the four Clifford
words has coefficient $\pm cQ_i/8$. The collector inserts one $1/x_i$,
leaving the usual $1/(d-2)$ and timelike VRR integration measure to
the scalar assembly. The gluonic loop vertices already use index
`e`, so the current uses the reserved Lorentz index `w`.

## Checks and replay

The pilot spans all 14 diagram classes for a total of 46 tagged
products and 184 Clifford words. It checks both current placements
against explicit six-term antisymmetrization in $d=4,6$, using a
generic loop momentum and the inverse routing. The maximum scaled
error was $4.33\times10^{-15}$. The full collection reconstructs
the grouped polynomials with exact rational arithmetic from individual
spin traces, keeping tags and orientations separate until the checks.
All routing hashes are verified against the regenerated inputs.

Run with FORM, python-flint, NumPy, SymPy and the EC_N4LO checkout.
Use a fresh working folder. The 40 production batches can resume from
completed packets by rerunning with the same output paths.
The local batch guard uses the X40 cgroup checks, a separate launcher
lock, a 20 GiB launch threshold and a 5 GiB stop threshold. Production
uses up to seven workers each limited to 720 MiB address space.

```sh
set -eu
export EC_N4LO=$HOME/EC_N4LO
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
w=$(mktemp -d)
python3 -B odd_vrr.py "$w/pilot" --pilot
python3 -B run_full.py "$w/run" "$w/pilot"
python3 -B collect.py "$w/pilot" --pilot
python3 -B collect.py "$w/run"
```

The files `OGFFF.json`, `OGFFA.json`, and `OGFAA.json` use the
`Sectors(4).collect()` format. Each sector includes the denominator
basis, powers, additional scalar products and exact coefficients.

## Completed source

| Color | Denominator groups | Sectors | Terms | Reflections using relabeling | Distinct orientations | Gram multiples at d=4 |
|---|---:|---:|---:|---:|---:|---:|
| FFF | 138 | 632 | 11359 | 68 | 256 | 78 |
| FFA | 188 | 770 | 14560 | 66 | 358 | 122 |
| FAA | 153 | 762 | 13256 | 0 | 278 | 84 |

All 8096 spin products were recombined exactly before sector projection.
For each denominator group the signed tag difference vanishes at
generic $d$ either directly or after averaging permutations and loop shifts
preserving the denominator and marked particle. Reflections count the
two orientations separately. The difference between left and right
three-form insertions was then tested separately for each tag.
At $d=4$ the residuals either vanish as polynomials or are multiples
of $\det(2p_i\cdot p_j)$ for $p_1,p_2,p_3,p_4,\ell$.
The latter determinant vanishes for four-dimensional momenta.
The full $d$-dimensional spin polynomials and both orientations
are retained in the actual reduction. These sector inputs still
require IBP reduction and integration.

The separate [fermion-loop source](fermion.md) supplies OGFAf.
