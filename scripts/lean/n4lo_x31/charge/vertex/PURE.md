# Bare pure-glue non-singlet three-loop vertex

The graph sources and normalization are described in [README.md](README.md). The additional sectors use the same scalar basis and the same master maps as the fermionic reductions. Each row of the three `*.integrated.json` files is a separate generic-dimensional IBP result, with the source numerator signs and reflection multiplicities retained. A shared reduction covers both the detector and the vector numerator. `repair.py` separates unresolved cross-family right-hand sides from remaining dotted or tensor masters. Most closure sectors use raised seeds. The seven v036 sectors in `repair.jobs` use the actual target rank and dot count plus the low-rank dot window. Every resulting right-hand side is checked recursively. Each final master must match a published undotted scalar integral by a determinant-one change of variables, allowing orientation reversals. The expansion depth follows from the valuation of the combined master weight.

The colors are labeled FFF, FFA and FAA, in order of increasing powers of the adjoint Casimir. All results are bare and normalized to their own full dimensional Born factors. The corresponding output files are cumulative. The final file includes the three spacelike pairs in `totals`, the timelike cut in `VVV` and a separate hard ratio check in `hard`. The crossed lower product in `odd-vertex/cross.json` enters once.

$$
B_{\rm VVV}=\cos(3\pi\epsilon)(V_3+D_3)+\cos(\pi\epsilon)(V_1D_2+V_2D_1).
$$

## Independent checks

The vector comparison uses the [three-loop form-factor supplement](https://arxiv.org/abs/1010.4478). The detector check uses [the non-singlet axial form-factor supplement](https://arxiv.org/abs/2612.16530) after the reduction. The detector and Larin projections differ by a tensor structure of evanescent multiplicity. In terms of the coupling renormalization factor and the published axial factor, form

$$
R(a)=Z_{\rm ns}(a)\frac{D(a Z_a)-L(a Z_a)}{V(a Z_a)}.
$$

The ratio should start at order $\epsilon$ at each coupling order. At three loops this checks every pole and the constant in the independently integrated detector. The finite transverse ratio is $h=-3[\epsilon^1]R_3$, since $w=-\epsilon(1-2\epsilon)/3$. The coefficient $[\epsilon^1]R_3$ requires both one-loop projections through $\epsilon^5$ and both two-loop projections through $\epsilon^3$. These checks never enter the integrand, master weights or bare detector.

## Replay

Use a writable scratch directory with the same software, Python path and master file as the fermion-loop replay. Place the vector `bareFq3loop.out` in an auxiliary directory with `anc/F_ns_bare_{1,2,3}.m`, `anc/Z_a.m` and `anc/Z_ns.m` from the axial supplement. The scripts check all six input digests. Set the following paths.

~~~sh
lib=$EC_HOME/scripts/lean/n4lo_x31/charge/vertex
out=$EC_HOME/results/lean/n4lo_x31/charge/vertex
src=$EC_HOME/scripts/lean/n4lo_x40
export PYTHONPATH="$src/vvvr30:$src/dis:${PYTHONPATH:-}"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
data=$PWD/source
bare=$PWD/auxiliary/bareFq3loop.out
python3 -B "$lib/replay.py" "$data"
~~~

To replay the archived master integrals and all checks, point `pure` at the result folder containing `chords.integrated.json`. The optional `--until FFF` and `--until FFA` stop after the first one or two colors.

~~~sh
pure=$out/pure
python3 -B "$lib/pure_sum.py" "$data" "$out/integrated.json" "$bare" \
   "$lib/../odd-vertex/cross.json" "$pure" --replay
~~~

To check the six spacelike series with Wolfram 15, use the archived
rational IBP weights and the original master table. This check expands
the scalar series and the common normalization independently of the
Python integration. It then tests the three finite hard coefficients,
the leading-color combination and both timelike phases using the
lower amplitudes. It shares the underlying IBP weights.

~~~sh
WolframKernel -noprompt -script "$lib/check_vertex.wls" "$bare" /tmp/x31-tagged/values-4l.m
~~~

To repeat the Kira reductions for the additional 61 rows, run the following in fresh scratch. The driver uses up to three guarded workers of 7 GiB virtual memory each. Relaunching it after interruption reuses completed projects and Kira checkpoints. For an independent repetition of the first 23 rows use `resume.sh` and pass the resulting `integrated.json` explicitly as the third argument.

~~~sh
bash "$lib/resume_pure.sh" "$data" "$bare"
~~~
