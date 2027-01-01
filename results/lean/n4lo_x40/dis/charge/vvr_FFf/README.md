# Three-parton cut of the parity-even charge moment at C_F² T_F n_f

The VVR row of `series.wl` runs from ε⁻⁶ through ε¹. It is the bare two-loop amplitude interfering with the tree in the longitudinal numerator L_Q normalized to the full d-dimensional Born rate. The coupling is α_s/(4π), μ²=Q²=1 and d=4−2ε. Both loops are on one side of the cut, hence the cosine of 2πε. Other multiplicities, coupling replacement and division by the inclusive rate are separate.

Under the integrated quark and antiquark reflection each normalized charge may be set to 1/2, so the two energy weights x_i/2 are replaced by 1/2. The gluon carries zero charge. The projector therefore multiplies each retained energy row by 1/x_i before regrouping. The 12 nonzero tagged interference rows use all 615 fixed-kinematics targets already present in the energy calculation. The extra 1/x_i changes the external scalar weight. The internal loop reductions are unchanged. We check the tag from the permutation of the external basis against the denominator from the map. Current insertions at either end are included. The eight unchanged Ward rows are only a check of the shared energy reduction.

The canonical PA and NA integrations each use six relative ε orders. Their poles at ε⁻⁴ cancel, and NB and PE vanish. The GPL reduction is checked numerically to a tolerance of 10⁻⁴³. The independent helicity projection weights the three tags by (1,1,0)/x_i². Summed over permutations of (9,10,11)/30 at fixed kinematics, it agrees through ε¹ to an absolute residual of 1.03 × 10⁻⁵⁸ in `comparison.wl`. This checks the amplitude and projection at one orbit. It does not independently integrate the simplex.

## Replay

Use Wolfram 15 and set EC_HOME to the checkout, defaulting to ~/EC_N4LO. Run the scripts from an empty writable scratch directory with CPU set to an available logical core. One kernel runs at a time with a 4.1 GB virtual address limit.

* `bash /path/to/replay.sh` integrates the four stored scalar rows using the existing EC_COLOR master cache. To rebuild the canonical boundaries, pass the arXiv:1910.07522v1 source archive as the sole argument, as in the energy vvr_color_integration replay.
* `bash /path/to/run.sh` projects the tagged interference rows and integrates them. It needs the local energy caches EC_BASE (default /tmp/x31-vvr) and EC_COLOR (default /tmp/x31-vvrcolor), including the fs and fsclose reductions. The script prints the fresh work directory.
* `bash /path/to/verify.sh WORK` uses that directory and the cached independent helicity and fixed-kinematics tables to repeat the comparison. Use a fresh WORK from run.sh for each invocation.

The comparison used the local caches. A second run rebuilt the canonical boundaries from the original arXiv:1910.07522v1 source archive and reproduced series.wl byte for byte.
