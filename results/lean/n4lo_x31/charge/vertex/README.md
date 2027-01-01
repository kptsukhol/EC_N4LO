# Connected three-loop quark vertex

The columns V and D are the vector and detector three-form projections divided by their own full dimensional Born traces. These bare coefficients multiply $a_0^3$ with $\mu=Q$ in the MS-bar measure at spacelike momentum. The two-particle timelike cut uses $\cos(3\pi\epsilon)(V+D)$ plus the crossed lower product. No inclusive rate denominator is present.

The source JSON supplies the color factor and orientation multiplicity once per graph, with $f=T_F n_f$. Momentum vectors give $(p_1,p_2,k,l,m)$ coefficients with massless external legs and $2p_1\cdot p_2=1$. Every target uses $\prod_i (D_i+i0)^{-\nu_i}$ with $D_i$ the positive Minkowski momentum square. Negative indices are numerator powers. All 12 indices and the common scalar-product basis remain unchanged through Kira. Both projections share the target union.

`integrated.json` stores each signed graph reduction before color multiplication, the corresponding color sums, the requested Laurent depths and the SHA-256 hashes of the solver exports. Polynomial pairs are numerator and denominator in ascending powers of $d$. `verify.py` checks master changes of variables even without the Kira scratch databases, verifies the graph census and re-evaluates the color sums from the separate graphs.

The three-loop two-cut master maps in `results/lean/n4lo_x40/vvvr30/MASTERS.md` match Zenodo record 15079434, rows 1 through 22. The detector scale has already been fixed and the two-particle phase space in those rows is divided out. For each basis change, both oriented cuts map to $p_1,p_2$ and the loop change has determinant of absolute value one. Only literal non-dotted scalar masters enter. The retained common factor is
$$
e^{3\gamma_E\epsilon}
\left[\frac{\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2}
{\epsilon\,\Gamma(2-2\epsilon)}\right]^3 .
$$
The common timelike phase has been stripped. For a combined coefficient of valuation $v$ at $d=4-2\epsilon$, the normalized master is needed through $\epsilon^{4-v}$. The reader checks the available orders before expanding.

`compare.py` cross-checks the spacelike vector result through $\epsilon^1$ against the auxiliary form factor in `odd-vertex`. The detector projection through the finite term is a separate check. The symbol $h$ in that directory's notation is reported from the difference of the direct detector result and the known terms at $\epsilon^1$. All comparisons happen after the individual form factors have been evaluated. The serial and proper polarization terms also agree with direct products of gamma functions.

## Fermion-loop replay

Use Kira 3.1, Fermat, Python with SymPy, NumPy and python-flint, and the checked `/tmp/x31-tagged/values-4l.m` input described in the tagged replay. Set EC_HOME to the checkout and work in an empty directory. Set `source` to the absolute path of the uncompressed v001–v023 source JSON.

~~~sh
lib=$EC_HOME/scripts/lean/n4lo_x31/charge/vertex
source=$PWD/vertices.json
xz -dc "$EC_HOME/results/lean/n4lo_x31/charge/vertex/vertices.json.xz" > "$source"
bash "$lib/resume.sh" "$source"
~~~

A repeated invocation reuses completed projects under the same inputs. The supervisor guards account headroom at 20 and 5 GiB, using at most three single-threaded Kira workers. No prediction of pole cancellation enters the integral reduction.

The stored 23 graphs have 21,130 distinct targets within their respective families, including scaleless terms. Kira reduced the seven-, eight- and nine-line main sectors in separate groups. The nine-line group required one further right-hand-side integral and the eight-line group required 15 more in six sectors. Nine reflection pairs agree in both projections at generic $d$. The nonzero FFf and FAf transverse coefficients are
$$
 h_{FFf}=50/9+1360\zeta_2/9,\qquad
 h_{FAf}=-29336/81-320\zeta_2/3-32\zeta_3/3.
$$

To replay the saved reductions, set the same environment as in `resume.sh` and run

~~~sh
results=$EC_HOME/results/lean/n4lo_x31/charge/vertex
src=$EC_HOME/scripts/lean/n4lo_x40
export PYTHONPATH="$src/vvvr30:$src/dis:$PYTHONPATH"
python3 -B "$lib/verify.py" "$source" "$results/integrated.json"
python3 -B "$lib/reflection.py" "$results/integrated.json"
python3 -B "$lib/compare.py" "$results/integrated.json" "$src/../n4lo_x31/charge/odd-vertex/q31.json" | cmp - "$results/vertex.json"
~~~

For the separate gamma checks after the full Kira replay, split the same source into v001 and v022–v023 subsets and use

~~~sh
jq '{v001}' "$source" >sample.json
jq '{v022,v023}' "$source" >proper.json
python3 -B "$lib/integrate.py" sample.json test/7 >sample.out.json
python3 -B "$lib/compare.py" serial sample.out.json
python3 -B "$lib/integrate.py" proper.json polar/6 polar/7 >proper.out.json
python3 -B "$lib/selfenergy.py" proper.json proper.out.json
~~~

## Pure quadratic Casimirs

The [vertex replay](../../../../../scripts/lean/n4lo_x31/charge/vertex/PURE.md)
combines 21 reweighted sources from the fermion-loop calculation with 61
further graphs. The three new archives store the individual reductions
for [chords](pure/chords.integrated.json), [cubic graphs](pure/cubic.integrated.json)
and [the other gluon and ghost graphs](pure/gluons.integrated.json).
The results in [FFF](pure/FFF.json), [FFA](pure/FFA.json) and
[FAA](pure/FAA.json) are cumulative. FAA includes all three colors.
Their timelike VVV columns include the two crossed lower-order products
once, with phase $\cos(\pi\epsilon)$.

The 15 batches contain 38,729 chord targets, 25,006 cubic targets and
15,409 further targets. The 92 follow-up reductions close all remaining
right-hand sides. These counts pool the vector and detector projections.

The finite hard coefficient $h$ is defined by
$Z_{\rm ns}(D-L)/V=-\epsilon h/3+O(\epsilon^2)$ at order three,
after coupling replacement. Only the direct detector projection $D$
enters VVV. The Larin projection $L$ is used afterwards for a check
and to quote $h$.

A second calculation first combined the graph weights as
$P=FFF+2FFA+4FAA$ at generic $d$. Only 44 sources survive, so the
calculation could be completed before the last four chord reductions.
It gives
$$
 h_P=\frac{189641}{81}+\frac{1144}{9}\zeta_2-\frac{896}{3}\zeta_3,
 \qquad B_{\rm VVV,P}=-\frac{32}{3\epsilon^6}
                        -\frac{56}{3\epsilon^5}+O(\epsilon^{-4}).
$$
The replay compares this early projection with the full sum for both
spacelike amplitudes through $\epsilon^1$. It shares the scalar reductions.
These are two-particle results. The [physical matching](../../../n4lo_x40/dis/charge/README.md)
requires all cut multiplicities.
