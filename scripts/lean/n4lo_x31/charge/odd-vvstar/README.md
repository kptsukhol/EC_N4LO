# Connected parity-odd charge flow, one-loop square

`VVstarR.json` contains the bare three-parton cut with a one-loop amplitude on each side of the cut, at order \((\alpha_s/(4\pi))^3\). Each of FFF, FFA and FAA denotes the corresponding monomial in \((C_F,C_A)\). Powers of \(\epsilon\) run from -6 to 1. The coefficients use \(z_n=\zeta(n)\), ln2, and the Nikhef constants \(h31=G(0,0,-1,-1;1)\), \(h51=G(0,0,0,0,-1,-1;1)\), with kernel \(dt/(t-a)\). The cut retains its poles. Coupling and nonsinglet axial factors enter separately in the full assembly.

## Projector and loop integration

Set \(q=p_1+p_2+p_3\), \(q^2=1\) and \((x,y,z)=(s_{12},s_{13},s_{23})\), with particles quark, antiquark, gluon in that order. The vector amplitude on the left uses the seven tensors and generic-dimensional coefficients of [Garland et al.](https://arxiv.org/pdf/hep-ph/0206067), exported by the existing VV*R scripts. Its two color coefficients in \(\alpha_s/(2\pi)\) units are \(-2 A_{1/N}\) and \(A_N+A_{1/N}\).

On the right, `spin.py` builds the bare axial amplitude from eight chords on the open fermion line and three cubic graphs. External massless self energies are scaleless. Axial triangles with the current in another trace are outside the connected nonsinglet sector. The quark tag contracts the axial insertion with
\[
 q\!\!/\gamma^\mu p\!\!/_1 -q^\mu p\!\!/_1+(q\cdot p_1)\gamma^\mu-p_1^\mu q\!\!/,
\]
the rank-three antisymmetrized product. The sign on reversal cancels the minus from the gluon polarization sum. Reflection sends the antiquark tag into the quark tag after exchanging \(y,z\) and all scalar labels. The sign of the charge compensates the VA sign. Relative to the full Born divisor \(4(d-2)\), the detector \(1/(q\cdot p_1)\) and the two mirrored tags leave \(1/[(d-2)(x+y)]\).

`loop.wls` shifts the first loop chord to the origin and resolves the projections parallel to the remaining differences by their Gram matrix. The transverse average retains the metric term divided by \(d-n+1\) for \(n\) propagators. Rank is at most three. Positive numerator powers of chord squares cancel denominators and recursively give pinches. One- and two-mass triangles reduce to bubbles. For the box, \(S_{ij}=(r_i-r_j)^2\) and \(b=S^{-1}\mathbf{1}\) give
\[
 B_4=\sum_i b_i T_i+(d-3)\left(\sum_i b_i\right)B_6.
\]
Here \(B_6\) is the signed Garland box, opposite to the positive Feynman-parameter integral once the common timelike phase is stripped.

`source.wls` divides this directly computed axial projection by two to convert from \(\alpha_s/(4\pi)\) to the vector units. The mixed term includes both vector–axial color assignments. Complex phases cancel. The 28 unordered products of \((1,X,Y,Z,F_x,F_y,F_z)\) and their overall factor are those of the longitudinal VV*R method in `results/lean/n4lo_x31/vvstar/README.md`. The three-body measure includes \((xyz)^{-\epsilon}\).

## Integration and tests

The rational reductions use the same four inner letters and three outer letters as the longitudinal calculation. In `evaluate.wls` the lower boundary is retained through weight seven, including the leading double pole of the phase-space integral. To remove the \(r=1\) residue one needs the exact relation \(\sum_i A_i J_i=0\) from the integrated inner derivative. This follows by endpoint suppression at negative \(\epsilon\) and analytic continuation. The script checks the relation against the boundary and the three connection matrices and checks the residue decomposition including this relation.

- The control vector insertion contracted with \(p_1\) gives exact agreement with the vector coefficients for all 98 entries in the two colors, seven tensors and seven scalar functions.
- Explicit Clifford matrices with the six-term antisymmetrizer reproduce 91 axial traces per dimension in dimensions four and six. The largest scaled discrepancy was below \(8\times10^{-15}\).
- Both leading poles of the axial loop against all seven tensors factor onto the full dimensional tree. Beta integration of this tree reproduces the exact one-emission rational coefficient used in the NNLO calculation.
- The integrated leading coefficients \((16,4,4/9)\) follow independently from the tree soft factor \(4/(yz)\) and the leading stripped soft amplitudes \((-2,-YZ)\), since \(\int_0^1 dy\, y^{-1-n\epsilon}=-1/(n\epsilon)\).
- `data.py` imports the Nikhef tables through `tagged/moments.py`. Direct numerical evaluation by splitting each GPL at one half agrees with the reduced coefficients to better than \(10^{-46}\).

## Replay

With the repository root in EC_HOME, Wolfram 15, FORM, Python with NumPy and SymPy, and the four Nikhef tables checked by `tagged/moments.py` available in X31_TAGGED (default /tmp/x31-tagged), run

~~~sh
EC_HOME=$HOME/EC_N4LO bash replay.sh "$(mktemp -d)"
~~~

The replay writes only scratch files and compares the final JSON byte for byte.
