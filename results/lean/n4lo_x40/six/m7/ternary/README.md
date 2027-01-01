# Seven-mass groups with a four-particle cluster

[Indices](indices.json) refer to all 928 seven-mass keys in zero-based
sorted order. The 24 groups with one repeated four-particle mass have
five vanishing signed traces, indices 695–699, and 19 nonzero groups.
[Integrated inner averages](integrated.json) retain the signed original
keys. Each entry gives the coefficients of normalized five-particle
[masters](../../../../n4lo_x31/catalog/README.md) in generic \(d\) and the
Laurent expansion of the inner coefficient through \(\epsilon^1\) with
\(z_i=\zeta(i)\). Some inner coefficients start at \(\epsilon^{-3}\).

The two external singleton momenta enter the signed traces to the same
maximum transverse rank of three as in the
[six-mass projections](../../m6/ternary/README.md). The projection there
verifies the full polynomial factorization for every nonzero group here.
Four simple internal propagators multiply one squared cluster propagator.
The reduced inner numerator has degree four in squared invariants.
It cancels the net homogeneity of the four simple propagators, allowing
a fifth spectator in the normalized average with no scale correction.

Two root kernels remain. Neither the root integral nor \(V_6/(d-2)\)
is included in the inner coefficients.

* For `tag_inside=true` set \(A=1234,B=5,C=6\), \(a=A^2\),
  \(n=p_1 a/(2p_1\cdot A)\), \(x=2n\cdot B\), \(y=2n\cdot C\),
  \(b=2A\cdot B\), \(c=2A\cdot C\), \(z=2B\cdot C\). Multiply by
  \[
  \frac{-4axy-4ay^2+2ayb+(d-4)xyb-2y^2b+2axc-(d-4)x^2c+
         4ayc+2xyc-2a^2z+(d-4)axz+2ayz}
       {a^3(2n\cdot q)(A+B)^2 z}.
  \]
* For `tag_inside=false` set \(C=3456\). Multiply by
  \[
  \frac{C^2s_{12}-(2p_1\cdot C)(2p_2\cdot C)}
       {(C^2)^3 x_1 s_{13456}}.
  \]
  Here the common \(s_{12}\) has already canceled.

## Independent controls at d = 12

The [paired test](sample.json) uses 98,304 uniform six-body events for
the original signed numerators and the root weights. A separate five-body
sample gives the inclusive masters, averaging their full permutation
orbits. Every original group agrees with the projected result within
1.71 estimated standard errors.

The [angular calculation](../../../../../../scripts/lean/n4lo_x40/six/m7/ternary/angles.py)
removes a fifth spectator of each nontrivial master, multiplying by
\((15)_{-j}/(25)_{-j}\) for \(j\) propagators. Master 2 uses the four-cycle
trace. Master 7 uses the two triple masses \(A=s_{145}, B=s_{245}\) in
the remaining normalized four-body decay with cluster \(45\), as in
the six-mass check. Master 8 includes two further factors
\(1/(s_{15}s_{25})\). For \(a=s_{45}\) and \(r=s_{12}\) their conditional
average is the convolution of two angular kernels between the singleton
directions in the rest frame of 45. It equals
\[
 \frac{(9/4)^2}{(A-a)(B-a)}
 \sum_{l\ge0}\left(1+\frac{2l}{9}\right)\frac{l!}{(9)_l}
 \frac{C_l^{9/2}(1-2ar/[(A-a)(B-a)])}{C_l^{9/2}(1)}.
\]
The resulting controls 22662.65084, 13.26532030 and 2538.365444 agree
with the three samples within 0.70 estimated standard errors.

## Replay

Use an empty work directory two levels below the directory containing
`trace/exact`, where the signed shards have already been produced.

~~~bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
s=$PWD/scripts/lean/n4lo_x40/six/m7/ternary
r=$PWD/results/lean/n4lo_x40/six/m7/ternary
w=$PWD/local/cache/n4lo_x40/m7/check-ternary
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
mkdir "$w"
cd "$w"
"$py" -B "$s/extract.py" "$w"
"$py" -B "$s/lift.py" "$w"
/home/anjie/programs/WolframEngine/15.0/Executables/WolframKernel -noprompt -script project.wls
"$py" -B "$s/scalars.py" "$w"
cmp indices.json "$r/indices.json"
cmp integrated.json "$r/integrated.json"
"$py" -B "$s/verify.py" "$w"
"$py" -B "$s/angles.py" "$w"
~~~
