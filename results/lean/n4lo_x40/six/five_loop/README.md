# Five-loop IBP of the terms with only triple masses and the detector

The [pilot transfer](../top.json) has 45 terms on nine supports with no
two-particle denominator. The [input weights](weights.json) give the
zero-based row in the decompressed transfer and the polynomial in \(d\)
in ascending powers, including the sign of the tag. The [Kira table](kira_target.m)
gives 44 generic-\(d\) relations for these terms. One input remained
unchanged, the \(X\) numerator over all four triples. The [13 returned
integrals](masters) are a sufficient basis for this reduction. Two agree
under \(3\leftrightarrow4\). Minimality remains open.

Set \(A=s_{123},B=s_{124},C=s_{356},D=s_{456},P=ABCD\), and
\(X=(q-p_1)^2-1=-x_1\) on the simple cuts. In Kira order use
\(p_i^2\) for \(i=1,\ldots,6\), then
\(A,B,C,D,X,s_{23},s_{24},s_{35},s_{45},s_{12},s_{15},s_{25},s_{26},s_{34}\).
Here \(p_6=q-\sum_{i=1}^5 p_i\) and \(q^2=1\). Input and output
indices use \(D^{-\nu}\), including \(X\). No cut is dotted in the output.
The [contracted rational functions](contracted.json) are regular at four
dimensions. The [ordered coefficients](d4.json) multiply the phase-space
averages before the common \(V_6/(d-2)\). The sum at \(d=4\) is equivalent
under integration to
\[
69888-\frac{30384}{5AC}+\frac{22512}{5ACX}-\frac{192}{ACDX}
-\frac{25992}{5AB}+\frac{14072}{3ABX}-\frac{1784}{ABCX}
-\frac{2408X}{5P}-\frac{1664}{5P}
+\frac{1356(s_{23}+s_{24})-3104s_{35}+76}{5PX}.
\]

## Convergence at four dimensions

All terms are bounded in absolute value by a constant times
\(1/(x_1ABCD)\) on the fixed timelike phase space. Apply weighted AM–GM
to each positive denominator. Use uniform fifths on the five terms of \(x_1\),
weights \((1/5,1/5,3/5)\) on the pairs \(12,13,23\) in \(A\) and
\(12,14,24\) in \(B\), and uniform thirds in \(C,D\). In the resulting
bound \(\prod s_{ij}^{-a_{ij}}\) all vertex sums \(\sum_j a_{ij}\)
are at most \(54/30<2\), so the soft integrals with measure \(E_i\,dE_i\)
converge. By homogeneity and Lorentz invariance one can average over a
compact timelike neighborhood of \(q\), keeping all energies bounded
and excluding simultaneous alignment of all six directions.
For a subset of \(m=2,3,4,5\) directions the maximum internal sums are
\(20,48,78,104\) divided by 30, respectively. Each is strictly below
\(m-1\), the angular convergence condition on \(S^2\) since every collision
carries \(2(m-1)\) relative angular coordinates. The bound applies also
to nested collisions, by scaling each subcluster relative to its parent.
These strict margins permit taking the finite limit inside the integrals.

## Two untagged corners

Normalized at \(q^2=1\), two of the nontrivial basis integrals are
\[
\langle 1/(AB)\rangle=240(\zeta_2-1),\qquad
\langle 1/(AC)\rangle=240(2-\zeta_2).
\]
To derive them, Laplace weight all six independent momenta by
\(e^{-\sum_i E_i}\). Restoring fixed scale for either degree \(-2\)
moment multiplies the average by \(4^2(5-1)(6-1)(5-2)(6-2)=3840\).
Write \(F(t)=e^t E_1(t)=\int_0^\infty e^{-tu}\,du/(1+u)\).

* For \(AC\), condition on the shared massless leg \(3\), energy \(t\)
  with density \(t e^{-t}\). The remaining pair in each triple has
  density proportional to \(e^{-K^0}d^4K\) in the future cone.
  Taking light-cone components along leg 3 and integrating the transverse
  disk yields a conditional inverse mass of
  \(\frac14\int_0^\infty e^{-v}\log(1+v/t)\,dv=F(t)/4\).
* For \(AB\), condition on the shared two-particle momentum \(K\).
  The unordered variables \(u,v=(K^0\pm|\mathbf K|)/2\) have density
  \(\frac12 e^{-u-v}(u-v)^2\) on the positive quadrant. Integrating
  a third massless leg against the isotropic angular measure and gamma
  energy density gives \((F(u)-F(v))/(4(v-u))\).

Squaring each conditional mean gives the two formulas because
\(\int e^{-t}F(t)\,dt=1\),
\(\int e^{-t}F(t)^2\,dt=\zeta_2\) and
\(\int te^{-t}F(t)^2\,dt=2-\zeta_2\) on the positive line.
The last two follow by inserting the integral for \(F\) twice, changing
each variable \(u\) to \(u/(1+u)\), then expanding the geometric kernel.

## Checks and cost

The [checks](check.json) cover 40 exact relabeling comparisons under
\(3\leftrightarrow4\) and \(5\leftrightarrow6\), plus the convergence
inequalities and both \(F^2\) quadratures. In a direct \(d=12\) test with
262,144 unweighted events the maximum difference for any Kira rule was
1.47 estimated standard errors. The weighted difference was 0.89 standard
errors using the same events on both sides. This tests the bare transfer,
including the \(X\) sign.

Kira 3.1 used \(r=11,s=2\), zero extra dots and ordering 5. It selected
41,486 equations. FireFly reconstructed 350 functions in 16 probes.
With the symmetry cache, the single-worker rerun took 59.52 s and the
process group peaked at 300 MiB RSS. The first symmetry analysis added
about one minute. The Kira sector cache retains every sector with all six
cuts (16,384) and removes only sectors missing a cut (1,032,192).
For the mandatory six-line subgraph alone, each degree-five monomial
of \(U\) omits one of the six variables, while the degree-six monomial
of \(F\) contains all of them. The scaling equations for Lee's zero-sector
test would require the sum of any five variable weights and the sum of all
six to equal 1. This is impossible, and adding more lines retains those
monomials. The same cache recipe reproduces both files from Kira's
unassisted [four-cut](../square.m) run byte for byte.

## Replay

Use the transfer generated by the [parent replay](../README.md).
From the checkout root, set transfer to its transfer.json.gz path.
Replaying from the supplied table omits the directory scan and Kira solver.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
s=$PWD/scripts/lean/n4lo_x40/six/five_loop
g=$PWD/results/lean/n4lo_x40/six/five_loop
work=$(mktemp -d)/six
"$py" -B "$s/prepare.py" "$transfer" "$work"
cmp "$work/weights.json" "$g/weights.json"
mkdir -p "$work/results/six"
cp "$g/masters" "$g/kira_target.m" "$work/results/six/"
"$py" -B "$s/collect.py" "$work" | cmp - "$g/contracted.json"
cmp "$work/d4.json" "$g/d4.json"
"$py" -B "$s/check.py" "$transfer" "$work"
~~~

For fresh reconstruction replace the two lines creating and populating
the results directory with the following commands.

~~~bash
cp "$s/jobs.yaml" "$work/"
export FERMATPATH=$HOME/programs/fermat/ferl64/fer64
(cd "$work" && MALLOC_CONF=narenas:1,retain:false "$HOME/programs/kira-3.1/bin/kira" --parallel=1 jobs.yaml)
~~~
