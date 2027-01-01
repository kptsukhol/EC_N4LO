# Common endpoint conventions

The three-parton files use $H[a,\ldots]=G(a,\ldots;1)$ with kernels
$dt/(t-a)$. [words.json](words.json) maps every such word in the
one-loop square and the five components of the two-loop interference into
the tagged calculation's convention. There is also a weight-eight identity
for the inclusive symbol $z5\_3=\zeta(5,3)$.

* $z_k=\zeta(k)$, with even zetas written as powers of $z_2$. The symbol
  ln2 is $\log 2$.
* For h followed by digits $a_1\ldots a_d$, concatenate $d$ blocks of
  $a_j-1$ zeroes and one $-1$, and take the GPL at 1. Thus h31 is
  $G(0,0,-1,-1;1)$, equal to $\sum_{n>m>0}(-1)^n/(n^3m)$.
  The nested sum for general h has sign $(-1)^{n_1+d}$.
* The five letters a,b,c,d,e in the JSON keys and after a g prefix
  represent $-2,-1,0,1,2$ respectively. Mixed words involving both
  $-1$ and 2 remain exact GPLs. No assumption of linear independence of
  these words enters the numerical evaluator.

The conversion uses the rational [Data Mine](https://arxiv.org/abs/0907.2557)
[alternating-sum tables](https://www.nikhef.nl/~form/datamine/alternating/rational/alldepth/alldepth.html)
via tagged.moments.endpoint. Their HPL convention differs by
$(-1)^{\#\{a_j=1\}}$ from the GPL convention.

From scripts/lean/n4lo_x31, import constants. The functions vvstar('FFF'),
vvstar('FFA'), vvstar('FAA') and vvr() return bare cut dictionaries with
integer epsilon powers. The last function checks that PA, NA, NB, PE and
vertex add to the complete $C_F^3$ interference. In the other colors
vvr(color) reads PA, NA, NB and PE, which include the vertex insertions.
Use normalize(expr) on
a weight.py expression and numeric(expr, dps=50) for an mpmath value.

Run the checks from the repository root.

~~~sh
python3 -B scripts/lean/n4lo_x31/constants/check.py
~~~

The numerical path splits the GPL at one half, reverses the second segment
and sums convergent Taylor series. The 44 substitutions agree within
$4\times10^{-75}$ and the three-parton columns agree with the source
decimals within $2\times10^{-57}$. Direct Euler transformation of the
strict nested sums checks all 12 h symbols independently to
$3\times10^{-58}$. The 23 mixed words passed path reflection at two
precisions. For a separate quadrature check of gccedcb the innermost
two and outermost three kernels integrate to

$$
\int_0^1\frac{\mathrm{Li}_2(-x)}{x-1}
\left[\mathrm{Li}_3(1/2)-\mathrm{Li}_3(x/2)
+\log x\,\mathrm{Li}_2(x/2)
+\tfrac12\log^2 x\log(1-x/2)\right]dx.
$$

The quadrature differs by $1.5\times10^{-58}$. The comparisons are
numerical checks without rigorous bounds. Regenerate the substitutions
with the same hash-checked Data Mine files as the tagged calculation.

~~~sh
python3 -B scripts/lean/n4lo_x31/constants/build.py | cmp - results/lean/n4lo_x31/constants/words.json
~~~
