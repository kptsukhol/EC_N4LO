# Finite N⁴LO energy detector

The [forward DIS results](dis/X40.json) and the [calculation and replay](../../../README.md) include the completed color projections. This page records the separate Mellin and cut calculations.

For the massless vector current in CDR, use $a=\alpha_s^{\overline{\rm MS}}(Q)/(4\pi)$,
$f=T_F n_f$, $Q^2=1$ and the full dimensional Born divisor. Write
$X=1-(3-2\epsilon)L/R$ and $A_4=-X_{40}/2$. The [leading-flavor calculation](Ffff.json)
gives

$$
[X_{40}]_{C_F f^3}=\frac{12794528}{2025}-\frac{2368}{3}\zeta_2+
\frac{16896}{25}\zeta_3+\frac{5376}{25}\zeta_2^2
=6414.13924987438679\ldots .
$$

The [lower-order terms for all colors](SHIFTS.md)
also follow from the [physical detector slopes](../n4lo_x31/README.md).
Each additional color needs its own bare cuts or independent critical
coefficient. In general the direct calculation involves the six-parton
tree, the five-parton one-loop interference, the four-parton two-loop
interference and one-loop square, and the three-parton three-loop/tree
and two-loop/one-loop interferences. The four-loop scalar tables used
at third order do not provide this general five-loop reduction.

For \(C_F^4\), the [six-particle calculation](six/README.md) gives the
full tree source in generic \(d\) and a [partial sum](six/partial.json)
through the finite term for 374 of 3,115 nonzero groups. A separate
[five-loop IBP test](six/finite/README.md) compares the integrated masters
with a direct numerical integral of 45 terms. The other tree groups remain open.

The five-particle one-loop calculation covers both the
[gluon](vrrr_gluon/README.md) and [identical-quark](vrrr_pairs/README.md)
sources. The respective integrated subsets cover 47 of 2,187 and
27 of 3,268 nonzero groups. At four particles the two-loop interference
has [gluon](vvrr_gluon/README.md) and [exchange](vvrr_pairs/README.md)
projections. The [one-loop square](vvrr11/README.md) has 2,963
propagator families after partial fractions. These individual subsets
are gauge dependent. They are kept separate from a physical rate and
cannot determine its missing terms.

For three particles the
[two-loop × one-loop interference](../../../scripts/lean/n4lo_x40/vvvr21/README.md)
is integrated through the finite term. Its [exact bare coefficients](vvvr21/series.wl)
begin at \(-24/\epsilon^6\) and its [finite term](vvvr21/series.numeric.wl)
is \(-303704.73103079317746\ldots\). It includes both conjugate terms.
The [three-loop × tree interference](vvvr30/README.md) has a separate
subtotal covering 106 of 592 orderings. It reuses the quark propagator
dressing for self-energy insertions. Neither bare expression is used
as an input in the forward calculation.

## Independent forward calculation

The [spin-two DIS calculation](dis/README.md) projects forward current
scattering onto the stress tensor using the singlet anomalous-dimension
matrix. The quark and gluon amplitudes reproduce all twelve pure-color
Wilson entries through three loops. The four-loop pure-color
reduction covers all 61 quark and 38 gluon families. Both target
columns are pole-free. The [finite coefficient](dis/coefficient.json)
agrees exactly with JTJ,
\[
 [C_F^4]X_{40}=\frac{57303}{8}-\frac{594744}{5}\zeta_3
 -\frac{4896}{5}\zeta_3^2-180144\zeta_5+\frac{1607508}{5}\zeta_7
 =154.35532220860451948\ldots .
\]
The
[weighted solver](dis/weighted/README.md) reuses momentum maps,
reduction code and scalar master tables from the JTJ project.
The forward amplitudes are derived independently of the detector
cut sums and the JTJ observable. The [single-adjoint calculation](dis/colors/README.md)
gives \([C_F^3 C_A]\rho_4=-2638.39774219063580736\ldots\)
and \([C_F^3 C_A]X_{40}=-6954.86564845698728527\ldots\) after
the physical cut correction. The [three-loop extension](dis/colors/README.md#three-loop-control)
reproduces all four \(C_F C_A^2\) Wilson entries. The remaining
flavor-independent four-loop projections are in the
[interaction arrays](dis/weighted/README.md#interaction-arrays).

## Cut and counterterms

Three independent sea flavor sums at fourth order require the secondary
pair and two fermion bubbles on its parent gluon. An additional real
pair costs two powers of the coupling $a$, while a two-point insertion
costs one. More gluon attachments or identical-line exchanges lower the
maximum independent flavor count. In the three-body cut the maximal
bubble chain would dress an on-shell massless gluon and is scaleless.
The two-body longitudinal projection vanishes. Disconnected current
flavor traces are separate singlets. Products in the rate division have
at least two factors of $C_F$ in the nonsinglet sector, so
$[\ell_4]_{C_F f^3}=[L_4]_{C_F f^3}$.

Strip the appropriate leading color at each order and put $p=4/3$.
Let $T_m$ denote the [four-quark tree](../../../docs/NNNLO_DETECTOR_BRIDGE.md)
summed over the four tags with extra weight $t^{-m\epsilon}$, where
$t=(p_3+p_4)^2$. With $\operatorname{sinc}(x)=\sin(x)/x$, define

$$
D=6e^{\gamma_E\epsilon}\Gamma(1+\epsilon)B(2-\epsilon,2-\epsilon),
\qquad P=-pD/\epsilon .
$$

The two amplitudes have insertions $P t^{-\epsilon}e^{\pm i\pi\epsilon}$.
This gives

$$
B_2=T_0,\quad B_3=2P\cos(\pi\epsilon)T_1,\quad
B_4=P^2[1+2\cos(2\pi\epsilon)]T_2 .
$$

The unit term in the last bracket comes from one bubble on each side.
The cosine comes from both bubbles on the same side. Coupling replacement
at maximal flavor gives

$$
L_4=B_4+\frac{3p}{\epsilon}B_3+
\frac{3p^2}{\epsilon^2}B_2+\frac{p^3}{\epsilon^3}B_1 .
$$

## Collinear subtraction before taking four dimensions

At fixed pair mass the tree has the form
$T_m=\int_0^1 dt\, t^{-1-(m+1)\epsilon}F(t,\epsilon)$.
The primary tags reduce to the primary tags of the three-body decay.
The two secondary energy weights sum to the parent energy in the collinear
limit. The transverse decay tensor and normalized two-body phase volume
therefore give

$$
F(0,\epsilon)=\frac{2(d-2)}{d-1}
\frac{e^{\gamma_E\epsilon}\Gamma(1-\epsilon)}{\Gamma(2-2\epsilon)}B_1
=pD\operatorname{sinc}(\pi\epsilon)B_1\equiv C .
$$

Subtract this term before expansion. The Mellin transform of the
remainder $H(s,\epsilon)$ is regular at $s=\epsilon=0$.
The primary beta integrals and the secondary endpoint bound below
isolate the collinear pole at generic dimension. Thus

$$
T_m=-\frac{C}{(m+1)\epsilon}+H(-(m+1)\epsilon,\epsilon),\qquad
M(s)=\frac{C(0)}{s}+H(s,0).
$$

Taking the second difference cancels the constant and linear moments of
the subtracted kernel at generic dimension. It gives precisely the depth
needed for the two insertions,

$$
T_2=2T_1-T_0-\frac{C}{3\epsilon}
      +2\epsilon^2[s^2]M(s)+O(\epsilon^3).
$$

The [calculation](../../../scripts/lean/n4lo_x40/leading.py) takes
$B_1$ through order three, $T_0$ through order two and $B_3$ through
order one from the lower bare cuts. The three pole coefficients of $B_4$
are $-64/9$, $-4672/27$ and
$1664\zeta_2/9-128\zeta_3-7312/3$. They cancel the independently
expanded counterterms exactly.

There is also a short calculation directly from the four-dimensional
transform. In $L_{n+1}$ the term with $j$ bubbles including the cut one
has the common factor $(p/\epsilon)^n(-1)^j\binom nj$ multiplying

$$
D^j\operatorname{sinc}(j\pi\epsilon)
\left[B_1-\frac{j\epsilon H(-j\epsilon,\epsilon)}
 {pD\operatorname{sinc}(\pi\epsilon)}\right].
$$

At $j=0$ this gives the three-parton tree. The finite difference kills
every polynomial in $j$ of degree below $n$. At order $\epsilon^n$
only the highest degree survives, so only the linear term $5\epsilon/3$
of $\log D$ is needed. For $0\le n\le3$ this gives

$$
[L_{n+1}]_{\epsilon^0,C_F f^n}
=p^{n-1} n! [s^n]\ e^{-5s/3}\operatorname{sinc}(\pi s)\,sM(s).
$$

## Analytic angular integration

The [tree trace](../../../scripts/lean/nnnlo_detector_nf/derive.py)
uses $u=(p_1+p_3+p_4)^2$, $v=(p_2+p_3+p_4)^2$. For the primary
pair take $t=uy$, $v=y+(1-u)(1-y)z$. The two equal integrals give

$$
M_p(s)=\frac{16}{3}B(s,4)\int_0^1du\,u^s(1-u+u\log u)
=\frac{32}{s(1+s)^2(2+s)^3(3+s)} .
$$

For the secondary pair take $h=(u+v)/2$, $B=\sqrt{h^2-t}$,
$r=h+B$, $w=(h-B)/r$, so $t=r^2w$. Write $u=h-By$,
$v=h+By$ and $x_3=h-Bz$. The phase measure is
$4rB^2\,dr\,dw\,dy/2\,dz/2$ at $d=4$ with $r,w$ in the unit interval.

To check the subtraction at generic $d$, average the quartic azimuth
polynomial using the second and fourth cosine moments $1/(d-2)$ and
$3/[d(d-2)]$. For the trace $S$ in the generator, the code checks that
$8d(d-2)\langle S u^2v^2\rangle_\phi/(r^6w)$ is polynomial. At either
corner $y=\pm(1-Y)$, $z=1-Z$, every monomial $w^iY^jZ^k$ has
$i+j\ge2$, $i+k\ge2$ and $i+j+k\ge3$. This bounds the polynomial
divided by $(w+Y)^2(w+Z)$ uniformly for $0\le Y,Z,w\le1$. Hence
after extracting $1/w$ the rational kernel is bounded. For
$Y,Z\ge\sqrt w$ its difference from the limit is $O(\sqrt w)$,
and the remaining strips have integrated weight
$O(w^{1/2-O(|\epsilon|)})$. The radial endpoint powers are integrable
near $\epsilon=s=0$.

The rational kernel times $w$ tends to
$16(1-r)(1-z)(d-3+z^2)/(d-2)^2$. Averaging with weight
$(1-z^2)^{-\epsilon}$ gives $16(1-r)/(d-1)$. Restoring the phase
powers at fixed $t$ yields

$$
C_s=\frac{16e^{2\gamma_E\epsilon}}{(d-1)\Gamma(2-2\epsilon)}
B(1-\epsilon,1-\epsilon)B(1-2\epsilon,2-\epsilon)
=\frac{2C_p}{1-2\epsilon}.
$$

For the regular moments set $d=4$ after subtraction.
Integrate $z^j/x_3$ by division, starting with
$-\log w/(2B)$. Odd powers of $y$ vanish. For the even powers use
$B^2y^2=h^2-uv$ and the elementary moments of $1/(uv)$ and $1/(uv)^2$.

The remaining kernel is polynomial in $r$ and $-\log w$ with rational
coefficients in $w$. Its singular part at zero is $16(1-r)/(3w)$.
The radial integral sends $r^j$ to $1/(j+1+2s)$. Insert a common
$(-\log w)^\delta$ to integrate the partial fractions at $w=1$.
The terms with denominator $(1-w)^k$ use the coefficients
$(m)_{k-1}/(k-1)!$ of $w^{m-1}$ and hence ordinary zeta sums.
The regulator poles cancel at each radial power before setting $\delta=0$.
The result is

$$
\begin{aligned}
 M_s(s)={}&\frac{8}{3s}-\frac{116}{9}
 +\left(\frac{4684}{135}+\frac{24}{5}\zeta_3\right)s\\
 &-\left(\frac{144029}{2025}+\frac{328}{25}\zeta_3+
 \frac{168}{25}\zeta_2^2\right)s^2+O(s^3).
\end{aligned}
$$

## Checks and replay

The direct primary beta integrals agree at every order through $a^4$.
The sums at $a^2,a^3$ agree with the previous analytic results.
A separate Wolfram 15 calculation recovered the secondary transform
from the same tree trace. Numerical integration after subtracting the
singular part reproduced its three regular coefficients within
$6\times10^{-46}$.

In the notation of [Beneke, Braun and Magnea, equations 12–15](https://arxiv.org/pdf/hep-ph/9609266#page=4),
divide each tag contribution by its first-order value and by $(-p)^n$.
The fourth-order coefficients are 164.12458 and 368.93187, consistent
with their 164 and 369. At third order the secondary value 45.94865
differs slightly from the printed 46.0 and rounds to 45.9. The exact
lower-order sum and the independent primary calculation fix the same
tag split as the Mellin calculation. No printed decimal enters the
determination.

From the repository root with SymPy and mpmath, run

~~~sh
python3 -IB scripts/lean/n4lo_x40/shifts.py | diff - results/lean/n4lo_x40/shifts.json
python3 -IB scripts/lean/n4lo_x40/leading.py | diff - results/lean/n4lo_x40/Ffff.json
~~~
