# Independent phase-space integrations for the extra VA orders

The odd four-particle reduction needs the ordinary integral of row 26
through $\epsilon^3$ and inverse moments of rows 27 and 334 through
$\epsilon^3$ and $\epsilon^5$. The main calculation integrates the
expanded and factored tables. The [check](../../../../scripts/lean/n4lo_x31/charge/charge_decay.py)
uses the denominators and normalized massless phase space directly.

Put $e=\epsilon$, $q^2=1$ and factor the decay into $q\to p+P$ and
$P\to k+p'+p''$. Then $t=P^2$, $u=2P\cdot k/t$ and
$z=(1-\cos\theta)/2$ have normalized beta densities with parameters
$(2-2e,2-2e)$, $(2-2e,1-e)$ and $(1-e,1-e)$ respectively. The angle is
between $p$ and the observed daughter in the rest frame of $P$. Its
energy fraction $v$ in that frame becomes $v[t+(1-t)z]$ in the source
frame. The angular distribution is independent of the internal invariants.

For 334 take $p=\ell_3$, $k=\ell_2$ and observe $k$. The virtual bubble
has invariant $u(1-t)z$. The average is

$$
 \left\langle\frac{[u(1-t)z]^{-e}}{tu[t+(1-t)z]}\right\rangle .
$$

Expanding the last factor as a geometric series and integrating the
beta densities leaves $\,{}_2F_1(1,1-e;3-5e;1)=(2-5e)/(1-4e)$ times
beta ratios. This probes the endpoint independently of the factored table.

For 26 and 27 take $p=q-\ell_4$, $k=\ell_1+\ell_4-q$ and
$p'=\ell_2+\ell_3+\ell_4$. The third virtual denominator has power
$r=1,2$, respectively. The triangle invariants are $t$, $t(1-u)$ and zero.
Combining its first and third propagators and integrating the other
parameter gives, in units of the stripped bubble,

$$
 -(1-2e)c_r t^{-r-e}\int_0^1\frac{s^{r-1}\,ds}{(1-us)^{r+e}},
 \qquad c_1=1,\qquad c_2=2e .
$$

For 26 average this over $t,u$. For 27 divide by the energy fraction of
$p'$. At fixed $u$ its rest-frame fraction is $v=1-u w$, where $w$ has
the same density as $z$. Thus $\langle1/v\rangle=F(u)={}_2F_1(1,1-e;2-2e;u)$.
Integrating over $t,z$ contributes $B(-3e,2-2e)/B(2-2e,2-2e)$ times
$(1-5e)/(-4e)$. After the $s$ integral the remaining terms are

$$
 J(b)=\int_0^1 u^{-1-2e}(1-u)^{b-1}F(u)\,du,\qquad b=-2e,1-2e,1-e .
$$

On the left half expand using $u(1-u)F'=(1-2e)(1-F)+(1-e)uF$.
On the right half use $F=(1-2e)u^{-1+2e}(1-u)^{-e}B_u(1-2e,e)$
and expand the complementary incomplete beta function. Integrate each
power before continuation. The check uses 225 terms on each half,
70-digit arithmetic and 32 complex points on $|e|=1/64$. The largest
absolute differences over the checked Laurent coefficients were
$2.1\times10^{-41}$, $5.2\times10^{-41}$ and $6.6\times10^{-35}$
for rows 26, 27 and 334. These are numerical comparisons.

~~~sh
PYTHONPATH=scripts/lean/n4lo_x31 python3 -B scripts/lean/n4lo_x31/charge/charge_decay.py
~~~
