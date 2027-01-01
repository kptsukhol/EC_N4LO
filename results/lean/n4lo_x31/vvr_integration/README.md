# \(C_F^3\) two-loop interference integrated through \(\epsilon^1\)

[series.wl](series.wl) and [numeric.wl](numeric.wl) contain the bare
longitudinal \(VVR\) cut at \(a^3 C_F^3\), with columns
\(\epsilon^{-6},\ldots,\epsilon^1\). The key **VVR** sums **PA**, **NA**,
**NB**, **PE** and **vertex** once each. The first four rows partition
the 40 internal-current orderings by the scalar basis after sharing. The
20 end-current orderings are [the one-scale vertex](../vvr/vertex.json).
The intermediate rows use the [same GPL convention as the one-loop
square](../vvstar/README.md). All alternating sums and weight-seven
terms cancel within this cut.

\[
\begin{split}
L_{3,FFF}^{VVR}={}&12\epsilon^{-4}+122\epsilon^{-3}
 +(644-41\pi^2+192\zeta_3)\epsilon^{-2}\\
&+\left(\frac{4389}2-\frac{747}2\pi^2+\frac{1076}{45}\pi^4
 -228\zeta_3\right)\epsilon^{-1}\\
&+\frac{15658}3-1844\pi^2+\frac{12721}{120}\pi^4-17786\zeta_3
 -\frac{2848}3\pi^2\zeta_3+31040\zeta_5\\
&+\epsilon\left(\frac{710293}{72}-\frac{422603}{72}\pi^2
 -\frac{524161}{2160}\pi^4+\frac{10778}{105}\pi^6
 -\frac{446438}3\zeta_3+\frac{1057}3\pi^2\zeta_3
 +42040\zeta_3^2+\frac{314104}5\zeta_5\right)+O(\epsilon^2).
\end{split}
\]

This contribution has poles. A physical \(X_{31}\) still requires the
other cuts and rate division.

## Inputs and normalization

The [open-line source](../../../../scripts/lean/n4lo_x31/vvr/README.md)
supplies the projected rows in [vvr](../vvr/). Its numerator, tree
denominator and \(1/(2q\cdot p_i)\) have already been routed together.
The auxiliary permutations act on the entire coefficient of a relabeled
master. We use \(x=s_{12}=1-y-z,\ y=s_{13},\ z=s_{23}\) in each
row's own coordinates. With the three-parton simplex measure
\(dy\,dz\,(xyz)^{-\epsilon}\), the additional common factor is
\[
 -\frac{2 e^{3\gamma_E\epsilon}\cos(2\pi\epsilon)}{d-2}
 \frac{\Gamma(1+\epsilon)^2\Gamma(1-\epsilon)^3}
      {\Gamma(1-2\epsilon)^2}.
\]
This includes \((-i)^2\) for the two virtual gluons, the remaining
Born denominator and twice the real part. Both loops are on the same
side of the cut. The opposite side is the real tree conjugate.

The tables are from [Magerya and Pikelner, section 4.2 and ancillary
files](https://arxiv.org/abs/1910.07522). With
\(r_\Gamma=\Gamma(1+\epsilon)\Gamma(1-\epsilon)^2/\Gamma(1-2\epsilon)\),
the stripped loop factor per integral is
\((4\pi)^\epsilon r_\Gamma e^{i\pi\epsilon}/(16\pi^2)\).
In particular PA10 is \(-z^{-2\epsilon}/[\epsilon^2(1-2\epsilon)^2]\).
Relative to the separate vertex calculation using \(S_\Gamma^2\)
the prefactor needs \([r_\Gamma\Gamma(1-\epsilon)]^2\). The correction
starts at \(-4\zeta_3\epsilon^3\). It is already included above. The
vertex enters as its integrated series with no further multiplication.

For PE the additional entries are a product of two unit-scale bubbles
and a bubble times a one-mass box. In the same convention they read
\[
 -\frac{1}{\epsilon^2(1-2\epsilon)^2},\qquad
 -\frac{2(x^{-\epsilon}+z^{-\epsilon}-1-F_y)}
 {xz\epsilon^3(1-2\epsilon)}.
\]
Here \(F_y\) is the permuted one-loop box of the
[one-loop square](../vvstar/README.md). The Pfaff transformation
takes the three Gauss functions in the published box to arguments
\(-y/z,-y/x,-y/(xz)\), checked at two exact kinematic points.

## Canonical system and endpoints

Write \(I=T U\) using the paper's transformation matrix. We solve for
the six constant residue matrices of \(dU=\epsilon\sum M_s d\log s\,U\)
at rational points and verify **both** differential equations as
symbolic identities. The letters are \(x,y,z,1-x,1-y,1-z\).
The paper's solution starts along the \(z\) axis and then increases
\(y\). Taking the constant term in its nonempty Hlog words gives the
sequential tangential boundary. The canonical coefficients are fixed
by \(T^{-1}\) at a rational point and verified by multiplying by
\(T(y,z)\) at general \(y,z\) through the available series orders.

An intermediate denominator
\(1-3\epsilon-y+3\epsilon y-4z+8\epsilon z\) vanishes inside the
physical region. The canonical NA components 1 and 6 equal PA
components 2 and 3 times
\[
 \frac{(1+\epsilon)(1-2\epsilon)}
 {525\epsilon(1+4\epsilon)(3+4\epsilon)} .
\]
The script verifies the diagonal basis entries, closed submatrices
and proportional boundaries before combining them. The interior pole
then cancels identically. No principal-value prescription is used.

We include the phase-space powers in the residues and apply the
[rational IBP and outer differential equations](../vvstar/README.md)
with \(r=y+z\). In the inner boundary \(r\to0\), scale \(y=rt\).
With \(A=M_y,\ B=M_z,\ C=M_{1-x}\), including the shifts by the
measure, the leading system in \(t\) has residues \(A,B\) at \(0,1\)
and the radial residue is \(A+B+C\). The kernels \(1/(y-1)\) and
\(1/(y-r+1)\) give no leading term. If \(b\) is the sequential
tangential value, integration against \(dt/t\) starts with
\(A^{-1}b/\epsilon\) on the nonzero power subspace. Subsequent terms
are \(G(0,w;1)M_w b\) times \(\epsilon^{|w|}\).
For the two inner moments \(j_0,j_1\), integrating the derivative gives
\(A j_0+B j_1=0\). Components outside the invertible subspace of
\(B\) are integrated by the regularized words \(G(1,w;1)\).
We use the same construction for the outer endpoint, now with the
additional letter 2. All integer powers from rational primitives are
continued in dimension before expanding. A negative power in the
residue spectrum gives endpoint suppression at negative \(\epsilon\).
We check the inner boundary projections exactly and transport the
outer vector to \(r=1\) through the midpoint by two convergent GPL
series. Its projection outside the negative powers vanishes numerically
through weight seven with residual below \(10^{-40}\).

The canonical boundary starts at order \(-4,-5,-4,-4\) in PA, NA,
NB, PE. The rational rows after the first IBP start at \(0,1,0,0\).
Each endpoint can cost one power. Thus seven more orders suffice for
the requested slope, with PE's outer zeroth row vanishing as well.
The highest supplied necessary weight is checked before contraction.
Shuffle, stuffle, distribution, and path changes reduce the integrated
expressions over the rationals. Numerical evaluations before and
after this reduction agree to absolute differences below \(10^{-43}\).

## Independent tagged integral and replay

For master 1 of each published family let \(s\) be its one nontrivial
scale, \(y\) in PA and \(z\) in NA and NB. Let \(t\) be the other
invariant. The test uses the rational row
\(1/[\epsilon^3s^2t(1-t)]\), so its slope probes weight seven.
The sunset scales as \(s^{1-2\epsilon}\). The simplex integral equals
\(B(-3\epsilon,1-\epsilon)B(-\epsilon,-4\epsilon)\).
The elementary sunset and the normalization above therefore give
\[
 -\frac{5\cos(2\pi\epsilon)e^{3\gamma_E\epsilon}
   \Gamma(1-\epsilon)^4\Gamma(1+2\epsilon)}
 {24\epsilon^6(1-\epsilon)(1-2\epsilon)(1-3\epsilon)(2-3\epsilon)
   \Gamma(1-5\epsilon)} .
\]
All eight coefficients agree exactly in all three bases. The two
leading physical poles \(12,122\) agree independently with abelian
exponentiation of the one-loop current acting on the dimensional tree.

Run the following from the repository root with the
[arXiv source archive](https://arxiv.org/src/1910.07522).
The replay checks its digest and uses a fresh temporary directory.
It consumes the published reduction rows and keeps the separate
one-scale vertex fixed.

    bash scripts/lean/n4lo_x31/vvr_integration/replay.sh /path/to/inclusive.tar
