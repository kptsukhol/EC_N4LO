# Parity-even charge flow at leading fermion power through N4LO

For a massless charged current creating quark A and antiquark B, divide
the charge density by their net charge Q_A − Q_B ≠ 0. Use vector CDR,
tr(1) = 4, a = αs/(4π), f = TF nf, μ² = Q² = 1, d = 4 − 2ε and z_k = ζ(k).
With L normalized to the full dimensional Born trace and R the inclusive
rate in the same units, X = 1 − (3 − 2ε)L/R. In four dimensions a_Q = −3X/2.

    [a^4 CF f^3] X   =  856960/243 − 4352 z_2/9
    [a^4 CF f^3] a_Q = −428480/81  + 2176 z_2/3

This is a direct timelike calculation. It extends the one-point-ec-conformal-bridge
two-bubble cut in docs/W_CHARGE_EVEN_NNNLO_NF2_REVIEW.md. It shares the
tree source and phase convention of scripts/lean/w_charge_even/pilot.py
(blob dedc8375cdf7acfca303ffb1fb653e4f491eee96).
It uses no Euclidean amplitude or inferred finite matching term.

## Cut chain

Write B_n for the bare L coefficient of a^(n+1) CF f^n. At maximal nf
each independent flavor loop has just two gluon vertices. The two charged
current vertices must sit on the same fermion line. Connected diagrams
therefore dress a single gluon with a serial chain. The two-parton
longitudinal projection vanishes, and on-shell gluon bubble corrections
are scaleless. Secondary quark and antiquark tags cancel by exchange
symmetry of the cut bubble. Reflected primary legs give the net charge.
Products with corrections to R would carry at least CF².

Set t = K², u = (p1+K)², v = (p2+K)², c = 1+t−u−v.
Use the primary trace 2(d−2)c(u−t)²/u² with charge weight 1/(1−v)².
With t = u y and v = y + (1−u)(1−y) w, all three variables u,y,w
range from zero to one. For n ≥ 1 integrate y to an Euler beta function.
At s = −n ε the remaining integral is

    J(s,ε) = ∫ du dw u^(s−ε) (1−u)^(2−2ε) w^(−ε) (1−w)^(1−ε)
                        / [1−(1−u)w]^2
           = Γ(1+s−ε) Γ(1−ε) Γ(2−ε) Γ(1+s−2ε)
                        / [Γ(2+s−3ε) Γ(3+s−2ε)].

Expanding the squared denominator cancels a common 3−2ε parameter in
the beta sums and leaves Gauss summation at unity. Integrate first at
small negative ε and then continue meromorphically.

The serial graph has coefficient one. Dividing Disc(Π^n) by Disc(Π)
gives the sum of Π_+^j Π_-^(n−1−j) for 0 ≤ j < n. The relative phase for
three bubbles is 1 + 2 cos(2πε), including the cut with one virtual bubble
on each side. With γ the Euler constant,

    P = 16(1−ε) exp(2γε) / [(3−2ε) Γ(2−2ε)]
    V = −4(1−ε) exp(γε) Γ(ε) Γ(1−ε)^2 / [(3−2ε) Γ(2−2ε)]
    B_n = P Beta(−nε,3−2ε) J(−nε,ε) V^(n−1) sin(nπε)/sin(πε)
    B_0 = 2 exp(γε) Γ(1−ε)^2 / [(1−2ε) Γ(2−3ε)].

For p = 4/3 the maximal-flavor MS-bar coupling substitution
a_bare = a/(1−p f a/ε) gives

    L_n = sum_{m=0}^n binomial(n,m) (p/ε)^(n−m) B_m.

All negative powers of ε cancel. The finite L_3 is
−856960/729 + 4352 z_2/27. The JSON records the bare cuts, coupling
terms, L_n and X_n through ε^(3−n), indexed by the exponent of ε.
For X_ij denoting the coefficient at a^i ε^j with CF f^(i−1) stripped,
the lower-dimensional inputs are

    X_13 = −314 + 91 z_2 + 50 z_3
    X_22 = 7978/3 − 1796 z_2/3 − 440 z_3/3
    X_31 = −455728/81 + 8992 z_2/9 + 256 z_3/3.

Substitution of ε_* = p f a at this flavor power predicts
rho_4 = X_40 + p X_31 + p² X_22 + p³ X_13 = 224/27 − 256 z_3/9
for the critical X coefficient. This prediction uses the same cuts.

## Mellin and lower-order checks

Put A = −ε V/p = 1 + 5ε/3 + O(ε²), sinc(x) = sin(x)/x. Then

    H(s,ε) = P/(p A) s Beta(s,3−2ε) J(s,ε)
                   A^(−s/ε) sinc(πs)/sinc(πε)
    B_m = (−p/ε)^m H(−mε,ε).

The m = 0 limit follows by Gamma reflection. The binomial sum is an
nth finite difference, so only p^n n! [s^n] H(s,0) survives at ε = 0.
Directly at d = 4, J(s,0) = 1/[(1+s)^2(2+s)] and

    H(s,0) = 8 exp(−5s/3) sinc(πs) / [(1+s)^3 (2+s)^2].

The script checks this finite transform against all four dimensionally
regulated orders. It also checks the existing X_1 through ε², X_2 through ε,
a_Q at a³ CF f², and the two lower critical coefficients 32/3 and 232/27.
Run with Wolfram 15 from the checkout root using

    WolframKernel -noprompt -script scripts/lean/n4lo_x40/dis/charge/even_chain.wls | cmp - results/lean/n4lo_x40/dis/charge/even_chain.json
