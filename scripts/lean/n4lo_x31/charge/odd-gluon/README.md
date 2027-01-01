# Parity-odd connected three-gluon five-body source

For $q_1\bar q_2 g_3g_4g_5$ keep the connected vector–three-form
interference normalized to its own signed Born dipole. Use $Q^2=1$,
$x_i=2q\cdot p_i$, $\mathrm{tr}(1)=4$ and $d=4-2\epsilon$. The gluons
are uncharged. On the conjugate chain insert

$$
 -\Gamma^{[q,\mu,p_i]}=-
 (\not q\gamma^\mu\not p_i-q^\mu\not p_i
 +q\cdot p_i\,\gamma^\mu-p_i^\mu\not q).
$$

The sign is Dirac conjugation. The signed two-body calculation gives
$4(d-2)$, tested in each FORM chunk. Division by this and $q\cdot p_i$
gives $1/[2x_i(d-2)]$. The signed quark and antiquark tags $(+1,-1)$
are applied before denominator grouping. The polynomials include the
factor $1/2$ and each key includes one $x_1$. Divide each polynomial by
its comma-separated propagators and multiply the unit five-particle
phase average by $V_5/(d-2)$. These are bare cuts. Add identical
four-fermion exchange separately.

The EC_N4LO ordered gluon currents, quartic vertex, color Gram matrix and
longitudinal Ward subtractions are used without changes from
`scripts/lean/n4lo_x31/rrr_gluon`. Fixing the left gluon order cancels
$1/3!$ because only the two fermions are tagged. For each right ordering
the physical polarization sum is $-M_L\cdot M_R^*+
\sum_{i\ne j}N^L_{ij}\cdot (N^R_{ji})^*$ in the notation of
`results/lean/n4lo_x31/rrr_gluon/README.md`. The three-form insertion
does not change the QCD Ward identity. The zero-pair and ordered
two-leg Ward terms share the same source and color factors.
The 5664 map rows give right ordering, ordered Ward pair, both diagram
IDs, tag, signed diagram product including the gluon sum, old-to-new
permutation, denominator key and signed charge.

`check.py` uses open spinors with six-term Clifford antisymmetrization
and explicit transverse gluon states, computing the signed tags separately
in $d=4,6$. It sums all quark assignments, both gluon orderings on the
two amplitudes independently, and tests vector and gluon Ward identities.
The color Gram matrix is also checked with explicit generators for
SU(2), SU(3), SU(4). `collect.py` tests the exact rational orbit after
denominator cancellation and emits OFFF, OFFA and OFAA sector rows.
Run from this directory with the project Python environment and FORM.

```sh
export EC_N4LO=$HOME/EC_N4LO OPENBLAS_NUM_THREADS=1
w=$(mktemp -d)
python3 -B source.py "$w"
python3 -B check.py "$w"
python3 -B collect.py "$w"
```

All 5664 products were evaluated. The largest scaled error against
explicit transverse-state contraction, including signed tag reflection,
was $4.66\times10^{-15}$. Vector and gluon Ward residuals were below
$10^{-15}$. The following checks include exact reconstruction on a
120-permutation rational orbit after the sector transformation.

| Color | Denominator groups | Sectors | Terms |
|---|---:|---:|---:|
| FFF | 56 | 320 | 5833 |
| FFA | 120 | 513 | 10261 |
| FAA | 138 | 576 | 10937 |
