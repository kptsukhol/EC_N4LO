# Parity-odd five-parton direct cut

For the connected VA charge dipole, take commuting traceless flavor
matrices with nonzero single trace. In the direct $q_1\bar q_2q'_3\bar
q'_4 g_5$ tree cut the two source vertices are on the primary pair.
Tagging the secondary pair would give a separate detector trace,
and splitting the source currents would give a separate source trace.
The retained charge signs are $(1,-1,0,0,0)$. Identical exchange enters
different color factors. This file covers the direct $C_F^2 T_F n_f$
and $C_F C_A T_F n_f$ terms only.

Use $x_i=2q\cdot p_i$, $q^2=1$. Replace the current on the conjugate
quark chain by
$-\Gamma^{[q,\mu,p_i]}=-(\not q\gamma^\mu\not p_i-q^\mu\not
p_i+q\cdot p_i\gamma^\mu-p_i^\mu\not q)$.
The minus sign comes from Dirac conjugation of the three-form.
The external gluon contributes a separate $-g$. The same Clifford
implementation gives $4(d-2)$ on the signed two-body Born trace.
After Born division the factor $1/(q\cdot p_i)$ gives
$1/[2x_i(d-2)]$. The source includes the one half and one inverse
energy fraction, leaving $1/(d-2)$ in the standard scalar assembly.
There is one VA interference normalized to the corresponding VA Born term.

The generic-dimensional FORM calculation uses the original five-body
tree amplitudes, Fierz projection, and momentum canonicalization in
`scripts/lean/n4lo_x31/rrr_pairs/`. The file `direct.maps.json.gz`
retains all $22^2\times 2$ terms in order. The fields are the left and right
tree labels, tag, product of the tree signs and integer factors, two color
indices, old-to-new momentum permutation, denominator key and charge sign.
The gluon-sum sign and the conjugation sign cancel. The canonicalized
denominator and every numerator use the same permutation.

| Term | Nonzero denominator groups | Collected sectors | Scalar targets |
|---|---:|---:|---:|
| FFf | 26 | 211 | 2290 |
| FAf | 37 | 313 | 3815 |

The independent check uses physical transverse gluons, explicit Hermitian
generators and all six antisymmetrized matrix products. Average over all
120 external momentum permutations before comparing to the mapped sources.
At $d=4,6$ and $N_c=2,3,4$, the relative discrepancies including signed
primary reflection are below $3.5\times 10^{-15}$. Gluon Ward norms are
below $4.7\times 10^{-13}$. Both calculations share the topology content
of the five-parton amplitude. No scalar reduction or integration is implied.

Run with NumPy, python-flint, SymPy and FORM. Set `EC_N4LO` for a checkout
other than `$HOME/EC_N4LO`. Without the color file the first script calls
the original Wolfram 15 generator.

```sh
here=$PWD
tmp=$(mktemp -d)
cp "$here/color.json" "$tmp/"
for f in source check collect; do python3 -B "$here/$f.py" "$tmp"; done
```

The final sector files are `OFFf.json` and `OFAf.json`.
