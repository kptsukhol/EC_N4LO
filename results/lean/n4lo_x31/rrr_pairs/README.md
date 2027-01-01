# Four fermions and one gluon at order a³

The source files are scalar integrands for the five-particle cut, in the
[same normalization as the Abelian calculation](../rrr/README.md). At
\(q^2=1\), divide each generic-\(d\) polynomial by its comma-separated
denominators, take the normalized phase-space average and multiply by
\(V_5/(d-2)\). Every tag has been mapped to \(x_1=2q\cdot p_1\).
The two current insertions are each contracted with the detected momentum.
The real tree propagator products use opposite amplitude and conjugate
prescriptions on the positive-energy cut. The color labels use
\(F=C_F\), \(A=C_A\), \(f=T_F n_f=n_f/2\). The vector-singlet file
`S.json.gz` multiplies
\[
 S=\frac{d^{abc}d^{abc}}{N_c}\,
 \frac{(\operatorname{tr} Q)^2}{\operatorname{tr}(Q^2)},
 \qquad \operatorname{tr}(T^aT^bT^c)=(d^{abc}+i f^{abc})/4,
\]
where \(Q\) is the diagonal flavor charge matrix. The singlet normalization
is separate from the nonsinglet, even when specializing to one flavor.

## Amplitudes and color

Take the left ordering \(M(12;34)\), with photon on the first line and
gluon 5 of color \(a\). The primary line has six external emission diagrams
and the secondary line four. The two cubic diagrams differ by the placement
of the photon on the primary line. For the secondary pair
\(P=p_3+p_4\), write \(R=P+p_5\). The outgoing momenta at the cubic
vertex are \((-R,P,p_5)\), with tensor
\[
 g_{\mu\nu}(-R-P)_\alpha+
 g_{\nu\alpha}(P-p_5)_\mu+
 g_{\alpha\mu}(p_5+R)_\nu .
\]
The vertex has six momentum terms. This gives 22 terms per amplitude.
The color basis in [color.json](color.json), in order starting at index
zero, is
\[
 (T^aT^b\otimes T^b,\ T^bT^a\otimes T^b,\
 T^b\otimes T^aT^b,\ T^b\otimes T^bT^a,\
 [T^a,T^b]\otimes T^b).
\]
For the last entry the sign follows from the displayed vertex with the
commutator on the primary line. Contraction with \(p_5\) cancels emission
from the two quark lines. This permits the physical polarizations to be
summed by \(-g_{\alpha\beta}\) on the full amplitude.

The fundamental Fierz identity expresses these tensors in the basis
\((T^a_{14}\delta_{32},\delta_{14}T^a_{32},
T^a_{12}\delta_{34},\delta_{12}T^a_{34})\).
In this basis the color Gram matrix divided by \(N_c\) has diagonal
\(N_c C_F\), vanishing off-diagonal entries within either pairing and
cross-pairing entries \(C_F\). Exchanging quarks 1 and 3 reverses the
basis order. The script projects both matrices by coefficient comparison
at generic \(N_c\), with exact reconstruction.

* The direct product with \(M(12;34)^*\) gives **FFf** and **FAf**.
  The secondary flavor sum supplies \(n_f\).
* The interference with \(M(32;14)^*\) gives **FFF**, **FFA**, **FAA**.
  It has a single spin trace. The sign from exchange, two orientations
  of the interference and the identical-particle factorial give \(-1\)
  per identical flavor assignment. Summing identical quarks and identical
  antiquarks yields \(-2\). The **FFF** control reproduces
  [the previous exchange source](../rrr/exchange.json.gz) byte for byte
  after decompression. It enters the physical cut once.
* The interference with \(M(34;12)^*\) gives **S**. Counting ordered pairs
  of flavors gives a factor \(1/2\) canceled by the two orientations.
  Reversing a fermion loop with a photon and two gluons gives a minus
  sign and the same color trace. The complete tag sum and phase space are
  invariant under this reversal, so these terms cancel. With a photon and
  three gluons the reversal has a plus sign and projects the color trace
  onto \(d^{abc}/4\). Each fermion loop must therefore carry one end of
  the cut gluon. This selects either two primary emissions or two secondary
  emissions and gives the factor \(1/16\) in the matrix for **S**. The
  numerical comparison keeps every emission on both sides before summing
  colors, including all cubic diagrams.

Each `*.maps.json.gz` contains 2420 rows, including terms whose color
projection vanishes. A row gives the left and right diagram words, original
tag, product of signed momentum coefficients, left and right color
indices, image of 12345 and denominator key. A slash separates the two
lines, J denotes the current, l or r the exchanged gluon, a the cut
gluon and V0 through V5 the six expanded vertex terms, in the order
\((-2P,-p_5;P,-p_5;P,2p_5)\).

## Checks and replay

[checks.json](checks.json) compares the orbit-averaged polynomials to
explicit spinor amplitudes with transverse gluon polarizations in \(d=4,6\)
and fundamental SU(2), SU(3) and SU(4) generators. Each three-entry array
is ordered as direct, exchange and singlet, with flavor factors stripped.
The largest difference divided by \(\max(1,|\mathrm{spin}|)\) was
\(9.82\times10^{-14}\). Replacing either the photon or the gluon
polarization by its momentum gave a Ward norm below \(1.34\times10^{-12}\).
The two-trace products are multiplied by \((4/2^{d/2})^2\) and exchange by
\(4/2^{d/2}\), implementing \(\mathrm{tr}\,1=4\).

From the repository root run

```sh
s=$PWD/scripts/lean/n4lo_x31/rrr_pairs
r=$PWD/results/lean/n4lo_x31/rrr_pairs
w=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1
# To check the stored sources alone, use "$r" in place of "$w" in check.py.
scripts/run_py312.sh -B "$s/source.py" "$w"
scripts/run_py312.sh -B "$s/check.py" "$w"
for n in FFf FAf S FFA FAA; do
    cmp <(gzip -dc "$w/$n.json.gz") <(gzip -dc "$r/$n.json.gz")
done
```
