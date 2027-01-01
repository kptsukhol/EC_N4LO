# Parity-even charge RRR with four fermions and one gluon

These five generic-dimensional tables use $a=\alpha_s/(4\pi)$, $f=T_Fn_f$,
$\mu=Q$, massless CDR, $\mathrm{tr}(1)=4$, $q^2=1$, and the full
dimensional Born divisor. They contribute to the bare longitudinal
coefficient before coupling renormalization and inclusive normalization.
Divide the polynomial by each comma-separated key including both copies of
$x_1=2q\cdot p_1$. Average on the unit five-body phase space and multiply
by $V_5/(d-2)$ as in the energy calculation.

The source emits $A(1)\bar B(2)C(3)\bar C(4)g(5)$, normalized to
$q_W=Q_A-Q_B\ne0$. Contracting each current with the momentum of the detected
particle gives $4/x_i^2$ from the projector. Dividing by the Born spin
trace $2(d-2)$ leaves $2Q_i/q_W$ multiplying the common integrand.
The gluon thus has zero tag.

* Direct products give FFf and FAf. The simultaneous reversal
  $(1,2)(3,4)$ preserves the unpolarized squared vector amplitude after
  charge conjugation, including color transposition. The phase measure is
  invariant. Averaging $2(Q_A,-Q_B,Q_C,-Q_C)/q_W$ with its image gives
  $(1,1,0,0)$ for each sea flavor. This uses the full diagram sum.
* Exchange products give FFF, FFA and FAA. Add each once to the corresponding
  three-gluon contribution. For $C=A$ the charge vector is
  $(Q_A,-Q_B,Q_A,-Q_A)$. For $C=B$ the reversed antiquark exchange gives
  $(-Q_B,Q_A,-Q_B,Q_B)$ on the same ordering. Their sum divided by $q_W$
  gives $(1,1,1,-1)$. Each exchange has a minus sign, two interference
  orientations and the identical-pair factor $1/2!$. The net factor $-2$
  includes the projector factor 2. Both flavor assignments are included.
* A flavor-changing current cannot be put on the disconnected flavor
  trace of the neutral-current singlet channel.

The tree words, cubic vertex, color Gram matrices and FORM trace conventions
come from `scripts/lean/n4lo_x31/rrr_pairs`. The charge sign is applied
before any denominator grouping. Each map row contains the original left
and right diagram IDs, tag, signed momentum product, color indices,
permutation, new denominator and signed tag weight. Zero tags and null
color projections are retained in the maps. There are 2420 entries per
map.

The independent check uses transverse gluon states in $d=4,6$ and explicit
SU(2), SU(3), SU(4) generators. It sums all 120 momentum permutations with
$Q_A=2/3$, $Q_B=-1/3$, $Q_C=7/11$ in the direct term, keeping the
two exchanges separate and using their physical charges. It also isolates
the direct sea contribution. In `checks.json`, each array gives direct,
combined exchange and direct sea only. Agreement after color contraction
is within $4\times10^{-15}$ and $7.5\times10^{-14}$ relative for direct
and exchange. The sea and Ward residuals are below $8\times10^{-12}$
and $1.4\times10^{-12}$ absolute.

Run the following from this directory with EC_N4LO pointing to the checkout.

```sh
export EC_N4LO=$HOME/EC_N4LO OPENBLAS_NUM_THREADS=1
w=$(mktemp -d)
python3 -B source.py "$w"
python3 -B check.py "$w"
```
