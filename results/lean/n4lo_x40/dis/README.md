# Independent spin-two DIS calculation of the vector energy detector

The [four-loop results](X40.json) cover all 15 color channels. See
[the summary](../../../../README.md) for conventions, checks and the
[massless SU(3) values](QCD.json). The calculation below describes the
projectors and the pure fundamental projection.

For the pure powers of \(x=C_F\alpha_s(Q)/(4\pi)\), the four-dimensional beta
function drops out. Keep the gluon Wilson coefficient to first order in
\(f=T_F n_f\) since its overlap with the stress tensor is proportional to
\(C_F/f\). The [mixing matrix](mixing/README.md) and the
[free scalar and Dirac OPE structures](review/README.md) determine
\[
 C_i^T=C_{i,q}+\rho\,\frac{C_F}{f}C_{i,g},\qquad
 X=1-\frac{9 C_L^T}{4 C_2^T-C_L^T}.
\]
The overlap column follows from the right null vector of the anomalous
dimension at the fixed point. Here the \(C_F/f\) factor cancels before
projecting out the remaining flavor powers. A traceless flavor current
selects the coefficient with both current insertions on the same line.
Color invariants with independent symmetrized traces are kept distinct.
For instance \((C_F/T_F)d_{FA}/N_A=d_{FA}/N_F\), a quartic invariant.
The four-loop pure color uses a one-fermion-line Abelian amplitude, with
all orderings of the virtual photons. No coupling counterterm or
fixed-point dimension shift contributes to this projection.

This method shares the conformal interpretation of the energy detector
with a stress-tensor calculation. Its dynamical inputs are forward
current amplitudes with external quark and gluon states and separately
determined spin-two anomalous dimensions. It requires neither a
stress-tensor insertion in the graphs nor five-loop propagator masters.
The cut calculation in the [parent ledger](../README.md) is separate.

## Results through three loops

The [per-family reductions](families.json) and [raw sums](raw.json)
give the [finite coefficients](coefficient.json)
\[
\begin{aligned}
 C_L^T &= 4x-\tfrac{98}3 x^2+
  (\tfrac{2842}{135}-\tfrac{9536}{15}\zeta_3+\tfrac{2944}3\zeta_5)x^3+O(x^4),\\
 C_2^T &=1-\tfrac53 x+(-\tfrac{947}{54}+32\zeta_3)x^2+
  (\tfrac{814727}{7290}-\tfrac{9952}{45}\zeta_3+
   \tfrac{128}3\zeta_4-\tfrac{224}3\zeta_5)x^3+O(x^4),\\
 X &=1-9x+\tfrac{99}2 x^2+
   (\tfrac3{10}+\tfrac{8592}5\zeta_3-2208\zeta_5)x^3+O(x^4).
\end{aligned}
\]
All twelve individual Wilson entries agree with the published DIS
coefficients through this order. The two trace paths agree on all
seven one- and two-loop families and on three families per target at
three loops. The unpinched [four-loop trace tests](spin.json) compare
the first word of each target to direct FORM at a reproducible finite
field point. This is a spot check of the full longitudinal numerators
including terms subsequently discarded as scaleless.

## Forward amplitudes

The [generator](../../../../scripts/lean/n4lo_x40/dis/forward.py)
orders photon attachments by first occurrence and Taylor expands the
target momentum \(p\) around zero. On a quark, attach the external
spin sum \(\not p\) and expand to first order. The two current orders give
the same even moment and cancel the spin divisor. An incomplete
self-energy on the external massless leg or a vacuum subintegral
without \(Q\) is scaleless. On a gluon, fix the first current in a
closed loop, insert the two external vertices in all unordered slots
including coincidence, and expand the intervening segment to second
order. A loop shift may equivalently put \(-p\) on the complement.
The exchanged external labels give another factor two. The closed-loop
sign, polarization sum and Euclidean continuation give the relative
factor \(-2/(d-2)\) to the quark normalization. Both
[projectors](assembly/README.md) annihilate every explicit target
\(p^2\). On one shifted line, besides the linear terms, keep
\[
 \frac{4(v\cdot p)^2\not v}{(v^2)^3}
 -\frac{2(v\cdot p)\not p}{(v^2)^2}.
\]
Cross terms on distinct lines are counted once.

| Loops | Quark words | Closed skeletons | Gluon insertion pairs including coincident slots |
|---:|---:|---:|---:|
| 1 | 4 | 1 | 3 |
| 2 | 30 | 3 | 30 |
| 3 | 296 | 15 | 315 |
| 4 | 3,530 | 105 | 3,780 |

The quark counts are the coefficients of \(W/P^2\) with
\(W_n=(2n+2)!/(2^{n+1}n!)\), \(P_0=1\), \(P_n=(2n-1)!!\).
Dividing out each end removes its maximal external self-energy.
At order \(n\), the closed count \((2n-1)!!\) is multiplied by
\(n(2n+1)\) pairs of slots.

## Trace and reduction

[spin.cpp](../../../../scripts/lean/n4lo_x40/dis/spin.cpp) evaluates
the Clifford trace without specializing \(d\). Fix a perfect matching
of the slash slots and assign a different orthogonal direction to each
pair. This extracts its Wick coefficient by multilinearity. For two
crossing chords of directions \(a,b\), commuting the corresponding
gammas gives \(2\delta_{ab}-1\). Expand these factors between summed
Lorentz indices and group equalities into connected components. In a
component with \(k\) fixed directions crossing an odd number of times,
the sum over its common direction contributes \(d-2k\) times the sign
of the unequal-direction crossings. The signed pairing sum times
\(\mathrm{tr}\,1=4\) thus continues polynomially from arbitrary
sufficiently large integer dimensions. With at most seven dot products
per term a single divisor \(2^7\) suffices for the substitution of
\(2p_i\cdot p_j\). Only after summing are powers of \(d\) written as
polynomials in \(\epsilon\).

The [FORCER maps and scalar checks](forcer/README.md) retain each signed
denominator map for the numerator and remove scaleless pinches. Reduction
uses exact rational functions until the final master expansion. Family
records contain the original word IDs, the digest of the ordered
generator records and the raw Laurent series. The
[collector](../../../../scripts/lean/n4lo_x40/dis/collect.py) rejects
missing families and compares duplicate direct and compact evaluations.
The [assembly](assembly/README.md) requires every pole to cancel
separately in each Wilson coefficient. A [separate check](../../../../scripts/lean/n4lo_x40/dis/crosscheck.py)
solves the triangular equations for the two columns by forward
substitution, then uses the unnormalized null vector \( (B,-A)^t\)
and cross-multiplies the observable ratio. The lower-order checks use the
published DIS moments only after evaluation.

## Four-loop pure color

At \(a=\alpha_s(Q)/(4\pi)\), the [four-loop result](coefficient.json)
for \(x=C_F a\) is
\[
\begin{aligned}
 [x^4]C_L^T &=-\frac{18596863}{7290}+\frac{809248}{15}\zeta_3+
  \frac{2176}{5}\zeta_3^2+\frac{512}{3}\zeta_4+
  \frac{685504}{9}\zeta_5-\frac{714448}{5}\zeta_7,\\
 [C_F^4]X_{40} &= \frac{57303}{8}-\frac{594744}{5}\zeta_3-
  \frac{4896}{5}\zeta_3^2-180144\zeta_5+\frac{1607508}{5}\zeta_7\\
 &=154.355322208604519475696705312\ldots,\\
 [C_F^4]A_4 &=-[C_F^4]X_{40}/2
 =-77.177661104302259737848352656\ldots .
\end{aligned}
\]

The [family records](families.json) cover all 3,530 quark words in 61
families and 3,780 gluon insertion pairs in 38 families. Of the 99
families, the initial assembly had 93 FORCER records and 10 [weighted reductions](weighted/README.md).
The four initial overlaps agreed, including the poles. Each family enters the
[raw sum](raw.json) once. The assembly cancelled every pole separately
in the quark and gluon longitudinal coefficients. The independent
forward substitution and unnormalized stress projection then reproduced
the result. A second replay checked all 136 rational master coefficients
against the 40 modular images of the 10 weighted families.

Both displayed detector coefficients agree symbolically with the
[five-loop JTJ result](../../n4lo_cf4/physics/finite/run1650.json).
The comparison uses no fitted observable data. The two calculations
share the conformal relation and some scalar inputs. The DIS result
tests the amplitudes, the spin-two projection and the finite JTJ
reconstruction independently of the five-loop reductions.

To replay from the saved [field records](weighted/weighted.json.gz)
and verify the detector result without the large scalar inputs, run

~~~bash
set -e
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
w=$(mktemp -d)
python3 -B "$s/weighted/check.py" "$r/weighted/weighted.json.gz" "$w/checked.json"
cmp "$w/checked.json" "$r/weighted/checked.json"
kernel=$HOME/programs/WolframEngine/15.0/Executables/WolframKernel
"$kernel" -noprompt -script "$s/assemble.wls" "$r/raw.json" "$w/coefficient.json"
cmp "$w/coefficient.json" "$r/coefficient.json"
python3 -B "$s/crosscheck.py" "$r" "$r/mixing/mixing.json" results/lean/n4lo_cf4/physics/finite/run1650.json
~~~

## Other colors and execution

The [single-adjoint calculation](colors/README.md) covers all 103
four-loop families. It gives \([C_F^3 C_A]X_{40}=-6954.86564845698728527\ldots\).
The four-dimensional conversion uses the third-order cut slope. The
[other three projections](colors/README.md#four-loop-inputs) have 184
completed exchange sums. The [interaction calculation](colors/README.md#interaction-graphs)
passed the three-loop tests and enters the [four-loop assembly](X40.json).

The original MIT FORCER array 8148656 covered [nine families](mit_8148656.json).
The eight completed tasks (indices 1–8) match the stored family
coefficients exactly, including all poles. Their `forcer_raw` fields preserve
the returned expressions for comparison. Seven overlap weighted
reductions. Task 0 checks 4g/Mno2, graph IDs 30, 42 and 48. Its
source digest and the weighted result already match the record in
families.json. The FORCER return for this task is an additional check.
The array uses four CPUs and 8 GiB per task.
A local replay of 4q/Md348 took 4.58 and 4.56 s with three TFORM
workers and 3.51 and 3.54 s with seven. All four outputs matched the
original byte for byte.

The [Slurm script](../../../../scripts/lean/n4lo_x40/dis/mit_reduce.sh)
stages each input in private scratch. The [worker](../../../../scripts/lean/n4lo_x40/dis/mit_reduce.py)
checks its size and SHA-256 before TFORM 5 and FORCER reduction. The MIT
smoke test reproduced the local `4q/Md291` record byte for byte. The
[collector](../../../../scripts/lean/n4lo_x40/dis/mit_collect.py) checks
the array index, source IDs, generator digest and FORM output before
publishing each completed record locally. Wolfram 15 assembly and the
independent projection check require all 99 four-loop records.

## Memory and restart

The Linux [batch launcher](../../../../scripts/lean/n4lo_x40/dis/batch.py)
uses the [memory guard](../../../../scripts/lean/n4lo_x40/dis/memory_guard.py).
It checks host availability and the remaining bytes under each finite
cgroup v2 limit every half second. The account charge includes other
sessions, page cache and RAM-backed files. The guard adds back half of
the inactive file cache remaining after subtracting dirty pages,
writeback and shared memory, with a floor of zero on this adjustment.
This is an estimate of reclaimable memory. Use disk-backed scratch.

The launcher serializes batches in this checkout, allows at most four
families concurrently and limits each process to 8 GiB of address space.
Starting a family requires at least 20 GiB of estimated headroom.
For parallel launches the guard also requires room for 8 GiB per active
or proposed family plus a 5 GiB reserve. Between 5 and 20 GiB, running
families continue. Below 5 GiB, the guard stops the newest family process
group and returns a failure status at the end of the batch. Rerun the
same command to validate completed JSON records and fill missing ones.
These controls apply to this launcher. Other jobs can still consume the
shared account budget between checks.

## Replay

Use the local FORM, FORCER and Wolfram 15 installations. Choose the
worker count within available capacity. Use a fresh scratch root for
a changed generator or reduction code. Rerunning an identical batch
reuses completed families.

~~~bash
set -e
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
w=$PWD/local/cache/n4lo_x40/dis
mkdir -p "$w/forcer"
python3 -B "$s/forcer/maps.py" "$w/forcer/maps"
python3 -B "$s/forcer/sectors.py" "$w/forcer/maps"
g++ -std=c++17 -O3 -march=native -fsanitize=signed-integer-overflow -fno-sanitize-recover=all -o "$w/trace" "$s/spin.cpp"
python3 -B "$s/check_memory_guard.py"
python3 -B "$s/batch.py" "$w/fast" 4 1q 1g 2q 2g 3q 3g 4q 4g
python3 -B "$s/collect.py" "$w" 4 "$w/check"
kernel=$HOME/programs/WolframEngine/15.0/Executables/WolframKernel
"$kernel" -noprompt -script "$s/assemble.wls" "$w/check/raw.json" "$w/check/coefficient.json"
python3 -B "$s/crosscheck.py" "$w/check" "$r/mixing/mixing.json"
~~~

For a direct FORM comparison use the same batch command with the
directory `"$w/direct"` and a selection such as `1q 1g 2q 2g 3q:Md121 3g:Md121`.
The first four-loop words can also be tested before any pinch removal.

~~~bash
python3 -B "$s/forward.py" 4 q "$w/test4q" 1
python3 -B "$s/forward.py" 4 g "$w/test4g" 1
python3 -B "$s/check_spin.py" "$w" 4q 4g
~~~
