# A finite sum with all six particles coupled

[Results](summary.json) refer to the 45 rows in the [pilot transfer](../top.json)
with no two-particle denominator. They include the detector terms. The
[regularity proof and reduction](../five_loop/README.md) permit evaluation at
\(d=4\). Polynomial division leaves 33 nonzero coefficients in this limit.
This is a separate contribution from the seven terms with a square of pair
denominators. Neither is a complete group.

| Integration | Unit-volume average | Estimated standard error |
|---|---:|---:|
| Original weighted integrand, scrambled Sobol | 89693.603 | 0.064 |
| Same samples, 13 Kira basis entries contracted after integration | 89666.6 | 21.9 |
| [Different phase-space sampling](check.json), original weights | 89666.6 | 102.5 |

The direct sum times \(V_6/(d-2)=1/5760\) gives
\(15.5718061\pm0.0000110\) in the bare longitudinal rate. The first two
rows use common points. Their paired difference is \(27.0\pm21.9\).
In the second row the sum of absolute weighted contributions is about 421
times the final magnitude. Errors use variation between independent scrambles
or independent batches. These are sampling estimates only. All three rows
share the signed transfer from the higher sector.

## Direct integration

Take \(A=p_1+p_2\), \(B=p_5+p_6\), \(P=A+B\). Work at \(P^2=1\)
and restore the total invariant mass by homogeneity. In the rest frame of
\(P\), \(u,v=A^0\pm|\mathbf A|\) with \(0<v<u<1\) have density
\(12(u-v)^2\). Write \(a=uv,\ b=(1-u)(1-v)\). The momenta 3 and 4
have energies \(f/2,g/2\) and independent directions. Let \(z\) be half
of one minus their relative cosine. Then
\(Q=q^2=1+f+g+fgz\). The remaining measure is
\(240fg\,df\,dg\,d\Omega_3\,d\Omega_4/Q^6\) with unit angular measures.
The power six follows from the scale integral over \(P^2\), and integrating
over \(f,g,z\) fixes 240.

For emission 3, \(c=A^0-|\mathbf A|\cos\theta_3\) is uniform on
\([v,u]\). Its two triple masses are \(a+fc,b+f(1-c)\). Changing the
angle to the logarithm of their ratio absorbs both denominators. Emission
4 uses the same change. Each integrand has mass degree \(-3\) in the
squared invariants, so it supplies \(Q^3\).

The 56 decay enters only linearly. Average each daughter momentum to \(B/2\).
Let \(V=q\cdot A\), \(\delta=\sqrt{V^2-aQ}\). The 12 decay in its rest
frame gives \(2q\cdot p_1=V-\delta\cos\theta\). The azimuthal average
requires only moments of \(1,\cos\theta,\cos^2\theta\) divided by this
linear factor. For example the zeroth moment is
\(\log[(V+\delta)/\sqrt{aQ}]/\delta\). The [integrand](../../../../../scripts/lean/n4lo_x40/six/finite/events.cpp)
uses the regular small-velocity series near \(\delta=0\).
The [verification](../../../../../scripts/lean/n4lo_x40/six/finite/verify.py)
derives the polynomial from the stored transfer and checks both known
corners, the volume, a permutation and the weighted Kira result. In
summary.json each pair lists the mean and the standard error. The masters
use the order and tag sign of [d4.json](../five_loop/d4.json).

The other simulation partitions into 123 and 456, symmetrizes over
\(3\leftrightarrow4\) and evaluates all 45 rows directly. It samples the
two masses by a Dirichlet distribution and biases the tag direction
logarithmically in the Doppler factor. It uses 8,192 batches of 8,192 events.

## Replay

Set transfer to the transfer.json.gz file from the [parent replay](../README.md).
The sample loop below is serial. Independent seed ranges can be run separately.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
s=scripts/lean/n4lo_x40/six/finite
w=$(mktemp -d)
g++ -fPIC -shared -O3 -march=native -Wall -Wextra "$s/events.cpp" -o "$w/all.so"
"$py" -B "$s/sample.py" "$w/all.so" 24 30 54 > "$w/full0"
"$py" -B "$s/sample.py" "$w/all.so" 26 70 86 > "$w/large0"
"$py" -B "$s/verify.py" "$transfer" "$w"
"$py" -B "$s/check.py" "$transfer"
~~~
