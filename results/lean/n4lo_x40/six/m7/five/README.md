# Repeated pair in the seven-mass cut

The [509 nonzero groups](plan.json) here have one repeated pair and six
different simple masses. The [121 five-body expressions](five.json.gz)
describe their collinear boundary. The [map](mapping.json) uses zero-based
indices among all 928 seven-mass keys. A null entry means the projected
massless boundary vanishes. All 509 full mass-dependent groups remain
outside the [partial sum](../../partial.json).

## Exact pair reduction

Set \(P=p_i+p_j,\ s=P^2\). All other mass denominators contain either
both legs or neither one. For the 377 groups with the tag outside this
pair the sum of the numerator and its \(i\leftrightarrow j\) image is
exactly twice its value at
\(s_{ik}=s_{jk}=P\cdot p_k\), with \(s_{ij}=s\) held fixed. Thus
the angular average reduces to this substitution. The counts for
\(23,34,45,56\) are \(55,104,71,147\). The 132 groups with \(ij=12\)
retain both momenta. In both cases polynomial division cancels exactly
one of the two \(s\) factors for every nonzero group. The remaining
numerators have degree five. The plan records their term counts and the
SHA-256 of the decompressed table in scratch. For an untagged pair the
first of its two labels now denotes \(P\) in dots with the other legs.

## Boundary at zero pair mass

At fixed generic remaining momenta put \(P^2=0\) in the reduced numerator
and the six other masses. When the tag is inside the pair, write
\(p_1=zP,\ p_2=(1-z)P\) and divide by \(z\) for the detector.
The quotient is polynomial of degree at most four in \(z\).
Integrate \(z^k\) as \((h)_k/(2h)_k\), \(h=1-\epsilon\). Forty-six of
the 132 averages vanish. The table uses the five-particle variables after
canonical relabeling of both masses and numerator. It includes an extra
polynomial \(D=(2h)_4\) to clear all moment denominators. The factor
\(x_1^{-1}\) remains explicit.

The [independent algebra check](../../../../../../scripts/lean/n4lo_x40/six/m7/five/check.py)
takes the linear coefficient of \(s\) in the original numerators,
averages over the 24 spectator permutations and uses an exact five-point
beta rule at \(d=8\). At the integer scalar products in the script this
gives \(620502640164037290097/135862136137728000000\) on both sides
after removing \(D\). It tests the polynomial and routing against the
source at a point, before the reduction. The five-body sector decomposition
gives 7,361 terms on 667 supports.

## Subtraction convention

Write the rate for these groups as
\[
 \frac{V_6}{d-2}\int_0^1 s^{h-2} F(s,d)\,ds .
\]
Here \(F\) includes the remaining phase-space measure and the single pole
in \(s\) has been extracted. Define the constant subtraction using the
pointwise boundary in the convergence domain and continue in \(d\).
Under the unit six-body phase average,
\[
 \langle s^k\rangle=\frac{(h)_k(2h)_k}{(5h)_k(6h)_k}.
\]
Equivalently \(s\) is a product of independent variables with beta shapes
\((h,4h)\) and \((2h,4h)\). The coefficient of \(s^{h-1}\) in its
density near zero is \(1/B(2h,4h)\). The remaining normalized phase
space there is the five-body one by ordinary two-body factorization.
Let \(T_5\) denote the integrated table including \(D V_5/(d-2)\).
The add-back is
\[
 B_{\rm edge}=-\frac{V_6}{V_5 B(2h,4h)\epsilon D}\,T_5
 =-\frac{e^{\gamma_E\epsilon}\Gamma(1-\epsilon)}
 {\epsilon\,\Gamma(2-2\epsilon)D}\,T_5 .
\]
The companion integral uses \(F(s,d)-F(0,d)\) with the same constant
profile over \(0<s<1\). Correlated soft and collinear limits can still
give poles there. The add-back alone cannot be used as the pole sum or
finite contribution of the 509 groups.

## Integrated subtraction

The [114 coefficients](coefficients.json.xz) from the
[five-particle tangent IBP](../../../../n4lo_x31/tangent/README.md)
multiply 27 inclusive and 87 tagged masters. The highest expansion order
needed is seven. Two [additional inverse moments](extra.json) were
computed from the cached differential and factored tables in the
[scalar catalog](../../../../n4lo_x31/tagged/README.md), retaining its
endpoint prescription including the small-energy projection for rows
462 and 653. The script checks the source hashes and every existing
coefficient before extending row 77 to \(\epsilon^3\) and row 83 to
\(\epsilon^2\). It also calculates the ordinary moments to these same
orders. The result for row 83 agrees with RRRR[27]. Row 77 has the
scalar integrand \(1/(s_{24}s_{1235})\) before tagging. Taking
\(x_4\sim\mathrm{Beta}(2h,3h)\) and \(s_{24}/x_4\sim\mathrm{Beta}(h,3h)\)
independently gives its exact ordinary moment
\[
 \frac{(5h-1)(5h-2)(4h-1)}{(2h-1)(3h-1)(h-1)} .
\]
The comparison through \(\epsilon^3\) is exact.

The [five-body result](complete.json) begins with
\(5760/\epsilon^4+42816/\epsilon^3\) and extends through \(\epsilon^1\).
The [analytic subtraction integral](term.json) in the bare \(B_4\)
convention evaluates to
\[
 -\frac{48}{\epsilon^5}-\frac{576}{\epsilon^4}
 -\frac{3242.0620276}{\epsilon^3}
 -\frac{11073.6184656}{\epsilon^2}
 -\frac{23740.9837846}{\epsilon}
 -19881.8149545+O(\epsilon).
\]
The first two coefficients are exact. Symbols in the full expression
follow the [Euler-sum and GPL conventions](../../../../n4lo_x31/tagged/README.md).

## Replay

Use the [original trace shards](../../trace/README.md). The pair
projection and beta moments use three processes. The tangent reduction
uses four. To replay from the five-body input, copy five.json.gz to the
work directory and start at sectors.py. The first tangent pass flags
two missing orders. The extension step uses the cached files, executable
and Euler-sum tables in /tmp/x31-tagged from the scalar catalog replay.
It leaves the previous catalog unchanged.

~~~bash
set -eo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONPATH=scripts/lean/n4lo_x31
py=/home/anjie/programs/venvs/top-eeec-v3/bin/python
s=scripts/lean/n4lo_x40/six/m7/five
r=results/lean/n4lo_x40/six/m7/five
source_dir=local/cache/n4lo_x40/trace/exact
w=$(mktemp -d)
"$py" -B "$s/project.py" "$source_dir" "$w"
cmp "$w/plan.json" "$r/plan.json"
"$py" -B "$s/boundary.py" "$w"
cmp "$w/five.json.gz" "$r/five.json.gz"
"$py" -B "$s/check.py" "$source_dir" "$w"
"$py" -B "$PYTHONPATH/sectors.py" 5 "$w/rrr.json" "$w/five.json.gz"
"$py" -B -m tangent "$w/rrr.json" "$w" --workers 4
"$py" -B "$s/extend.py" "$w"
"$py" -B "$s/term.py" "$w"
cmp "$w/term.json" "$r/term.json"
~~~
