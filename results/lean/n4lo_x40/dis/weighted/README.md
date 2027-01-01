# Weighted DIS reduction at four loops

The inputs are the forward DIS amplitudes. The [driver](../../../../../scripts/lean/n4lo_x40/dis/weighted/reduce.py)
uses the four-loop part of the local JTJ reduction code. It shares
the scalar masters, 44 of the 99 pure-color routings and the conformal
interpretation with the JTJ project. Its diagram weights, projectors,
amplitudes and Wilson-coefficient calculation come from DIS. The
comparison with the finite JTJ answer takes place after assembly.

## Reduction

The [source](../../../../../scripts/lean/n4lo_x40/dis/weighted/source.py)
maps all occurrences of each directed momentum in the denominators and
the Clifford words. For repeated momenta the denominator powers add.
A check using vertex conservation and a second scaleless-sector test
covers each map, including 55 pure-color families with newly built maps.
The DIS_JET4 build of spin.cpp sums the signed products in the native
basis at scale 1024 and writes the sparse polynomial directly.

The four-loop solver sees an unshifted family with a virtual unit
bubble on the external line. Reduce its pinches with the three-loop
solver and add the direct master terms. For each master reconstruct a
rational function of d − 4 from Taylor expansions about d = 819781
modulo 998244353, 1000000097 and 999997099. Use 80 or 96 orders for
the first fit. Choose shorter fields by the actual numerator degree,
retaining at least six test terms. If an initial fit is too short,
the longer second field sets the denominator and the first field
remains a check. Difficult integer lifts use primitive factors and a
change of polynomial basis. Verify every Taylor coefficient, a separate
point at d = 734 modulo 1000003, the required master depths, the
convolution and the bare Laurent series.

The spectator bubble contributes 1/ε in the G convention. Shift the
Laurent powers by +1 before multiplying by
[exp(γ_E ε) Γ(1+ε) Γ(1−ε)² / Γ(2−2ε)]⁴.
There is no JTJ projector prefactor. The [conversion](../../../../../scripts/lean/n4lo_x40/dis/weighted/restore.py)
also checks the four independent unit bubbles against FORCER.

## Measurements and controls

| Pure input | FORCER seconds | Weighted reduction seconds | FORCER execution |
|---|---:|---:|---|
| 4g/Md390 | 154.12 | 32.09 | local, one core |
| 4q/Mno3 | 1984.43 | 154.78 | MIT, three TFORM workers |
| 4g/Mj1 | 1850.39 | 155.81 | MIT, three TFORM workers |

All three Laurent series agree through the finite term. The weighted
column measures one local core after source preparation. The MIT
comparisons include machine and I/O differences.

Five [weighted color sums](pilot.json) and a quartic interaction test matched [separate FORCER
reductions](controls.json) through the finite term, including all poles.
The table lists the divisor applied to each raw FORCER output. The two
single-adjoint weighted results also agreed byte for byte between MIT
and local runs.

| Family | Source | Divisor |
|---|---|---:|
| 4q/Md227 | FFFA exchange | 2 |
| 4q/Md400 | adjoint with gauge interactions | 2 |
| 4q/Md269 | FFAA exchange | 4 |
| 4g/Md268 | FAAA exchange | 24 |
| 4q/Md411 | QFA exchange | 1 |
| 4q/Md269 | QFA interaction, JJ 352 edge 8 | 2 |

### Multi-trace controls

The additional 15 entries in [controls.json](controls.json) cover all
ten flavor colors. The three Ffff families were each evaluated separately
and also checked as one sum. Three checks use gluon targets. All 15
[FORCER replays](../../../../../scripts/lean/n4lo_x40/dis/colors/check_flavor.py)
agree with the weighted solver through the finite term. They share the
graph input and tensor contraction. To repeat in a fresh directory, run

~~~bash
set -euo pipefail
s=scripts/lean/n4lo_x40/dis
w=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
export DIS_GLUE="$w/glue" DIS_PLAIN="$w/plain"
g++ -std=c++17 -O3 "$s/colors/glue.cpp" -o "$DIS_GLUE"
g++ -std=c++17 -O3 "$s/spin.cpp" -o "$DIS_PLAIN"
python3 -B "$s/colors/check_flavor.py"
~~~

For a repeated Lorentz index in one trace, anticommuting the first
gamma to the second reduces the length of the remaining Wick expansion.
For \(Y=\Gamma_1\cdots\Gamma_k\) this uses
\[
 \gamma^\mu Y\gamma_\mu=(-1)^k dY+
 2\sum_{i=1}^k(-1)^{i-1}\Gamma_1\cdots\widehat{\Gamma_i}\cdots\Gamma_k\Gamma_i .
\]
The hat omits that factor. For seaFFFf 4g/Md268, trace CPU time on the
same host fell from 303.69 to 7.45 seconds. This measures the trace only.
The weighted input matched the original 6,182 scalar rows byte for byte.
Five other families also reproduced their original scalar hashes. The
faster contraction passed 2,640 direct Clifford tests and reproduced
the complete two- and three-loop flavor sums.

## Four-loop color inputs

The [dispatch table](tasks.tsv) uses zero-based row indices and pins
the source hash for every family. The full single-adjoint projection
uses the crossed-chord weights and the cubic, gluon and ghost terms.
It has 60 quark and 43 gluon families. Md291 on a quark has zero
weight. On a gluon Md264, Md331, Md404, Md415 and Md422 have only
interaction terms. Retain all 4788 quark and 6720 gluon interaction
cuts, including 630 external ghost cuts. The coefficient of one
adjoint Casimir has a common divisor of two, applied once per family.
The [lower bare sums](../colors/lower/raw.json) and [subtraction and
matching](../colors/mixing/README.md) include the coupling correction
and the fixed-point dimension shift.

| Table rows | Projection | Scope | Families |
|---|---|---|---:|
| 0–102 | adjoint | single-adjoint bare longitudinal sums | 103 |
| 103–196 | FFAA | CF² CA² exchanges | 94 |
| 197–264 | FAAA | CF CA³ exchanges | 68 |
| 265–286 | QFA | dF dA / NF exchanges | 22 |

The last three sets still need interaction terms and the corresponding
subtraction and matching. The label FFFA on a standalone pilot means
only the exchange part of the single-adjoint sum.

## Reproduction

The compact checkout includes the shared four-loop solver, scalar
tables and graph inputs. The driver generates missing momentum maps
from the FORCER templates. The MIT build script lists the native dependencies
and mit_sources.py lists the Python, route and scalar data inputs.
Use a fresh directory for new builds. Start from the checkout root.

~~~bash
set -euo pipefail
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
w=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B "$s/weighted/tasks.py" | cmp - "$r/weighted/tasks.tsv"
python3 -B "$s/weighted/check.py"
python3 -B "$s/weighted/restore.py"
python3 -B "$s/weighted/check.py" "$r/weighted/pilot.json.gz" "$w/pilot.json"
cmp "$w/pilot.json" "$r/weighted/pilot.json"
bash "$s/weighted/mit_build.sh" "$w/bin" > "$w/build.sha256"
export DIS_TRACE="$w/bin/trace" DIS_JET4="$w/bin/jet4" DIS_SERIES2="$w/bin/series2"
export CF4_SHIFT="$w/bin/jet" CF4_PREPARE="$w/bin/jet.py"
python3 -B "$s/weighted/reduce.py" "$w" 4q/Md400 adjoint
cmp "$w/adjoint/4q/Md400/answer.json" <(python3 -c 'import json,sys;print(json.dumps(json.load(open(sys.argv[1]))["adjoint/4q/Md400"],sort_keys=True,separators=(",",":")))' "$r/weighted/pilot.json")
~~~

Collect into an empty directory. For a saved archive omit the final
input directory on the check.py command. The checker regenerates the
source fingerprints and replays the modular data. The sum requires
every family of the specified projection exactly once.

~~~bash
color=adjoint
out="$w/$color-check"
mkdir -p "$out"
python3 -B "$s/weighted/check.py" "$out/weighted.json.gz" "$out/checked.json" "$returns/$color"
python3 -B "$s/weighted/tasks.py" "$color" "$out/checked.json" "$out/raw.json"
python3 -B "$s/colors/mixing/assemble.py" "$r/raw.json" "$out/raw.json" > "$out/coefficient.json"
python3 -B "$s/colors/mixing/check.py" "$out/raw.json" "$out/coefficient.json"
~~~

For the pure channel pass the weighted output roots to check.py and
supply its checked.json as the optional fourth argument to collect.py.
The latter checks overlaps algebraically against the original FORCER
cache before the [standard assembly](../README.md).

## Execution on 2027-01-01

The remote root is
`/work/submit/anjiegao/x40_weighted_20270101_xbrQOVV2`.
The first adjoint arrays were 8151179, 8151180 and 8151181.
Exchange projections used 8151249, 8151250 and 8151251.
Each family requested one CPU for an Md family, three for an Mno
family and two for the remaining families, at 2 GiB per CPU and
six hours per task. The upper reduction is serial. Lower sectors use
the allocated CPUs. The task table has SHA-256
`fcd3ec8ebb9a98979709ff9aafb86fc91462f0108f538d4cb7f87bbdbe76a71e`.

The first driver failed to lift some master 2 numerators in the
ordinary polynomial basis. The revised basis reproduced all 260
previously computed test cases exactly. The retries in v2/retry.log
use the original indices and source hashes. Both versions check the
same scalar control and every Taylor coefficient. The revised job
also saves completed field images under partial on error.
The local scratch root is `/tmp/dis-weighted-xbrQOVV2`.
The pure assembly log is full/finish.log and MIT collection and
retry logs are full/mit.log and full/recover.log. The scratch
collectors operate only on the listed submissions. The original
TFORM array is tracked separately.

The collector received all 287 returns and finished replay at 07:35 CET.
A second local replay verified the modular data and all four bare sums.
See the [results and replay instructions](../colors/README.md).
The command below retrieves the original compact returns.

~~~bash
remote=/work/submit/anjiegao/x40_weighted_20270101_xbrQOVV2
returns=/tmp/dis-weighted-xbrQOVV2/returns
"$HOME/mit_cm.sh" rsync -az --exclude='*.lock' --exclude='*.tmp.*' "mit:$remote/returns/" "$returns/"
~~~

## Interaction arrays

The [interaction inputs](../colors/README.md#interaction-graphs) give 144
target and topology pairs. The momentum and sector checks accepted all
44 cached and 100 regenerated routings. The [job table](interaction.tsv)
contains 291 independent reductions. Its SHA-256 is
<code>2988506fb456f6170d4bf8a57522c082655584bd4018b5a5291fefbb0291f40f</code>.
Each job streams the contracted words into the spin-two trace.
Only the completed modular reductions and their small receipts return
from private scratch.

On 2027-01-01 MIT reproduced the local 4q/Md269 intQFA result
byte for byte. The separate FORCER calculation agrees through the
finite term. Index 66 uses this verified pilot.

| Slurm array | Zero-based indices | CPUs per job | GiB per job |
|---|---|---:|---:|
| 8153459 | 0–14 | 3 | 6 |
| 8153460 | 15–55 | 2 | 4 |
| 8153461 | 56–65, 67–290 | 1 | 2 |

All tasks have a six-hour limit. The collectors in the original scratch
directory and local/interaction record progress in watch.log. Each checks the
source digest, replays the modular images and applies the
[relations](relations.json) only after the required projections arrive.
The files in colors/FFAA, colors/FAAA and colors/QFA remain exchange-only.

The original 2 GiB allocations for intFAAA 4g/Md421 and 4g/Md417
ran out of memory in the trace. MIT retries 8153923_234 and
8153941_231 use four CPUs and 8 GiB each. Both retries passed the source checks. The [full sums](../colors/full) include exchange and interaction terms once each.

The intQFA 4g/Mno2 reduction (8153459_1) produced three fields of
96, 112 and 64 orders and the separate scalar control. The original
reconstruction failed on the numerator of master 2. After removal of
three rational factors the remaining degree was 48. Extending the
[homogeneous interpolation](../../../../../scripts/lean/n4lo_cf4/dressed3/homogeneous.py)
by directions \((2,3),(4,3)\) resolved the numerator with common
denominator 9720, preserving 12 spare bits per interpolation step.
All 16 reconstructed master coefficients passed every Taylor order
and the held-out control. These three fields suffice for the [archived
result](../colors/full/QFA/weighted.json.gz).

A separate fourth field (8154563_1, four CPUs, 8 GiB, prime 999994097)
confirmed all 16 coefficients and the QFA and FAAA detector results.
The driver can reuse
completed fields via DIS_RESUME pointing at the previous family
directory. It verifies the source, route and binary hashes before
using any saved field. An extended pilot reproduced the exact answer.
The offline [archive replay](../colors/README.md#combined-fourth-order-sums)
works without MIT or the scratch directories.

### Collection and replay

Run from the checkout root using the shared MIT connection. Each
collection needs complete coverage. The FAAA sum also requires the two
other interaction tables. The checks reject missing families, excess
families, wrong input hashes and changes to the parent and edge IDs.

~~~bash
set -euo pipefail
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
remote=/work/submit/anjiegao/x40_interaction_20270101_xbrQOVV2
w=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 -B "$s/weighted/check.py" --interaction
python3 -B "$s/weighted/interaction_tasks.py" "$w/relations.json" | cmp - "$r/weighted/interaction.tsv"
cmp "$w/relations.json" "$r/weighted/relations.json"
"$HOME/mit_cm.sh" rsync -az --exclude='*.lock' --exclude='*.tmp.*' "mit:$remote/returns/" "$w/returns/"
for c in QFA FFAA FAAA; do
    out="$w/full/$c"
    mkdir -p "$out"
    python3 -B "$s/weighted/check.py" "$out/weighted.json.gz" "$out/checked.json" "$w/returns/int$c"
    python3 -B "$s/weighted/interaction_tasks.py" "$c" "$w/full" "$out/raw.json"
done
python3 -B "$s/colors/mixing/quartic.py" "$w/full/QFA/raw.json"
python3 -B "$s/colors/mixing/higher.py" --lower "$r/colors/lower/FAA.json" "$w/full/FFAA/raw.json" "$w/full/FAAA/raw.json"
~~~

## Flavor arrays

On 2027-01-01 the MIT smoke test for seaFfff 4q/Md269 reproduced
the local result. Its index 89 supplies one of the 317 [family
records](sea.tsv). The table has SHA-256
<code>7c09cb739d73cf583a5a5ec0021b9c43d400ab756824e1225ae4d536897bf66a</code>.

| Slurm array | Zero-based indices | CPUs per job | GiB per job |
|---|---|---:|---:|
| 8154057 | 0–11 | 4 | 8 |
| 8154058 | 12–87 | 3 | 6 |
| 8154059 | 88, 90–316 | 1 | 2 |
| 8154405 | 2, retry of seaFS 4g/Mno1 | 6 | 12 |

The first attempt at index 2 stopped in lower sector 13 at the
1.8 GB process limit. The [driver](../../../../../scripts/lean/n4lo_x40/dis/weighted/reduce.py)
now splits a budget of 1.8 GB per allocated CPU among up to four
lower-sector workers. If a worker exhausts memory, it checks the failed
logs and retries those sectors serially using the available budget.
A forced retry reproduced the original pilot. The trace also reproduced
all 229 scalar rows of the pilot with the flush threshold lowered to 30.

The first group contains nonplanar families. The second group includes
large Md sources with at least 250 cuts and the other non-Md families.
Each task requests six hours. The [source calculation](../colors/flavor.md)
reproduces the lower-order singlet and sea terms. All 97 momentum maps
passed both the vertex and sector checks in an empty cache.

The collector under local/sea verified all 317 immutable results, including
the successful 8154405 retry. The last assembly passed at 09:26 CET.
The following commands independently fetch and replay the results. The collection order supplies the
[dependencies](sea_relations.json) of FAff, FFAf and FAAf.

~~~bash
set -euo pipefail
s=scripts/lean/n4lo_x40/dis
r=results/lean/n4lo_x40/dis
remote=/work/submit/anjiegao/x40_flavor_20270101_xbrQOVV2
w=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
"$HOME/mit_cm.sh" rsync -az --exclude='*.lock' --exclude='*.tmp.*' "mit:$remote/returns/" "$w/returns/"
for c in Ffff FFff FAff fS FS AS QFF FFFf FFAf FAAf; do
    out="$w/full/$c"
    mkdir -p "$out"
    python3 -B "$s/weighted/check.py" "$out/weighted.json.gz" "$out/checked.json" "$w/returns/sea$c"
    python3 -B "$s/weighted/sea_tasks.py" "$c" "$w/full" "$out/raw.json"
    python3 -B "$s/colors/mixing/flavor.py" "$r/colors/lower/flavor.json" "$out/raw.json" > "$out/coefficient.json"
done
~~~
