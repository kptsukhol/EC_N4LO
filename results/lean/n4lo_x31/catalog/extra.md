# Additional four-particle sectors

[extra.json.xz](extra.json.xz) extends the [original archive](native.json.xz)
for the other colors. The new archive records a SHA-256 digest of its
base, signed Kira project files and the exact rational functions of d.
Both archives use the same vector and polynomial [conventions](README.md).
The project list includes two previously reduced test sectors with six
additional orbits. Those sectors were reused from their completed tables.

Run these checks from the repository root with the catalog dependencies.

~~~sh
export PYTHONPATH="scripts/lean/n4lo_x31:${PYTHONPATH}"
python3 -B -m catalog.extra --test
python3 -B -m catalog.extra --verify
~~~

For assembly, call `catalog.extra.substitute(weights, root)` on the
generic-d combinations from `share_vrr.apply`. Use the archive path
as root for replay or the live scratch directory for partial work. For
multiple colors, obtain `known=catalog.extra.load(root)` once and pass
that dictionary via the `known` keyword. A missing term keeps its literal
signed label. Named integrals may still require basis conversion before
expansion in ε.

The incremental driver examines completed `first/vrun` and `second/vrun`
exports and replacements with matching IDs under `repair/vrun`. It reads
the actual right-hand sides and the initial source lists. It ignores
unwritten or partially written status files. Additional weighted keys can
be supplied as a JSON list in `extra/needed.json` next to those two runs.
For example, with two allocated CPUs and these directories under
`/tmp/x31-color`, run

~~~sh
python3 -B -m catalog.extra --plan
python3 -B -m catalog.extra --cpus 18,19 --watch 900
python3 -B -m catalog.extra --record
~~~

The watch interval is measured in seconds. The driver lets all projects
it launched finish and checks the resulting rows for newly exposed native
integrals. With no watch interval the driver handles currently available
work and exits at the first empty queue. The launch lock permits only one
scheduler per scratch root. A group file reserves its integral orbits
independently of export status, so a rerun cannot overwrite a live or
failed project. Missing terms are reported at the end. Completed rows
from the original and additional projects can reduce each other's
descendants. On simple cuts the scalar identity
$s_{ij}=s_{ijk}-s_{ik}-s_{jk}$ can replace a missing rank-one
integral if the other terms are available with the same routing.
The archive snapshots completed projects only. Primary coverage,
weighted sums and the final Laurent depth are checked separately.

For a bounded run through both primary plans, use
`python3 -B -m catalog.extra --cpus 18,19 --finish --watch 2400`.
When no further eligible sectors remain, this option writes a checked
scratch snapshot in `extra/latest.json.xz` and returns a nonzero status
if primary coverage is incomplete. The snapshot can be checked with
`python3 -B -m catalog.extra --verify /tmp/x31-color/extra/latest.json.xz`.
Use `--record` to update the published copy after collection.
