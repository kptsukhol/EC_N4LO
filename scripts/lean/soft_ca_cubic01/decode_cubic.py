#!/usr/bin/env python3
"""Decode the CUBIC01 FIRE `#output` table, allowing EXPLICIT SCALELESS ZEROS.

Bounded adaptation of scripts/lean/soft_chords_ibp/decode_fire_tables.py, which stays
byte-identical and is still the decoder for every earlier batch. Exactly one behaviour
changes, and it is the one this card names:

    the achieved decoder raises `row {nu} has no terms`.

That rule was correct for the earlier batches, whose inputs were already pruned of
scaleless sectors, so an empty right-hand side could only mean a decoding fault. The
CUBIC01 source request set is NOT pruned: it is the full frozen 41,306 rows, and FIRE
may legitimately return an explicit zero for a request that lies in a sector this
family's witnesses prove scaleless. Here an empty right-hand side is therefore decoded
as an explicit zero, kept as a row with an empty term list, and counted separately.

What does NOT change, and is if anything stricter:

  * an ABSENT requested row is still an error. A missing row is never zero.
  * explicit zeros are reported separately from solved rows, so the caller can check
    every one of them against this family's own scaleless witnesses; this script does
    not itself decide that a zero is justified.
  * every other fail-closed condition is retained: undecodable key, inconsistent
    duplicate, target-list mismatch.

`--regression-table` re-decodes an earlier batch's raw table and requires this decoder
to agree with the achieved one row for row, so the relaxation cannot have changed the
behaviour anything already published depends on.

Usage:
    python3 decode_cubic.py --tables RUN/reduction.tables --targets RUN/query_targets.wl \
        --out OUT/reduction_table.m [--gzip] [--zeros OUT/explicit_zeros.json]
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import re
import sys
from pathlib import Path

IDX = r"-?\d+(?:,-?\d+){8}"


def decode(tables: Path):
    lines = tables.read_text().splitlines()
    ni_re = re.compile(r"^\s*\{(\d{10,}),\{(\d+),\{(" + IDX + r")\}\}\},?\s*$")
    first_ni = next((i for i, l in enumerate(lines) if ni_re.match(l)), None)
    if first_ni is None:
        raise ValueError("no NITables section found; cannot decode packed keys")
    ct_txt, ni_txt = "\n".join(lines[:first_ni]), "\n".join(lines[first_ni:])

    ni = {}
    for l in ni_txt.splitlines():
        m = ni_re.match(l)
        if m:
            ni[m.group(1)] = tuple(int(x) for x in m.group(3).split(","))
    if not ni:
        raise ValueError("NITables section parsed empty")

    tok = re.compile(r"\{(\d{10,}),(?:\"([^\"]*)\")?")
    rows, cur = [], None
    for m in tok.finditer(ct_txt):
        enc, coeff = m.group(1), m.group(2)
        if coeff is None:
            if cur:
                rows.append(cur)
            cur = (enc, [])
        else:
            if cur is None:
                raise ValueError("coefficient term before any left-hand side")
            cur[1].append((enc, coeff))
    if cur:
        rows.append(cur)

    bad = [e for e, _ in rows if e not in ni] + [r for _, ts in rows for r, _ in ts if r not in ni]
    if bad:
        raise ValueError(f"{len(bad)} packed keys are absent from NITables")

    table, dup, zeros = {}, 0, []
    for enc, ts in rows:
        nu = ni[enc]
        if not ts:
            # THE ONE POLICY CHANGE. Not an error here: the frozen CUBIC01 request set
            # is unpruned, so FIRE can legitimately solve a scaleless request to zero.
            # Kept as a row with an empty right-hand side and reported separately; the
            # caller must justify each one against this family's witnesses.
            zeros.append(nu)
            if nu in table:
                if table[nu]:
                    raise ValueError(f"row {list(nu)} is both an explicit zero and nonzero")
                dup += 1
                continue
            table[nu] = []
            continue
        dec = [(ni[r], c) for r, c in ts]
        if nu in table:
            if sorted(table[nu]) != sorted(dec):
                raise ValueError(f"inconsistent duplicate rows for {list(nu)}")
            dup += 1
            continue
        table[nu] = dec
    return table, len(rows), dup, sorted(set(zeros))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tables", required=True)
    ap.add_argument("--targets", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--gzip", action="store_true", help="also write <out>.gz and drop the plain file")
    ap.add_argument("--zeros", help="write the explicit-zero index vectors to this JSON")
    ap.add_argument("--regression-table", help="an earlier batch's raw table; require this "
                                               "decoder to agree with the achieved one on it")
    args = ap.parse_args()

    # Regression rail: on an earlier batch's raw table this decoder must agree with the
    # achieved one exactly. If it does not, the relaxation changed something it must not.
    if args.regression_table:
        import importlib.util
        spec = importlib.util.spec_from_file_location(
            "achieved_decoder",
            Path(__file__).resolve().parents[3] / "scripts/lean/soft_chords_ibp/decode_fire_tables.py")
        ach = importlib.util.module_from_spec(spec); spec.loader.exec_module(ach)
        a_tab, a_rows, a_dup = ach.decode(Path(args.regression_table))
        m_tab, m_rows, m_dup, m_zeros = decode(Path(args.regression_table))
        same = (a_tab == m_tab and a_rows == m_rows and a_dup == m_dup and not m_zeros)
        print(f"regression vs achieved decoder on {args.regression_table}: "
              f"rows {a_rows}=={m_rows}, dup {a_dup}=={m_dup}, tables identical "
              f"{a_tab == m_tab}, explicit zeros found {len(m_zeros)} -> "
              f"{'AGREE' if same else 'DISAGREE'}")
        if not same:
            print("error: the explicit-zero relaxation changed the achieved behaviour", file=sys.stderr)
            return 1

    table, nrows, dup, zeros = decode(Path(args.tables))
    flat = re.sub(r"\s+", "", Path(args.targets).read_text())
    targets = [tuple(int(x) for x in g.split(",")) for g in re.findall(r"\{(" + IDX + r")\}", flat)]

    tset, keys = set(targets), set(table)
    missing, extra = sorted(tset - keys), sorted(keys - tset)
    if missing:
        print(f"error: {len(missing)} targets missing from the table, e.g. {missing[:3]}", file=sys.stderr)
        return 1
    if extra:
        print(f"error: {len(extra)} table rows outside the target list, e.g. {extra[:3]}", file=sys.stderr)
        return 1

    out = Path(args.out)
    body = ",\n".join(
        "{{%s},{%s}}" % (
            ",".join(map(str, nu)),
            ",".join('{{%s},"%s"}' % (",".join(map(str, m)), c) for m, c in table[nu]),
        )
        for nu in targets
    )
    text = "{\n" + body + "\n}\n"
    out.write_text(text)
    sha = hashlib.sha256(out.read_bytes()).hexdigest()
    plain_bytes = out.stat().st_size
    if args.gzip:
        with open(out, "rb") as f, gzip.open(str(out) + ".gz", "wb", compresslevel=9) as g:
            g.write(f.read())
        out.unlink()

    masters = sorted({m for ts in table.values() for m, _ in ts})
    ident = sorted(v for v, ts in table.items() if len(ts) == 1 and ts[0][0] == v and ts[0][1].strip() == "1")
    tc = [len(v) for v in table.values() if v]  # solved rows only; zeros counted apart
    if args.zeros:
        Path(args.zeros).write_text(json.dumps(
            {"scope": ("index vectors FIRE returned as EXPLICIT ZEROS. Each must be justified "
                       "against this family's own scaleless witnesses by the caller; this "
                       "decoder does not decide that. An ABSENT requested row is never zero "
                       "and is a hard error above."),
             "explicit_zero_rows": len(zeros),
             "index_vectors": [list(v) for v in zeros]}, indent=1) + "\n")
    summary = {
        "ctables_rows": nrows,
        "distinct_index_vectors": len(table),
        "consistent_duplicate_rows": dup,
        "targets": len(targets),
        "missing": 0,
        "extra": 0,
        "masters": len(masters),
        "master_index_vectors": [list(m) for m in masters],
        "identity_rows": len(ident),
        "identity_rows_equal_master_set": set(ident) == set(masters),
        "explicit_zero_rows": len(zeros),
        "solved_nonzero_rows": len(table) - len(zeros),
        "explicit_zero_policy": ("allowed here because the frozen request set is unpruned; "
                                 "each is checked against this family's witnesses downstream, "
                                 "and an absent requested row is still a hard error"),
        "rows_with_positive_slot9": sum(1 for v in table if v[8] > 0),
        "terms_per_row": {"min": min(tc), "max": max(tc), "mean": sum(tc) / len(tc)},
        "total_products": sum(tc),
        "plain_sha256": sha,
        "plain_bytes": plain_bytes,
    }
    print(json.dumps(summary, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
