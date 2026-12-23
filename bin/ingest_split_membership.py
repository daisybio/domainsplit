#!/usr/bin/env python3
"""Record which DDIs and which instance pairs belong to which ``(method, split)``.

Reads ppi-splitting's instance-level split CSVs (``protein1,protein2,label,
family1,family2``, where ``protein1``/``protein2`` are instance ids) and fills
``ddi_split_membership``.  That table exists for one reason: it turns
SUBSET_SPLIT_DB into a pure SQL filter, so a single module can replace all three
of the old splitter modules.

Both labels are recorded.  A ``label=1`` pair is a 3did DDI, a ``label=0`` pair
is one INGEST_SAMPLED_NEGATIVES has just inserted; either way the family pair
already has a row in ``domain_domain_interaction`` by the time this runs, so a
row with no DDI row (``no_ddi_row``) or an unknown instance
(``unknown_instance``) is a wiring error, not data.  Unresolved rows -- those two
``label_mismatch`` below, which *is* data, and ``incomplete_row`` (an empty
instance or family field) -- are counted and written to a report rather than
dropped silently. A known instance whose family is neither of the row's two
stops the run.

``ddi.negative`` **is** the published label -- a split database carries no label
column, so a pair is positive there iff ``ddi.negative = 0``.  A CSV row whose
label contradicts it would therefore be published as the opposite class, which is
reachable whenever ppi-splitting's samplers draw a pair that 3did already holds as
a positive (they exclude only the current split's positives; see
``ingest_sampled_negatives.py``).  Such rows are dropped with
``reason=label_mismatch`` rather than recorded.  DATASET_AUDIT.md F3.  In
practice the dropped rows are negatives, so an affected 1:1 test set ends up a
few negatives short of exactly 1:1 (4 pairs on the 2026-09 run).

Split names arrive already published; see ``split_io``.
"""

import argparse
import csv
import sqlite3
import sys
from collections import Counter

from ddi_db_utils import canonical_pair
from split_io import parse_split_spec, read_instance_csv

UNRESOLVED_COLUMNS = ["method", "split", "family_a", "family_b", "instance_a", "instance_b", "label", "reason"]


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--db", required=True, help="domainsplit SQLite (modified in place)")
    p.add_argument("--split", required=True, action="append", metavar="METHOD:SPLIT:PATH",
                   help="instance-level split CSV (*_instances.csv), repeatable")
    p.add_argument("--unresolved-out", required=True)
    p.add_argument("--versions", required=True)
    p.add_argument("--process-name", required=True)
    return p.parse_args()


def ddi_ids_by_pair(conn):
    """``{(pfam_a, pfam_b): (ddi_id, negative)}`` keyed by canonicalised pair.

    ``negative`` rides along because it is the label this row will be published
    under, and it has to be checked against the CSV's own label.
    """
    return {
        canonical_pair(a, b): (ddi_id, negative)
        for ddi_id, a, b, negative in conn.execute(
            "SELECT ddi.id, da.pfam_id, db.pfam_id, ddi.negative "
            "FROM domain_domain_interaction AS ddi "
            "JOIN domain AS da ON da.id = ddi.domain_id_a "
            "JOIN domain AS db ON db.id = ddi.domain_id_b"
        )
    }


def instance_families(conn):
    return dict(conn.execute(
        "SELECT m.instance_id, d.pfam_id FROM domain_protein_map AS m "
        "JOIN domain AS d ON d.id = m.domain_id WHERE m.instance_id IS NOT NULL"
    ))


def check_families(path, row, instances):
    inst_a, inst_b, _, fam_a, fam_b = row
    for inst in (inst_a, inst_b):
        if instances.get(inst, fam_a) not in (fam_a, fam_b):
            raise SystemExit(
                f"ERROR: {path}: row {','.join(map(str, row))}: instance {inst} belongs to "
                f"{instances[inst]}, not to a declared family"
            )
    if inst_a in instances and inst_b in instances:
        actual = canonical_pair(instances[inst_a], instances[inst_b])
        if actual != canonical_pair(fam_a, fam_b):
            raise SystemExit(
                f"ERROR: {path}: row {','.join(map(str, row))}: the instances belong to "
                f"{'/'.join(actual)}, not to the declared pair"
            )


def drop_reason(row, found, instances):
    """Why a complete row is not recorded, else None."""
    inst_a, inst_b, label, _, _ = row
    if found is None:
        return "no_ddi_row"
    if int(found[1]) != (1 - int(label)):
        return "label_mismatch"
    if inst_a not in instances or inst_b not in instances:
        return "unknown_instance"
    return None


def collect(specs, ddi_id_of, instances):
    """``(membership_rows, unresolved_rows, stats)``.

    Instance pairs are canonicalised alongside their families so a pair written
    as ``(B, A)`` in one split and ``(A, B)`` in another produces one row.
    """
    rows, unresolved, stats = set(), [], Counter()
    for spec in specs:
        method, split, path = parse_split_spec(spec)
        n_before = len(rows)
        for row in read_instance_csv(path):
            inst_a, inst_b, label, fam_a, fam_b = row
            stats["rows"] += 1
            if not all((inst_a, inst_b, fam_a, fam_b)):
                found, reason = None, "incomplete_row"
            else:
                check_families(path, row, instances)
                found = ddi_id_of.get(canonical_pair(fam_a, fam_b))
                reason = drop_reason(row, found, instances)
            # `continue` IS the drop: the row never reaches ddi_split_membership,
            # so a label_mismatch loses the pair instead of publishing it as the
            # class opposite to the one it was sampled as.
            if reason:
                unresolved.append((method, split, fam_a, fam_b, inst_a, inst_b, label, reason))
                stats[reason] += 1
                continue
            first, second = sorted((inst_a, inst_b))
            rows.add((found[0], method, split, first, second))
        n = len(rows) - n_before
        stats["recorded"] += n
        print(f"[membership] {method}/{split}: {n} instance pairs", flush=True)
    return sorted(rows), unresolved, stats


def main():
    args = parse_args()

    conn = sqlite3.connect(args.db)
    conn.execute("PRAGMA foreign_keys=ON")
    conn.execute("PRAGMA journal_mode=OFF")
    conn.execute("PRAGMA synchronous=OFF")

    rows, unresolved, stats = collect(args.split, ddi_ids_by_pair(conn), instance_families(conn))

    conn.executemany(
        "INSERT OR IGNORE INTO ddi_split_membership"
        "(ddi_id, method, split, instance_id_a, instance_id_b) VALUES (?, ?, ?, ?, ?)",
        rows,
    )
    conn.commit()

    with open(args.unresolved_out, "w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", lineterminator="\n")
        writer.writerow(UNRESOLVED_COLUMNS)
        writer.writerows(unresolved)

    for key in ("rows", "recorded", "no_ddi_row", "unknown_instance", "label_mismatch", "incomplete_row"):
        print(f"[membership] {key} = {stats[key]}", flush=True)
    for method, split, n, n_ddis in conn.execute(
        "SELECT method, split, COUNT(*), COUNT(DISTINCT ddi_id) "
        "FROM ddi_split_membership GROUP BY method, split ORDER BY method, split"
    ):
        print(f"[membership] {method}/{split} = {n} pairs over {n_ddis} DDIs", flush=True)
    conn.close()

    if stats["label_mismatch"]:
        print(
            f"[membership] WARNING: {stats['label_mismatch']} rows carried a label that "
            f"contradicts domain_domain_interaction.negative and were DROPPED; see "
            f"{args.unresolved_out} (reason=label_mismatch). Each is a pair the negative "
            "sampler drew that a protected source already holds with the opposite label -- "
            "publishing it would have flipped its class. See INGEST_SAMPLED_NEGATIVES' "
            "negative_positive_collisions.tsv for the family pairs.",
            flush=True,
        )

    if stats["no_ddi_row"] or stats["unknown_instance"]:
        print(
            f"[membership] WARNING: {stats['no_ddi_row'] + stats['unknown_instance']} rows did not "
            f"resolve; see {args.unresolved_out}. Every split row should already have a DDI row "
            "(3did for label=1, sampled_negative for label=0) and both instances in "
            "domain_protein_map, so this points at a wiring problem, not at the data.",
            flush=True,
        )

    with open(args.versions, "w") as f:
        f.write(f'"{args.process_name}":\n')
        f.write(f"    python: {sys.version.split()[0]}\n")
        f.write(f"    sqlite3: {sqlite3.sqlite_version}\n")


if __name__ == "__main__":
    main()
