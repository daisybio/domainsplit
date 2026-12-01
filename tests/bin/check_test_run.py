#!/usr/bin/env python3
"""Assert the invariants of a finished `-profile test` run against its outputs.

The nf-test file calls this and fails on a non-zero exit, so the assertions live
here rather than in Groovy: they are about *database contents*, which is what a
`-stub` path snapshot could never check, and they are the properties the
integration is supposed to guarantee.

Checked:

1. the expected `databases/<method>/<split>.sqlite3` set exists, and nothing else;
2. every split DB is a subset of the master and holds only its own split's DDIs;
3. `3did` never shares a source list with an external source (the protected-source
   drop rule) and no DDI is both positive and negative;
4. at least one external DDI kept several source labels (`PPIDM,PPIDM_Gold`), so
   the merge path is exercised, or the run is reported as not covering it;
5. every DDI in the master DB has instances for both families (the prune invariant);
6. the external test split holds only external DDIs, each represented by instance
   pairs whose parent proteins differ;
7. the reports exist, and reports/run_manifest.json's per-split counts match
   the master's membership;
7b. the computed PPIDM ran: reports/ppidm/ppidm_report.json has Gold pairs on
   both sides (the profile selects `PPIDM_Gold,INVERSE_PPIDM_Gold`), and
   reports/external_test_balance.tsv keeps equal, non-zero positive and
   negative totals (`external_test_balance = uniform`); the external test split
   holds both PPIDM and INVERSE_PPIDM DDIs;
8. every published embedding HDF5 satisfies the benchmark's own key contract --
   `h5[pfam_id][COALESCE(instance_id, 'r' || rowid)]` resolves for the
   master's domain instances -- and carries its root attributes. This is the seam
   that yields zero training rows *silently* if it drifts, so it is checked here
   as well as in tests/python/test_export_domain_embeddings.py;
9. column types survived insertion: `protein_protein_interaction.score` is REAL
   and `domain_protein_map.start_pos/end_pos` are INTEGER in every database (a
   TEXT score once crashed domainbenchmark's confidence filter mid-run);
10. minimal-leakage disjointness, exact positive overlap across test ratios,
    configured same-Pfam exclusion, and label/attrition reconciliation with the
    frozen instance CSVs when available;
11. structure (only when the run sliced any): every `has_structure = 1` triple
    resolves in structures/structures.h5 and the file holds nothing else; a
    z-score only sits on a row with a structure and is identical across every
    split row of its (method, instance pair); `ddi_interaction_confirmed` only
    votes on DDIs its method scored; each published scoring matrix is a
    symmetric 20x20 with frequencies summing to 1 and T_DB consistent; split
    databases carry only their own method's confirmation rows.

Usage: ``tests/bin/check_test_run.py --outdir results``
"""

import argparse
import csv
import json
import os
import sqlite3
import sys
from collections import Counter
from itertools import combinations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "bin"))
from split_io import read_instance_csv, read_instances_tsv

# `params.ppi_splitting_multi_negset = true` (the default) asks ppi-splitting for
# both ILP negative sets per ILP row, so each of those rows yields a plain
# directory and an `_hrni` one; `random` additionally gets `random_ilp` and
# `random_hrni` next to its uniform baseline: 7 method directories, 26 split
# databases. Set `--ppi_splitting_multi_negset false` and this drops back to 3 / 11.
# Published names, i.e. after publishedSplit() in workflows/domainsplit.nf: the
# 1:1 test set is named for its negative set's sampler -- uniform for `random`,
# the bias-matched ILP for the ILP rows -- and the 1:10 one is uniform
# everywhere (DATASET_AUDIT.md F1).
UNIFORM_SPLITS = ["train", "validation", "test_uniform_1_1", "test_uniform_1_10"]
MATCHED_SPLITS = ["train", "validation", "test_matched_1_1", "test_uniform_1_10"]
EXTERNAL_SPLITS = ["train", "validation", "test"]
EXPECTED = {
    "random": UNIFORM_SPLITS,
    "random_ilp": MATCHED_SPLITS,
    "random_hrni": MATCHED_SPLITS,
    "minimal_leakage": MATCHED_SPLITS,
    "minimal_leakage_hrni": MATCHED_SPLITS,
    "external_test": EXTERNAL_SPLITS,
    "external_test_hrni": EXTERNAL_SPLITS,
}
EXTERNAL_SOURCES = ("single_domain_ppi", "PPIDM", "INVERSE_PPIDM", "negatome")
# Token prefixes: PPIDM_<Class>, INVERSE_PPIDM_<Class>.
EXTERNAL_PREFIXES = ("PPIDM", "INVERSE_PPIDM")
# Root attributes export_domain_embeddings.py writes. There is no run identifier:
# the files key on the Pfam accession, which needs no cross-run guard.
EMBEDDING_ATTRS = ("model", "pooling", "dim", "dtype", "key_layout",
                   "n_domains", "n_instances")

failures = []
notes = []


def check(condition, message):
    if not condition:
        failures.append(message)


def sources_of(row):
    return {s.strip() for s in (row or "").split(",") if s.strip()}


def ddi_rows(conn):
    return conn.execute(
        "SELECT da.pfam_id, db.pfam_id, ddi.negative, ddi.source "
        "FROM domain_domain_interaction AS ddi "
        "JOIN domain AS da ON da.id = ddi.domain_id_a "
        "JOIN domain AS db ON db.id = ddi.domain_id_b"
    ).fetchall()


def check_layout(outdir):
    root = os.path.join(outdir, "databases")
    check(os.path.isdir(root), f"{root} does not exist")
    if not os.path.isdir(root):
        return {}
    found = {}
    for method in sorted(os.listdir(root)):
        splits = sorted(
            f[: -len(".sqlite3")] for f in os.listdir(os.path.join(root, method))
            if f.endswith(".sqlite3")
        )
        found[method] = splits
    check(set(found) == set(EXPECTED), f"method directories are {sorted(found)}, expected {sorted(EXPECTED)}")
    for method, splits in EXPECTED.items():
        check(found.get(method) == sorted(splits),
              f"databases/{method} holds {found.get(method)}, expected {sorted(splits)}")
    return found


def check_master(path, drop_homomer):
    conn = sqlite3.connect(path)
    rows = ddi_rows(conn)
    check(bool(rows), "the master database has no DDIs at all")

    seen_labels = {}
    merged = 0
    for pfam_a, pfam_b, negative, source in rows:
        check(not drop_homomer or pfam_a != pfam_b, f"same-Pfam DDI survived: {pfam_a}")
        sources = sources_of(source)
        check(sources, f"{pfam_a}/{pfam_b} has an empty source list")
        protected = {s for s in sources if s in ("3did", "sampled_negative")}
        external = {s for s in sources if s.startswith(EXTERNAL_PREFIXES) or s in EXTERNAL_SOURCES}
        check(not (protected and external),
              f"{pfam_a}/{pfam_b} mixes protected {sorted(protected)} with external {sorted(external)}")
        if len(sources) > 1:
            merged += 1
        key = tuple(sorted((pfam_a, pfam_b)))
        check(key not in seen_labels or seen_labels[key] == negative,
              f"{pfam_a}/{pfam_b} appears with both labels")
        seen_labels[key] = negative

    if merged == 0:
        notes.append("no DDI kept more than one source label, so the merge path is untested "
                     "by this fixture (expected when PPIDM predicts each pair under one class)")

    # The prune invariant: every family of every surviving DDI has an instance.
    orphans = conn.execute(
        "SELECT COUNT(*) FROM domain_domain_interaction AS ddi WHERE "
        "  ddi.domain_id_a NOT IN (SELECT domain_id FROM domain_protein_map) OR "
        "  ddi.domain_id_b NOT IN (SELECT domain_id FROM domain_protein_map)"
    ).fetchone()[0]
    check(orphans == 0, f"{orphans} DDIs survived with a family that has no domain instance")

    membership = conn.execute(
        "SELECT method, split, COUNT(*) FROM ddi_split_membership GROUP BY method, split"
    ).fetchall()
    got = {(m, s) for m, s, _n in membership}
    want = {(m, s) for m, splits in EXPECTED.items() for s in splits}
    check(got == want, f"ddi_split_membership covers {sorted(got)}, expected {sorted(want)}")
    for method, split, n in membership:
        check(n > 0, f"{method}/{split} has no membership rows")

    # Instance pairs of the external test split must have distinct parent proteins.
    bad = conn.execute(
        "SELECT COUNT(*) FROM ddi_split_membership AS m "
        "JOIN domain_protein_map AS a ON a.instance_id = m.instance_id_a "
        "JOIN domain_protein_map AS b ON b.instance_id = m.instance_id_b "
        "WHERE m.split = 'test' AND m.method LIKE 'external_test%' AND a.protein_id = b.protein_id"
    ).fetchone()[0]
    check(bad == 0, f"{bad} external-test instance pairs share a parent protein")

    external_test_ddis = conn.execute(
        "SELECT DISTINCT ddi.source FROM ddi_split_membership AS m "
        "JOIN domain_domain_interaction AS ddi ON ddi.id = m.ddi_id "
        "WHERE m.split = 'test' AND m.method LIKE 'external_test%'"
    ).fetchall()
    labels = set()
    for (source,) in external_test_ddis:
        sources = sources_of(source)
        check("3did" not in sources and "sampled_negative" not in sources,
              f"external test split holds a protected-source DDI ({source})")
        labels |= {"INVERSE_PPIDM" if s.startswith("INVERSE_PPIDM") else "PPIDM"
                   for s in sources if s.startswith(EXTERNAL_PREFIXES)}
    check(labels == {"PPIDM", "INVERSE_PPIDM"},
          f"the external test split's PPIDM labels are {sorted(labels)}, expected PPIDM and INVERSE_PPIDM")
    if not external_test_ddis:
        notes.append("the external test split is empty: no external DDI survived the fixture's "
                     "family selection")
    conn.close()
    return seen_labels


def check_splits(outdir, found, master_labels, master_conn):
    for method, splits in sorted(found.items()):
        for split in splits:
            path = os.path.join(outdir, "databases", method, f"{split}.sqlite3")
            conn = sqlite3.connect(path)
            rows = ddi_rows(conn)
            wrong_labels = sum(master_labels.get(tuple(sorted((a, b)))) != negative
                               for a, b, negative, _ in rows)
            check(wrong_labels == 0,
                  f"{method}/{split} has {wrong_labels} DDIs absent from the master or with a different label")
            in_split = conn.execute(
                "SELECT COUNT(*) FROM domain_domain_interaction AS ddi WHERE ddi.id NOT IN "
                "(SELECT ddi_id FROM ddi_split_membership WHERE method = ? AND split = ?)",
                (method, split),
            ).fetchone()[0]
            check(in_split == 0, f"{method}/{split} holds {in_split} DDIs not in that split")
            check(bool(rows), f"{method}/{split} is empty")
            expected = Counter(membership_rows(master_conn, method, split))
            actual = Counter(membership_rows(conn, method, split))
            check(expected == actual, f"{method}/{split}: split DB membership differs from master")
            foreign = conn.execute(
                "SELECT COUNT(*) FROM ddi_interaction_confirmed WHERE method != ?", (method,)
            ).fetchone()[0]
            check(foreign == 0, f"{method}/{split} carries {foreign} other methods' confirmation rows")
            check_types(conn, f"{method}/{split}")
            conn.close()


def check_types(conn, label):
    """Storage classes that consumers compare numerically."""
    bad_score = conn.execute(
        "SELECT COUNT(*) FROM protein_protein_interaction WHERE typeof(score) != 'real'"
    ).fetchone()[0]
    check(bad_score == 0, f"{label}: {bad_score} protein_protein_interaction.score values are not REAL")
    bad_pos = conn.execute(
        "SELECT COUNT(*) FROM domain_protein_map "
        "WHERE typeof(start_pos) != 'integer' OR typeof(end_pos) != 'integer'"
    ).fetchone()[0]
    check(bad_pos == 0, f"{label}: {bad_pos} domain_protein_map rows have non-INTEGER positions")
    bad_ddi = conn.execute(
        "SELECT COUNT(*) FROM ddi_interaction_confirmed WHERE typeof(ddi_id) != 'integer'"
    ).fetchone()[0]
    check(bad_ddi == 0, f"{label}: {bad_ddi} ddi_interaction_confirmed.ddi_id values are not INTEGER")


def membership_rows(conn, method, split):
    return conn.execute(
        "SELECT d.pfam_id, e.pfam_id, x.negative, m.instance_id_a, m.instance_id_b "
        "FROM ddi_split_membership m JOIN domain_domain_interaction x ON x.id = m.ddi_id "
        "JOIN domain d ON d.id = x.domain_id_a JOIN domain e ON e.id = x.domain_id_b "
        "WHERE m.method = ? AND m.split = ?",
        (method, split),
    )


def check_split_invariants(conn, found, parents):
    for method, splits in found.items():
        positives = {}
        units = {}
        for split in splits:
            if not (split.startswith("test_") or method.startswith("minimal_leakage")):
                continue
            rows = set(membership_rows(conn, method, split))
            if split.startswith("test_"):
                positives[split] = {(a, b, ia, ib) for a, b, negative, ia, ib in rows if not negative}
            if method.startswith("minimal_leakage"):
                families = {(a, b) for a, b, _, _, _ in rows}
                instances = {i for _, _, _, ia, ib in rows for i in (ia, ib)}
                unknown = instances - parents.keys()
                check(not unknown, f"{method}/{split}: {len(unknown)} unknown instances")
                units[split] = {
                    "families": {f for pair in families for f in pair},
                    "family pairs": families,
                    "instances": instances,
                    "parent proteins": {parents[i] for i in instances - unknown},
                }
        for left, right in combinations(positives, 2):
            for unit, lhs, rhs in (
                ("positive family pairs", {row[:2] for row in positives[left]},
                 {row[:2] for row in positives[right]}),
                ("positive instance pairs", positives[left], positives[right]),
            ):
                check(lhs == rhs, f"{method}: {left} vs {right}: {len(lhs ^ rhs)} differing {unit}")
        for left, right in combinations(units, 2):
            if left.startswith("test_") and right.startswith("test_"):
                continue
            for unit, values in units[left].items():
                shared = values & units[right][unit]
                check(not shared, f"{method}: {len(shared)} {unit} shared by {left} and {right}")


def check_frozen_labels(conn, bundle, found, report_path):
    """Reconcile pre-ingest CSV rows and rejected rows with published membership."""
    manifest_path = bundle / "bundle_manifest.json"
    if not manifest_path.is_file():
        notes.append("no frozen bundle available for source-label and rejected-row reconciliation")
        return
    with manifest_path.open() as fh:
        bundle_manifest = json.load(fh)
    entries = bundle_manifest["instance"]
    expected_splits = {(method, split) for method, splits in found.items() for split in splits
                       if not (method.startswith("external_test") and split == "test")}
    check(Counter((e["method"], e["split"]) for e in entries) == Counter(expected_splits),
          "frozen instance CSVs do not cover the expected ingested splits exactly once")

    # Membership is ingested before external source insertion and pruning.
    split_sources = {"3did", "sampled_negative"}
    surviving_labels = {tuple(sorted((a, b))): negative for a, b, negative, source in ddi_rows(conn)
                        if sources_of(source) & split_sources}
    with report_path.with_name("pruned_ddis.tsv").open(newline="") as fh:
        ingested_labels = surviving_labels | {
            tuple(sorted((row["pfam_a"], row["pfam_b"]))): int(row["negative"])
            for row in csv.DictReader(fh, delimiter="\t")
            if sources_of(row["source"]) & split_sources
        }

    instance_path = bundle / bundle_manifest["fetch"]["instances.tsv"]
    ingested_instances = {row["instance_id"] for row in read_instances_tsv(instance_path)}
    rejected = Counter()
    for entry in entries:
        method, split = entry["method"], entry["split"]
        expected = set()
        for ia, ib, label, fa, fb in read_instance_csv(bundle / entry["path"]):
            family = tuple(sorted((fa, fb)))
            negative = ingested_labels.get(family)
            if negative is None:
                reason = "no_ddi_row"
            elif negative != 1 - label:
                reason = "label_mismatch"
            elif ia not in ingested_instances or ib not in ingested_instances:
                reason = "unknown_instance"
            else:
                if family in surviving_labels:  # Pruning cascades to membership.
                    expected.add((*family, negative, *sorted((ia, ib))))
                continue
            rejected[(method, split, fa, fb, ia, ib, str(label), reason)] += 1
        actual = set(membership_rows(conn, method, split))
        check(expected == actual,
              f"{method}/{split}: {len(expected - actual)} missing and "
              f"{len(actual - expected)} unexpected labelled membership rows")

    with open(report_path, newline="") as fh:
        reader = csv.reader(fh, delimiter="\t")
        next(reader, None)
        reported = Counter(map(tuple, reader))
    check(rejected == reported, f"rejected split rows: {sum((rejected - reported).values())} missing "
          f"and {sum((reported - rejected).values())} unexpected report entries")
    if rejected:
        notes.append(f"reconciled {sum(rejected.values())} rejected instance rows")


def check_manifest(outdir, master):
    path = os.path.join(outdir, "reports", "run_manifest.json")
    if not os.path.exists(path):
        return  # reported as a missing report in main()
    with open(path) as fh:
        report = json.load(fh)
    manifest = report.get("split_counts", {})
    check(report.get("sampled_negatives_without_membership") == 0,
          "run manifest reports sampled negatives without membership")
    conn = sqlite3.connect(master)
    for method, split, negative, n, n_instances in conn.execute(
        "SELECT m.method, m.split, d.negative, COUNT(DISTINCT m.ddi_id), COUNT(*) "
        "FROM ddi_split_membership m JOIN domain_domain_interaction d ON d.id = m.ddi_id "
        "GROUP BY 1, 2, 3"
    ):
        key = "negatives" if negative else "positives"
        instance_key = "negative_instance_pairs" if negative else "positive_instance_pairs"
        counts = manifest.get(method, {}).get(split, {})
        for count_key, expected in ((key, n), (instance_key, n_instances)):
            actual = counts.get(count_key)
            check(actual == expected,
                  f"run_manifest.json says {method}/{split} has {actual} {count_key}, the master has {expected}")
    conn.close()


def check_ppidm(outdir):
    path = os.path.join(outdir, "reports", "ppidm", "ppidm_report.json")
    if os.path.exists(path):  # missing: reported in main()
        with open(path) as fh:
            classes = json.load(fh).get("classes", {})
        for label in ("PPIDM", "INVERSE_PPIDM"):
            n = classes.get(label, {}).get("Gold", {}).get("pairs", 0)
            check(n > 0, f"ppidm_report.json: {label} has no Gold pair; the fixture's planted "
                         "pairs did not come out (tests/bin/make_ppidm_fixtures.py)")
    path = os.path.join(outdir, "reports", "external_test_balance.tsv")
    if not os.path.exists(path):
        return
    with open(path) as fh:
        totals = {r["label"]: int(r["kept"]) for r in csv.DictReader(fh, delimiter="\t")
                  if r["source_token"] == "__total__"}
    check(totals.get("positive", 0) > 0 and totals.get("positive") == totals.get("negative"),
          f"external_test_balance.tsv keeps {totals}, expected equal non-zero positive and negative")


def structure_key(instance_id_a, instance_id_b):
    """structures.h5 key -- mirrors utils_struct.structure_h5_keys()."""
    return (f"{instance_id_a.split('_')[0]}_{instance_id_b.split('_')[0]}",
            f"{instance_id_a}__{instance_id_b}")


def check_structure(outdir, master):
    conn = sqlite3.connect(master)
    cols = {r[1] for r in conn.execute("PRAGMA table_info(ddi_split_membership)")}
    check({"has_structure", "z_score"} <= cols,
          f"ddi_split_membership lacks has_structure/z_score (has {sorted(cols)})")
    if not {"has_structure", "z_score"} <= cols:
        conn.close()
        return

    bad_flag = conn.execute(
        "SELECT COUNT(*) FROM ddi_split_membership WHERE has_structure NOT IN (0, 1)"
    ).fetchone()[0]
    check(bad_flag == 0, f"{bad_flag} membership rows have has_structure outside 0/1")
    z_without = conn.execute(
        "SELECT COUNT(*) FROM ddi_split_membership WHERE z_score IS NOT NULL AND has_structure = 0"
    ).fetchone()[0]
    check(z_without == 0, f"{z_without} membership rows carry a z_score but no structure")
    # One score per (method, instance pair), copied to every split row of it.
    z_split = conn.execute(
        "SELECT COUNT(*) FROM (SELECT 1 FROM ddi_split_membership WHERE has_structure = 1 "
        "GROUP BY method, ddi_id, instance_id_a, instance_id_b "
        "HAVING COUNT(DISTINCT z_score) > 1 "
        "    OR (COUNT(z_score) > 0 AND COUNT(z_score) < COUNT(*)))"
    ).fetchone()[0]
    check(z_split == 0, f"{z_split} (method, instance pair)s have different z-scores across splits")
    # has_structure is a property of the instance pair, not of the method.
    flag_split = conn.execute(
        "SELECT COUNT(*) FROM (SELECT 1 FROM ddi_split_membership "
        "GROUP BY ddi_id, instance_id_a, instance_id_b HAVING COUNT(DISTINCT has_structure) > 1)"
    ).fetchone()[0]
    check(flag_split == 0, f"{flag_split} instance pairs have has_structure set on some rows only")

    unscored_votes = conn.execute(
        "SELECT COUNT(*) FROM ddi_interaction_confirmed c WHERE NOT EXISTS ("
        "  SELECT 1 FROM ddi_split_membership m WHERE m.ddi_id = c.ddi_id "
        "  AND m.method = c.method AND m.z_score IS NOT NULL)"
    ).fetchone()[0]
    check(unscored_votes == 0, f"{unscored_votes} ddi_interaction_confirmed rows have no scored instance pair")
    bad_vote = conn.execute(
        "SELECT COUNT(*) FROM ddi_interaction_confirmed "
        "WHERE majority_confirmed NOT IN (0, 1) OR mean_confirmed NOT IN (0, 1)"
    ).fetchone()[0]
    check(bad_vote == 0, f"{bad_vote} ddi_interaction_confirmed rows hold a non-boolean vote")

    triples = conn.execute(
        "SELECT DISTINCT instance_id_a, instance_id_b FROM ddi_split_membership WHERE has_structure = 1"
    ).fetchall()
    scored_methods = [m for (m,) in conn.execute("SELECT DISTINCT method FROM ddi_interaction_confirmed")]
    conn.close()

    h5_path = os.path.join(outdir, "structures", "structures.h5")
    if not triples:
        notes.append("no membership row has a structure: structure was off, or no "
                     "af_metadata pair matched -- structure checks skipped")
        return
    check(os.path.exists(h5_path), f"{len(triples)} instance pairs have a structure but {h5_path} is missing")
    try:
        import h5py
    except ImportError:
        notes.append("h5py is not installed, so structures.h5 was not opened")
        h5py = None
    if h5py is not None and os.path.exists(h5_path):
        with h5py.File(h5_path, "r") as h5:
            want = {structure_key(a, b) for a, b in triples}
            have = {(g, d) for g in h5 for d in h5[g]}
            check(not (want - have), f"{len(want - have)} has_structure = 1 pairs are missing from structures.h5")
            check(not (have - want), f"structures.h5 holds {len(have - want)} slices no membership row claims")
            for group, dset in sorted(want & have)[:20]:
                raw = h5[group][dset][()].tobytes()
                check(raw[:2] == b"\x1f\x8b", f"structures.h5 {group}/{dset} is not gzip data")

    for method in scored_methods:
        check_scoring_matrix(outdir, method)


def check_scoring_matrix(outdir, method):
    root = os.path.join(outdir, "ddi_scoring")
    paths = {k: os.path.join(root, f"{method}.{k}") for k in ("c_ab_matrix.csv", "db_freq.csv", "t_db.txt")}
    missing = [k for k, v in paths.items() if not os.path.exists(v)]
    check(not missing, f"ddi_scoring/{method}: missing {missing}")
    if missing:
        return
    with open(paths["c_ab_matrix.csv"]) as fh:
        c_ab = {(r["aaA"], r["aaB"]): int(r["count"]) for r in csv.DictReader(fh)}
    check(len(c_ab) == 400, f"ddi_scoring/{method}.c_ab_matrix.csv has {len(c_ab)} cells, expected 400")
    asym = [k for k, v in c_ab.items() if c_ab.get((k[1], k[0])) != v]
    check(not asym, f"ddi_scoring/{method}.c_ab_matrix.csv is not symmetric ({len(asym)} cells)")
    with open(paths["db_freq.csv"]) as fh:
        total = sum(float(r["frequency"]) for r in csv.DictReader(fh))
    check(abs(total - 1.0) < 1e-6 or total == 0,
          f"ddi_scoring/{method}.db_freq.csv sums to {total}")
    with open(paths["t_db.txt"]) as fh:
        t_db = int(fh.read().strip())
    aas = sorted({a for a, _ in c_ab})
    expected = sum(c_ab[(a, a)] for a in aas) + 2 * sum(
        c_ab[(a, b)] for i, a in enumerate(aas) for b in aas[i + 1:])
    check(t_db == expected, f"ddi_scoring/{method}.t_db.txt is {t_db}, the matrix gives {expected}")


def check_embeddings(outdir, master):
    """Check every published embedding file against the benchmark's key contract."""
    root = os.path.join(outdir, "embeddings")
    if not os.path.isdir(root):
        notes.append("no embeddings/ directory: expected only when "
                     "--embedding_models_domainbench is empty")
        return
    files = sorted(f for f in os.listdir(root) if f.endswith(".h5"))
    check(bool(files), "embeddings/ exists but holds no .h5 file")
    if not files:
        return
    try:
        import h5py
    except ImportError:
        notes.append("h5py is not installed, so the embedding files were not opened")
        return

    conn = sqlite3.connect(master)
    instances = conn.execute(
        "SELECT d.pfam_id, COALESCE(m.instance_id, 'r' || m.rowid) "
        "FROM domain_protein_map AS m JOIN domain AS d ON d.id = m.domain_id"
    ).fetchall()
    conn.close()
    check(bool(instances), "the master database has no domain instances at all")

    for name in files:
        path = os.path.join(root, name)
        with h5py.File(path, "r") as h5:
            for attr in EMBEDDING_ATTRS:
                check(attr in h5.attrs, f"{name} is missing the root attribute {attr!r}")
            # Not every instance has to resolve -- --embedding_max_len drops the
            # long tail -- but the *shape* has to, or the benchmark skips silently.
            resolved = sum(
                1 for pfam_id, key in instances
                if pfam_id in h5 and key in h5[pfam_id]
            )
            check(resolved > 0,
                  f"{name} resolves none of the master's {len(instances)} "
                  "(pfam_id, instance_key) pairs -- the key layout has drifted")
            if 0 < resolved < len(instances):
                notes.append(f"{name} covers {resolved} of {len(instances)} domain instances "
                             "(the rest were dropped by --embedding_max_len or an OOM)")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--outdir", required=True)
    args = p.parse_args()

    master = os.path.join(args.outdir, "domainsplit.sqlite3")
    if not os.path.exists(master):
        structural_master = os.path.join(args.outdir, "dbstruct.sqlite3")
        if os.path.isfile(structural_master):
            master = structural_master
    check(os.path.exists(master), f"{master} does not exist")
    for report in ("reports/source_conflicts.tsv", "reports/pruned_ddis.tsv",
                   "reports/external_test_dropped.tsv",
                   "reports/ddi_source_attrition.tsv",
                   "reports/ddi_tier_breakdown.tsv",
                   "reports/external_test_balance.tsv",
                   "reports/ppidm/ppidm_report.json",
                   "reports/ppidm/ppidm_sources.tsv",
                   "reports/run_manifest.json"):
        check(os.path.exists(os.path.join(args.outdir, report)), f"missing {report}")

    check_ppidm(args.outdir)
    found = check_layout(args.outdir)
    if os.path.exists(master):
        manifest_path = Path(args.outdir) / "reports" / "run_manifest.json"
        manifest = json.loads(manifest_path.read_text()) if manifest_path.is_file() else {}
        params = manifest.get("params", {})
        master_labels = check_master(master, str(params.get("drop_homomer_ddi")).lower() == "true")
        conn = sqlite3.connect(master)
        check_splits(args.outdir, found, master_labels, conn)
        check_types(conn, "master")
        parents = dict(conn.execute("SELECT instance_id, protein_id FROM domain_protein_map"))
        check_split_invariants(conn, found, parents)
        bundle = Path(params.get("frozen_splits") or Path(args.outdir) / "frozen_splits")
        unresolved = Path(args.outdir) / "reports" / "unresolved_split_rows.tsv"
        check(unresolved.is_file(), f"missing {unresolved}")
        if unresolved.is_file():
            check_frozen_labels(conn, bundle, found, unresolved)
        conn.close()
        check_manifest(args.outdir, master)
        check_structure(args.outdir, master)
        check_embeddings(args.outdir, master)

    for note in notes:
        print(f"[check] note: {note}")
    if failures:
        for failure in failures:
            print(f"[check] FAIL: {failure}", file=sys.stderr)
        sys.exit(1)
    print(f"[check] ok: {sum(len(s) for s in found.values())} split databases")


if __name__ == "__main__":
    main()
