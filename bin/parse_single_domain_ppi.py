#!/usr/bin/env python3
"""Infer positive DDIs from HIPPIE PPIs between two single-domain proteins.

A PPI contributes a positive DDI only when *both* interactors are reviewed human
proteins annotated with exactly one Pfam domain; the DDI is then the pair of
those two single domains.  Interactors are read from HIPPIE's **UniProt accession**
columns and nothing else: the accession is the identifier every other table in
this pipeline is keyed by, while an entry name (``AL1A1_HUMAN``) has to be
resolved through a second map, and gene names are ambiguous often enough that the
old resolver dropped them.

Emits the normalized external-DDI TSV (``negative=0, source='single_domain_ppi'``);
insertion happens later, in ``insert_external_sources.py``.

``HIPPIE-current.txt`` is ``uniprot_accession_A, uniprot_name_A, entrez_A,
uniprot_accession_B, uniprot_name_B, entrez_B, score, info``, and the accession
columns are located by name from the header. The older layout
(``name_A, entrez_A, name_B, entrez_B, score, info``) carries no accession at all
and is **rejected**, loudly: reading it at these offsets would put an entry name
where the score belongs, every row would fail to parse as a float, and the step
would report zero DDIs from a 170 MB input without erroring. A hard failure
naming the missing column is the only outcome that cannot be mistaken for "this
source contributed nothing".
"""

import argparse
import gzip
import math
import sys
from collections import Counter

from external_ddi_tsv import write_external_tsv


def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--hippie", required=True)
    p.add_argument("--swissprot-pfam", required=True,
                   help="PARSE_SWISSPROT's Entry/Pfam TSV(.gz), Pfam list ';'-joined")
    p.add_argument("--min-score", type=float, required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--versions", required=True)
    p.add_argument("--process-name", required=True)
    return p.parse_args()


def open_maybe_gzip(path):
    with open(path, "rb") as fh:
        magic = fh.read(2)
    return gzip.open(path, "rt") if magic == b"\x1f\x8b" else open(path, "rt")


def single_domain_proteins(path):
    """accession -> its one Pfam, for entries with exactly one *distinct* Pfam.

    The writer emits ``PF00001;`` (trailing ";"), so empty tokens are dropped
    before counting -- a raw split would see two tokens and lose every row.
    """
    single = {}
    with open_maybe_gzip(path) as fh:
        next(fh, None)  # header
        for line in fh:
            cols = line.rstrip("\n").split("\t")
            pfams = {p for p in cols[-1].split(";") if p} if len(cols) > 1 else set()
            if cols[0] and len(pfams) == 1:
                single[cols[0]] = pfams.pop()
    return single


def accession_columns(cols, suffix):
    return [i for i, c in enumerate(cols) if c.startswith("uniprot_accession") and c.endswith(suffix)]


def parse_score(text):
    try:
        return float(text)
    except ValueError:
        return math.nan


def read_pairs(lines, layout, single_domain, min_score):
    """``(pfam_pairs, stats)`` over HIPPIE's data lines."""
    col_a, col_b, col_score = layout

    def resolve_pfam(cols, index):
        """The single Pfam of the accession in column ``index``, else None."""
        if index >= len(cols):
            return None
        return single_domain.get(cols[index].strip())

    pairs, stats = [], Counter()
    for line in lines:
        cols = line.rstrip("\n").split("\t")
        if len(cols) <= col_score:
            continue
        stats["rows"] += 1
        score = parse_score(cols[col_score])
        if not math.isfinite(score):
            stats["unscored"] += 1
            continue
        if score < min_score:
            continue
        pfam_a = resolve_pfam(cols, col_a)
        pfam_b = resolve_pfam(cols, col_b)
        if pfam_a is None or pfam_b is None:
            stats["unresolved"] += 1
            continue
        pairs.append((pfam_a, pfam_b))
    return pairs, stats


def detect_layout(first_line):
    """``(col_a, col_b, col_score)`` from HIPPIE's header. Raises if it has none.

    Located by name rather than by offset: HIPPIE has changed its column set
    before, and a positional read of the wrong layout fails silently -- an entry
    name parses as a bad float, every row is skipped, and the step reports zero
    DDIs from a 170 MB file.
    """
    cols = [c.strip().lower() for c in first_line.rstrip("\n").split("\t")]
    if "score" not in cols:
        raise SystemExit(
            "ERROR: the HIPPIE file has no header row naming a 'score' column, so it "
            "is the older layout that carries no UniProt accessions. Supply "
            "HIPPIE-current.txt, whose columns are uniprot_accession_A, "
            "uniprot_name_A, entrez_A, uniprot_accession_B, uniprot_name_B, "
            "entrez_B, score, info."
        )
    a = accession_columns(cols, "_a")
    b = accession_columns(cols, "_b")
    # No positional fallback: on a header that names `score` but no accession
    # column, fixed offsets point at entrez ids (or at the score itself), nothing
    # resolves, and the step reports zero DDIs with exit 0.
    if not a or not b:
        missing = [n for n, found in (("uniprot_accession_A", a), ("uniprot_accession_B", b)) if not found]
        raise SystemExit(
            f"ERROR: the HIPPIE header names no {' / '.join(missing)} column "
            f"(columns: {', '.join(cols)}). This step reads interactors by UniProt "
            "accession only; supply HIPPIE-current.txt."
        )
    return a[0], b[0], cols.index("score")


def main():
    args = parse_args()

    single_domain = single_domain_proteins(args.swissprot_pfam)
    print(f"[single_domain_ppi] single-domain proteins: {len(single_domain)}", flush=True)

    with open_maybe_gzip(args.hippie) as fh:
        layout = detect_layout(fh.readline())
        col_a, col_b, col_score = layout
        print(
            f"[single_domain_ppi] accession columns: A={col_a} B={col_b} score={col_score}",
            flush=True,
        )
        # detect_layout only returns on a header row, so that line is consumed.
        pairs, stats = read_pairs(fh, layout, single_domain, args.min_score)
    if stats["rows"] and stats["unscored"] == stats["rows"]:
        raise SystemExit(
            f"{args.hippie}: no row has a numeric score in column {col_score} -- "
            "the column layout was detected wrongly, so no DDI would be reported"
        )

    print(f"[single_domain_ppi] hippie_rows={stats['rows']} score>= {args.min_score}: "
          f"single_domain_pairs={len(pairs)} unresolved_or_multi={stats['unresolved']} "
          f"unscored={stats['unscored']}", flush=True)

    rows = [(a, b, 0, "single_domain_ppi") for a, b in pairs]
    n = write_external_tsv(args.out, rows)
    print(f"[single_domain_ppi] wrote {n} rows to {args.out}", flush=True)

    with open(args.versions, "w") as f:
        f.write(f'"{args.process_name}":\n')
        f.write(f"    python: {sys.version.split()[0]}\n")


if __name__ == "__main__":
    main()
