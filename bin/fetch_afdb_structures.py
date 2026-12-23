#!/usr/bin/env python3
"""UniProt-numbered atom37 coordinates from AlphaFold DB, for `--model esm3_structure`.

One AFDB monomer model (`AF-<accession>-F1-model_v<version>.pdb`) per parent
protein of a domain instance. AFDB numbers residues by UniProt position, so a
residue's `residue_index` *is* its UniProt position and no sequence alignment is
needed -- but the model was predicted from whatever sequence version UniProt had
then, so every placed residue's one-letter code is still compared against this
run's UniProt sequence (the flat-file `SQ`, via PARSE_SWISSPROT's FASTA). A
protein above `--max-mismatch-rate` is rejected: its numbering no longer means
what the instance ids assume.

Residues with pLDDT below `--min-plddt` are written as NaN. ESM3 masks a
residue with non-finite backbone out of its geometric attention, and
run_embeddings.py also sets its structure token to <mask>, so a low-confidence
region conditions on sequence only instead of on a coordinate guess.

Output:
  --output-h5  one float32 dataset per accession, shape (L, 37, 3), L = the
               UniProt sequence length, NaN where unresolved. Root attrs record
               the AFDB version and pLDDT cutoff.
  --report     one row per accession: status, coverage, mismatch rate, detail.

Downloads land in `<cache-dir>/afdb-v<version>/` (gzip), so a second run is a
read. A cached file that fails to parse is deleted and downloaded once more
before it is reported as `parse_failed`. Runs on a CPU node; the GPU task only reads the H5.
"""

import argparse
import gzip
import io
import os
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path

URL_TEMPLATE = "https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-model_v{version}.pdb"
BACKBONE = (0, 1, 2)  # N, CA, C in atom37 order
# AFDB serves files from a cloud bucket that answers 403, not 404, for some absent
# models (measured: all 1682 failures of an all_species_reviewed run, re-checked by curl).
NOT_IN_AFDB = ("403", "404")
REPORT_COLUMNS = ("uniprot_id", "status", "length", "residues_examined", "mismatch_rate", "coverage", "detail")


# ---------------------------------------------------------------------------
# Pure helpers (numpy only), unit-tested in tests/python/test_afdb_structures.py
# ---------------------------------------------------------------------------


def place_on_uniprot(residue_index, chain_seq, atom37, plddt, uniprot_seq, min_plddt):
    """Place a chain's residues at their UniProt positions.

    `residue_index` holds 1-based UniProt positions (AFDB numbering). Returns
    `(coords, examined, mismatch_rate)`: `coords` is (len(uniprot_seq), 37, 3)
    float32, NaN where nothing was placed or pLDDT < `min_plddt`. A residue
    whose position falls outside the UniProt sequence counts as a mismatch,
    since that is the same symptom: the model's numbering is not this sequence's.
    """
    import numpy as np

    coords = np.full((len(uniprot_seq), 37, 3), np.nan, dtype=np.float32)
    examined = mismatches = 0
    for i, pos in enumerate(residue_index):
        examined += 1
        if not 1 <= pos <= len(uniprot_seq) or chain_seq[i] != uniprot_seq[pos - 1]:
            mismatches += 1
            continue
        if plddt[i] >= min_plddt:
            coords[pos - 1] = atom37[i]
    return coords, examined, (mismatches / examined if examined else 1.0)


def backbone_resolved(coords):
    """Boolean (L,): residues whose N, CA and C are all finite."""
    import numpy as np
    return np.isfinite(coords[:, BACKBONE, :]).all(axis=(1, 2))


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------


def accessions_from_instance_fasta(path):
    """Parent accessions of `{family}_{accession}_{start}_{end}` FASTA headers."""
    accs = set()
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for line in fh:
            if line.startswith(">"):
                parts = line[1:].split()[0].rsplit("_", 3)
                if len(parts) == 4:
                    accs.add(parts[1])
    return accs


def uniprot_sequences(path, wanted):
    """`>sp|ACC|ID ...` FASTA (PARSE_SWISSPROT) -> {accession: sequence} for `wanted`."""
    seqs, acc, buf = {}, None, []
    with (gzip.open(path, "rt") if path.endswith(".gz") else open(path)) as fh:
        for line in fh:
            if line.startswith(">"):
                if acc in wanted:
                    seqs[acc] = "".join(buf)
                fields = line[1:].split("|")
                acc, buf = (fields[1] if len(fields) > 2 else line[1:].split()[0]), []
            else:
                buf.append(line.strip())
    if acc in wanted:
        seqs[acc] = "".join(buf)
    return seqs


def download(acc, version, cache_dir, session, retries=8, retry_wait=10.0):
    """`(path, status)`; status is cached / downloaded / 403 / 404 / error:<reason>.

    Same contract as fetch_string_links.download: a 404 (or AFDB's 403) is final at once, other
    failures are retried with doubling waits, and a file is only ever renamed
    into the cache complete. AFDB rate-limits a full run with 429s, so 8 attempts
    (~21 min of waits) and a numeric `Retry-After` is honoured when it is longer.
    """
    import requests

    name = f"AF-{acc}-F1-model_v{version}.pdb.gz"
    final = os.path.join(cache_dir, name)
    if os.path.exists(final) and os.path.getsize(final) > 0:
        return final, "cached"
    status, wait = None, 0.0
    for attempt in range(max(retries, 1)):
        if attempt:
            time.sleep(wait)
        wait = retry_wait * 2 ** attempt
        try:
            resp = session.get(URL_TEMPLATE.format(acc=acc, version=version), timeout=(30, 120))
            if str(resp.status_code) in NOT_IN_AFDB:
                return None, str(resp.status_code)
            resp.raise_for_status()
        except requests.RequestException as exc:
            code = getattr(exc.response, "status_code", None)
            status = f"error:HTTP{code}" if code else f"error:{type(exc).__name__}"
            retry_after = getattr(exc.response, "headers", {}).get("Retry-After", "")
            if retry_after.isdigit():  # the HTTP-date form is rare; doubling covers it
                wait = max(wait, float(retry_after))
            continue
        fd, tmp = tempfile.mkstemp(dir=cache_dir, prefix=f".{name}.", suffix=".part")
        try:
            with os.fdopen(fd, "wb") as raw, gzip.GzipFile(fileobj=raw, mode="wb") as out:
                out.write(resp.content)
            os.replace(tmp, final)
        except BaseException:
            if os.path.exists(tmp):
                os.unlink(tmp)
            raise
        return final, "downloaded"
    return None, status


def parse_model(path):
    """AFDB PDB -> (residue_index, sequence, atom37, plddt) via ESM's own parser.

    ESM's parser, so the atom37 layout is by construction the one ESM3's
    structure encoder expects. `is_predicted` reads the B-factor as pLDDT.
    """
    with gzip.open(path, "rt") as fh:
        pdb = fh.read()

    from esm.utils.structure import protein_chain
    from esm.utils.structure.protein_chain import ProteinChain

    chain = ProteinChain.from_pdb(io.StringIO(pdb), chain_id="A", is_predicted=True)
    # esm >= 3.4 divides the B-factor by PLDDT_B_FACTOR_SCALE (pLDDT in 0-1); older
    # esm returns it raw. --min-plddt is on AFDB's 0-100 scale, so undo the division.
    plddt = chain.confidence * getattr(protein_chain, "PLDDT_B_FACTOR_SCALE", 1.0)
    return chain.residue_index.tolist(), chain.sequence, chain.atom37_positions, plddt


def load_model(path, status, refetch):
    """`(model, status, detail)`; model is None when there is no file or it does not parse.

    A cached file that fails to parse is deleted and `refetch()` is tried once.
    """
    for retry in (status == "cached", False):
        if path is None:
            return None, status, status
        try:
            return parse_model(path), status, ""
        except ImportError:  # a broken esm install says nothing about the file: keep the cache
            raise
        except Exception as exc:  # per-protein, not fatal
            detail = f"{type(exc).__name__}: {exc}"[:200]
        if not retry:
            break
        Path(path).unlink(missing_ok=True)
        path, status = refetch()
    return None, "parse_failed", detail


def main() -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--domain-fasta", required=True, help="instance-keyed domain FASTA (sequences.fasta)")
    p.add_argument("--uniprot-fasta", required=True, help="PARSE_SWISSPROT's uniprot_sequences.fasta.gz")
    p.add_argument("--output-h5", required=True)
    p.add_argument("--report", required=True)
    p.add_argument("--version", type=int, required=True, help="AFDB model version, e.g. 6")
    p.add_argument("--min-plddt", type=float, required=True)
    p.add_argument("--max-mismatch-rate", type=float, required=True)
    p.add_argument("--cache-dir", default="", help="cache root; files land in <cache-dir>/afdb-v<version>/")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--versions", required=True)
    p.add_argument("--process-name", required=True)
    args = p.parse_args()

    import h5py
    import numpy as np
    import requests

    accs = sorted(accessions_from_instance_fasta(args.domain_fasta))
    seqs = uniprot_sequences(args.uniprot_fasta, set(accs))
    print(f"[afdb] {len(accs)} parent proteins, {len(seqs)} with a UniProt sequence", flush=True)

    cache_dir = os.path.join(args.cache_dir or os.getcwd(), f"afdb-v{args.version}")
    os.makedirs(cache_dir, exist_ok=True)
    session = requests.Session()
    fetchable = [a for a in accs if a in seqs]
    with ThreadPoolExecutor(max_workers=max(args.jobs, 1)) as pool:
        fetched = dict(zip(fetchable, pool.map(
            lambda a: download(a, args.version, cache_dir, session), fetchable)))
    # 429s come from the parallel burst; one serial pass gets most of them without a costly task retry
    for acc in [a for a, (_, s) in fetched.items() if s.startswith("error:")]:
        fetched[acc] = download(acc, args.version, cache_dir, session)

    rows, n_written, n_errors = [], 0, 0
    with h5py.File(args.output_h5, "w") as h5:
        h5.attrs["afdb_version"] = args.version
        h5.attrs["min_plddt"] = args.min_plddt
        for acc in accs:
            row = dict.fromkeys(REPORT_COLUMNS, "")
            row["uniprot_id"] = acc
            rows.append(row)
            if acc not in seqs:
                row["status"] = "no_uniprot_sequence"
                continue
            row["length"] = len(seqs[acc])
            model, status, row["detail"] = load_model(
                *fetched[acc], partial(download, acc, args.version, cache_dir, session))
            if status == "parse_failed":
                row["status"] = status
                continue
            if model is None:
                # AFDB has no F1 model for proteins over 2,700 residues, nor for
                # entries newer than its last sync: 404s, or 403s from its bucket.
                row["status"] = "not_in_afdb" if status in NOT_IN_AFDB else "download_failed"
                n_errors += status not in NOT_IN_AFDB
                continue
            residue_index, chain_seq, atom37, plddt = model
            coords, examined, rate = place_on_uniprot(
                residue_index, chain_seq, atom37, plddt, seqs[acc], args.min_plddt)
            row["residues_examined"], row["mismatch_rate"] = examined, f"{rate:.4f}"
            if rate > args.max_mismatch_rate:
                row["status"] = "sequence_mismatch"
                row["detail"] = f"model has {examined} residues, UniProt {len(seqs[acc])}"
                continue
            row["coverage"] = f"{backbone_resolved(coords).mean():.4f}"
            row["status"] = "ok"
            h5.create_dataset(acc, data=coords, compression="gzip")
            n_written += 1

    with open(args.report, "w") as f:
        f.write("\t".join(REPORT_COLUMNS) + "\n")
        for row in rows:
            f.write("\t".join(str(row[c]) for c in REPORT_COLUMNS) + "\n")

    print(f"[afdb] {n_written}/{len(accs)} proteins written; {n_errors} download error(s)", flush=True)
    with open(args.versions, "w") as f:
        import esm
        f.write(f'"{args.process_name}":\n')
        f.write(f"    python: {sys.version.split()[0]}\n")
        f.write(f"    esm: {esm.__version__}\n")
        f.write(f"    h5py: {h5py.__version__}\n")
        f.write(f"    numpy: {np.__version__}\n")
        f.write(f"    afdb: v{args.version}\n")

    # Nothing usable at all is a broken network or a wrong --version, never data.
    if accs and n_written == 0:
        print("[afdb] ERROR: no protein got a structure; see the report", file=sys.stderr)
        return 1
    # Any other failure is transient, not data: dropping the protein would make the H5 set vary by run.
    if n_errors:
        print(f"[afdb] ERROR: {n_errors} non-403/404 download failure(s); see the report", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
