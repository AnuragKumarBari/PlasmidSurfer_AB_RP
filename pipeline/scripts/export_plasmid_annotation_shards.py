#!/usr/bin/env python3
"""Export accession-addressable, static scientific feature shards for PlasmidSurfer.

Reads only a fixed allowlist of public/computed annotation columns from the
independent master_v1 CSV exports. No BioSample, coordinates of collection,
patient data, or full PLSDB metadata are exported.

The output is 256 SHA-256-prefix shards plus a manifest, designed for
on-demand loading in a static website. Source files are never modified.
"""

from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import os
import sqlite3
import tempfile
from pathlib import Path


# Column labels are exported verbatim to preserve tool-specific terminology.
FIELDS = {
    "amrfinder": (
        "feature_id", "Element symbol", "Element name", "Start", "Stop",
        "Strand", "Type", "Subtype", "Class", "Subclass", "Method",
        "% Coverage of reference", "% Identity to reference",
        "Closest reference accession", "HMM accession",
    ),
    "mobtyper": (
        "feature_id", "rep_type(s)", "rep_type_accession(s)",
        "relaxase_type(s)", "relaxase_type_accession(s)", "mpf_type",
        "orit_type(s)", "predicted_mobility", "primary_cluster_id",
        "secondary_cluster_id", "predicted_host_range_overall_rank",
        "predicted_host_range_overall_name",
    ),
    "integronfinder": (
        "feature_id", "ID_integron", "element", "pos_beg", "pos_end",
        "strand", "type_elt", "annotation", "model", "type",
        "considered_topology",
    ),
    "isescan": (
        "feature_id", "family", "cluster", "isBegin", "isEnd", "isLen",
        "strand", "orfBegin", "orfEnd", "score", "E-value", "type", "tir",
    ),
    "ta": (
        "ta_locus_id", "gene_1", "gene_2", "preferred_toxin",
        "preferred_antitoxin", "role_assignment_status",
        "reference_support_class", "experimental_pair_count",
        "predicted_pair_count", "reciprocal_role_assignment",
        "competing_gene_partner", "gap_bp", "strand_agreement",
        "circular_neighbour", "reconstructed_component",
    ),
}

FILES = {
    "amrfinder": "amrfinder_features.csv",
    "mobtyper": "mobtyper_profiles.csv",
    "integronfinder": "integronfinder_elements.csv",
    "isescan": "isescan_features.csv",
    "ta": "ta_loci.csv",
}

MASTER_COUNTS = {
    "amrfinder": "amrfinder_features",
    "mobtyper": "mobtyper_rows",
    "integronfinder": "integronfinder_elements",
    "isescan": "isescan_features",
    "ta": "ta_distinct_loci",
}

EXTRA_MASTER = (
    "ta_annotation_negative", "ta_partner_supported_loci",
    "ta_experimental_reference_loci", "ta_reciprocal_loci",
    "ta_competing_partner_loci", "reconstructed_orf_count",
)


def shard_for(accession: str) -> str:
    return hashlib.sha256(accession.encode("utf-8")).hexdigest()[:2]


def dump_json(value) -> str:
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def read_csv(path: Path, required: tuple[str, ...]):
    if not path.is_file():
        raise FileNotFoundError(f"Required source file not found: {path}")
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        cols = set(reader.fieldnames or [])
        missing = set(required) - cols
        if missing:
            raise ValueError(f"{path.name}: missing columns {sorted(missing)}")
        yield from reader


def optional_value(raw: str | None):
    # Deliberately retain literals such as 'NA' or 'None' if emitted by tools.
    return None if raw is None or raw == "" else raw


def parse_count(raw: str | None, accession: str, column: str, status: str):
    if raw is None or raw == "":
        if status.upper() == "OK":
            raise ValueError(f"{accession}: {column} is blank although status is OK")
        return None
    try:
        value = int(raw)
    except (TypeError, ValueError) as error:
        raise ValueError(f"{accession}: invalid {column}={raw!r}") from error
    if value < 0:
        raise ValueError(f"{accession}: negative {column}={raw!r}")
    return value


def run(master_dir: Path, output_dir: Path, expected_plasmids: int) -> dict:
    if output_dir.exists():
        raise FileExistsError(
            f"Output exists: {output_dir}. Move/delete it explicitly before regenerating."
        )
    output_dir.parent.mkdir(parents=True, exist_ok=True)
    csv.field_size_limit(32 * 1024 * 1024)

    with tempfile.TemporaryDirectory(prefix=".annotation_shards_build_", dir=output_dir.parent) as tmp:
        tmpdir = Path(tmp)
        db = sqlite3.connect(tmpdir / "features.sqlite")
        try:
            db.execute("CREATE TABLE features (accession TEXT NOT NULL, layer TEXT NOT NULL, row_json TEXT NOT NULL)")
            master: dict[str, dict] = {}
            required_master = ("plasmid_id",) + tuple(
                field for layer in FILES for field in (layer + "_status", MASTER_COUNTS[layer])
            ) + EXTRA_MASTER
            for row in read_csv(master_dir / "master_plasmids.csv", required_master):
                accession = row["plasmid_id"]
                if not accession or accession in master:
                    raise ValueError(f"Blank or duplicate master accession: {accession!r}")
                status = {layer: (row[layer + "_status"] or "UNKNOWN") for layer in FILES}
                counts = {layer: parse_count(row[MASTER_COUNTS[layer]], accession,
                                             MASTER_COUNTS[layer], status[layer]) for layer in FILES}
                extras = {key: optional_value(row[key]) for key in EXTRA_MASTER}
                master[accession] = {"status": status, "counts": counts, "ta_qc": extras}

            if len(master) != expected_plasmids:
                raise ValueError(f"Master contains {len(master)} plasmids; expected {expected_plasmids}")

            observed = {layer: collections.Counter() for layer in FILES}
            totals = {}
            for layer, source in FILES.items():
                batch = []
                n = 0
                for row in read_csv(master_dir / source, ("plasmid_id",) + FIELDS[layer]):
                    accession = row["plasmid_id"]
                    if accession not in master:
                        raise ValueError(f"{source}: accession {accession!r} absent from master")
                    selected = [optional_value(row[key]) for key in FIELDS[layer]]
                    batch.append((accession, layer, dump_json(selected)))
                    observed[layer][accession] += 1
                    n += 1
                    if len(batch) == 5000:
                        db.executemany("INSERT INTO features VALUES (?,?,?)", batch)
                        batch.clear()
                if batch:
                    db.executemany("INSERT INTO features VALUES (?,?,?)", batch)
                totals[layer] = n
                print(f"Read {source}: {n:,} records", flush=True)
            db.commit()
            for accession, info in master.items():
                for layer in FILES:
                    actual = observed[layer][accession]
                    reported = info["counts"][layer]
                    if reported is None:
                        if actual:
                            raise ValueError(f"{accession}/{layer}: {actual} rows but count unresolved")
                    elif reported != actual:
                        raise ValueError(f"{accession}/{layer}: master count={reported}, exported rows={actual}")
            print("All per-plasmid feature counts match the master CSV.", flush=True)

            db.execute("CREATE INDEX features_lookup ON features (accession,layer)")
            db.commit()
            status_counts = {layer: dict(collections.Counter(m["status"][layer] for m in master.values())) for layer in FILES}
            shards = collections.defaultdict(list)
            for accession in master:
                shards[shard_for(accession)].append(accession)
            for bucket in range(256):
                shard = f"{bucket:02x}"
                shard_members = sorted(shards[shard])
                if not shard_members:
                    continue
                entries = {}
                for accession in shard_members:
                    entry = dict(master[accession])
                    features = {}
                    for layer, value in db.execute(
                        "SELECT layer,row_json FROM features WHERE accession=? ORDER BY rowid",
                        (accession,),
                    ):
                        features.setdefault(layer, []).append(json.loads(value))
                    if features:
                        entry["features"] = features
                    entries[accession] = entry
                (tmpdir / f"{shard}.json").write_text(
                    dump_json({"schema_version": 1, "shard": shard, "plasmids": entries}),
                    encoding="utf-8",
                )

            manifest = {
                "schema_version": 1,
                "source": "PLSDB 2024_05_31_v2 + independent annotation outputs",
                "shard_strategy": "first two hexadecimal characters of SHA-256(UTF-8 accession)",
                "plasmid_count": len(master),
                "feature_counts": totals,
                "status_counts": status_counts,
                "columns": {layer: list(fields) for layer, fields in FIELDS.items()},
                "annotation_status_is_not_validation": True,
                "notes": [
                    "AMRFinder rows are annotation records, not necessarily distinct resistance genes.",
                    "IntegronFinder rows are elements, not necessarily complete integrons.",
                    "TA loci are computational candidates; experimental-reference homology is not experimental validation.",
                    "Unresolved ISEScan results are missing, not negative.",
                    "Only tool-specific feature data are exported, not patient or sampling metadata.",
                ],
            }
            (tmpdir / "manifest.json").write_text(dump_json(manifest), encoding="utf-8")
            db.close()
            (tmpdir / "features.sqlite").unlink()
            # Rename the complete build only after all count checks have passed.
            os.replace(tmpdir, output_dir)
            print(f"READY: {len(master):,} plasmids across {len(list(output_dir.glob('??.json')))} static feature shards")
            print(f"Output: {output_dir}")
            return manifest
        finally:
            db.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--master-dir", type=Path, default=Path("../PlasmidSurfer/exports/master_v1"))
    parser.add_argument("--output", type=Path, default=Path("wesbite/annotations/v1"))
    parser.add_argument("--expected-plasmids", type=int, default=72556)
    args = parser.parse_args()
    run(args.master_dir, args.output, args.expected_plasmids)


if __name__ == "__main__":
    main()
