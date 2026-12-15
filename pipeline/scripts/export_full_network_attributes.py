#!/usr/bin/env python3
"""Export accession-linked scientific attributes for the full PLSDB network."""

import csv
import gzip
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DATA = REPO.parent / "PlasmidSurfer"

SOURCE = DATA / "exports/integration_v1/PlasmidSurfer_Search_Index_72556.csv"
NODES = REPO / "wesbite/full_network/v1/nodes.json.gz"
OUTPUT = REPO / "wesbite/full_network/v1/attributes.json.gz"

COLUMNS = [
    "accession",
    "predicted_mobility",
    "replicons",
    "relaxase_types",
    "mpf_type",
    "orit_types",
    "amrfinder_record_count",
    "integron_element_count",
    "isescan_feature_count",
    "ta_distinct_loci",
]

def clean(value):
    value = str(value or "").strip()
    return value if value else None

def validated_count(row, field, status_field):
    if row.get(status_field) != "OK":
        return None

    value = clean(row.get(field))

    if value is None:
        raise ValueError(
            f"Missing confirmed count: {row['plasmid_id']} / {field}"
        )

    number = int(value)

    if number < 0:
        raise ValueError(f"Negative count: {field}")

    return number

def main():
    print("=== FULL PLASMIDSURFER SCIENTIFIC ATTRIBUTE EXPORT ===")

    with SOURCE.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        metadata = {}

        for row in reader:
            accession = row["plasmid_id"]

            if accession in metadata:
                raise ValueError(f"Duplicate accession: {accession}")

            metadata[accession] = row

    with gzip.open(NODES, "rt", encoding="utf-8") as handle:
        nodes = json.load(handle)

    assert len(nodes) == 72556
    assert len(metadata) == 72556

    records = []

    for node in nodes:
        accession = node[0]
        row = metadata.pop(accession)

        mobility_ok = row.get("mobtyper_status") == "OK"

        record = [
            accession,
            clean(row.get("predicted_mobility")) if mobility_ok else None,
            clean(row.get("replicons")) if mobility_ok else None,
            clean(row.get("relaxase_types")) if mobility_ok else None,
            clean(row.get("mpf_type")) if mobility_ok else None,
            clean(row.get("orit_types")) if mobility_ok else None,
            validated_count(
                row, "amrfinder_record_count", "amrfinder_status"
            ),
            validated_count(
                row, "integron_element_count", "integronfinder_status"
            ),
            validated_count(
                row, "isescan_feature_count", "isescan_status"
            ),
            validated_count(
                row, "ta_distinct_loci", "ta_status"
            ),
        ]

        records.append(record)

    assert not metadata, "Unmatched metadata accessions remain"

    payload = {
        "schema_version": 1,
        "source": "PLSDB_2024_05_31_v2",
        "row_count": len(records),
        "columns": COLUMNS,
        "rows": records,
        "notes": {
            "amr": "AMRFinderPlus annotation records, not unique genes.",
            "replicons": "Original MOB-typer assignments; not necessarily Inc groups.",
            "ta": "Computational Type II TA candidate loci.",
            "missing": "Null means unavailable or unresolved; zero means confirmed negative."
        }
    }

    with gzip.open(
        OUTPUT, "wt", encoding="utf-8", compresslevel=8
    ) as handle:
        json.dump(payload, handle, separators=(",", ":"), ensure_ascii=False)

    assert len(records) == 72556
    assert all(len(record) == len(COLUMNS) for record in records)

    examples = {
        record[0]: record
        for record in records
        if record[0] == "AP018579.2"
    }

    print("Plasmids:", len(records))
    print("Scientific attributes:", len(COLUMNS) - 1)
    print("Output:", OUTPUT)
    print("Compressed size:", round(OUTPUT.stat().st_size / 1048576, 2), "MiB")
    print("Example AP018579.2:", examples.get("AP018579.2"))
    print("Original analyses: UNCHANGED")
    print("Vercel production: UNCHANGED")
    print("ATTRIBUTE EXPORT: PASS")

if __name__ == "__main__":
    main()
