#!/usr/bin/env python3
"""Build validated full reduced-network scientific downloads."""

import csv
import gzip
import hashlib
import json
from pathlib import Path
from datetime import datetime, timezone

SITE = Path("wesbite/full_network/v1")
OUTPUT = Path(
    "../PlasmidSurfer/exports/full_network_v1/downloads_v1"
)

NODE_COLUMNS = [
    "accession",
    "species",
    "length_bp",
    "source_pling_relationship_count",
    "connected_component_id",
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

EDGE_COLUMNS = [
    "source",
    "target",
    "dcj_distance",
    "is_spanning_forest_edge",
]


def read_gzip_json(path):
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        return json.load(handle)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def number_or_none(value):
    if value is None or value == "":
        return None
    return int(value)


def main():
    print("=== PLASMIDSURFER FULL-NETWORK EXPORT ===", flush=True)

    nodes_path = SITE / "nodes.json.gz"
    edges_path = SITE / "edges.json.gz"
    attrs_path = SITE / "attributes.json.gz"
    summary_path = SITE / "summary.json"

    for path in (nodes_path, edges_path, attrs_path, summary_path):
        assert path.is_file(), f"Missing: {path}"

    nodes = read_gzip_json(nodes_path)
    edges = read_gzip_json(edges_path)
    attributes = read_gzip_json(attrs_path)
    summary = json.loads(summary_path.read_text(encoding="utf-8"))

    assert len(nodes) == summary["total_plasmids"] == 72556
    assert len(edges) == summary["visualization_edges"] == 277086
    assert len(attributes["rows"]) == len(nodes)
    assert attributes["row_count"] == len(nodes)

    assert attributes["columns"] == [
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

    print("PASS: Source dimensions validated", flush=True)

    node_records = []
    accessions = set()

    for index, (node, annotation) in enumerate(
        zip(nodes, attributes["rows"])
    ):
        assert len(node) == 5
        assert len(annotation) == 10

        accession = node[0]

        assert accession == annotation[0]
        assert accession not in accessions

        accessions.add(accession)

        record = {
            "accession": accession,
            "species": node[1],
            "length_bp": number_or_none(node[2]),
            "source_pling_relationship_count": number_or_none(node[3]),
            "connected_component_id": number_or_none(node[4]),
            "predicted_mobility": annotation[1],
            "replicons": annotation[2],
            "relaxase_types": annotation[3],
            "mpf_type": annotation[4],
            "orit_types": annotation[5],
            "amrfinder_record_count": number_or_none(annotation[6]),
            "integron_element_count": number_or_none(annotation[7]),
            "isescan_feature_count": number_or_none(annotation[8]),
            "ta_distinct_loci": number_or_none(annotation[9]),
        }

        node_records.append(record)

    print(
        f"PASS: {len(node_records):,} scientific node records",
        flush=True
    )

    edge_records = []
    seen_edges = set()
    forest_count = 0

    for row in edges:
        assert len(row) == 4

        source_index, target_index, distance, forest = row

        assert isinstance(source_index, int)
        assert isinstance(target_index, int)
        assert 0 <= source_index < len(nodes)
        assert 0 <= target_index < len(nodes)
        assert source_index != target_index

        assert isinstance(distance, int)
        assert 0 <= distance <= 269
        assert forest in (0, 1, False, True)

        key = tuple(sorted((source_index, target_index)))
        assert key not in seen_edges
        seen_edges.add(key)

        forest_count += int(forest)

        edge_records.append({
            "source": nodes[source_index][0],
            "target": nodes[target_index][0],
            "dcj_distance": distance,
            "is_spanning_forest_edge": int(forest),
        })

    assert forest_count == summary["spanning_forest_edges"]

    print(
        f"PASS: {len(edge_records):,} PLING edges",
        flush=True
    )
    print(
        f"PASS: {forest_count:,} spanning-forest edges",
        flush=True
    )

    metadata = {
        "schema_version": 1,
        "application": "PlasmidSurfer",
        "dataset": "PLSDB_2024_05_31_v2",
        "export_scope": "complete_reduced_visualization_network",
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "total_plasmids": len(node_records),
        "exported_edges": len(edge_records),
        "original_pling_relationships":
            summary["total_pling_relationships"],
        "spanning_forest_edges": forest_count,
        "relationship_method": "PLING",
        "edge_metric": "DCJ distance",
        "network_direction": "undirected",
        "node_columns": NODE_COLUMNS,
        "edge_columns": EDGE_COLUMNS,
        "scientific_notes": [
            "The visualization network is a reduced subset of original PLING relationships.",
            "The spanning forest is streaming-derived, not minimum-weight.",
            "Connected components are not official PLING community assignments.",
            "Plasmids without reported relationships remain included as nodes.",
            "Missing relationships do not establish biological isolation.",
            "AMRFinderPlus counts represent annotation records, not unique genes.",
            "TA counts represent computational candidate loci.",
            "Missing annotation counts remain null, not zero.",
            "Mash and BLASTn hits are not PLING/DCJ edges.",
        ],
        "source_sha256": {
            path.name: sha256(path)
            for path in (nodes_path, edges_path, attrs_path, summary_path)
        },
    }

    assert not OUTPUT.exists(), (
        f"Output already exists; refusing overwrite: {OUTPUT}"
    )

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)

    staging = OUTPUT.with_name(OUTPUT.name + ".staging")

    assert not staging.exists(), (
        f"Staging directory already exists: {staging}"
    )

    staging.mkdir()

    prefix = "PlasmidSurfer_FullReduced_72556"

    node_file = staging / f"{prefix}_nodes.csv.gz"
    edge_file = staging / f"{prefix}_edges.csv.gz"
    json_file = staging / f"{prefix}_network.json.gz"
    metadata_file = staging / f"{prefix}_metadata.json"

    def write_csv(path, records, columns):
        with gzip.open(
            path, "wt", encoding="utf-8", newline=""
        ) as handle:
            writer = csv.DictWriter(handle, fieldnames=columns)
            writer.writeheader()
            writer.writerows(records)

    write_csv(node_file, node_records, NODE_COLUMNS)
    write_csv(edge_file, edge_records, EDGE_COLUMNS)

    print("PASS: Compressed CSV files written", flush=True)

    with gzip.open(json_file, "wt", encoding="utf-8") as handle:
        json.dump({
            "metadata": metadata,
            "nodes": node_records,
            "edges": edge_records,
        }, handle, ensure_ascii=False, separators=(",", ":"))

    metadata_file.write_text(
        json.dumps(metadata, indent=2) + "\n",
        encoding="utf-8"
    )

    print("PASS: Compressed JSON network written", flush=True)

    # Independently reread every generated data format.
    with gzip.open(node_file, "rt", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames == NODE_COLUMNS
        assert sum(1 for _ in reader) == len(nodes)

    with gzip.open(edge_file, "rt", encoding="utf-8") as handle:
        reader = csv.DictReader(handle)
        assert reader.fieldnames == EDGE_COLUMNS
        assert sum(1 for _ in reader) == len(edges)

    verified = read_gzip_json(json_file)

    assert verified["metadata"] == metadata
    assert verified["nodes"] == node_records
    assert verified["edges"] == edge_records

    print("PASS: Independent CSV and JSON readback", flush=True)

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    staging.rename(OUTPUT)

    print("\n=== GENERATED DOWNLOADS ===")

    for path in sorted(OUTPUT.iterdir()):
        print(
            f"{path.name}: {path.stat().st_size / 1048576:.2f} MiB"
        )

    print("\n============================================")
    print("VALIDATION: PASS")
    print(f"Plasmids: {len(nodes):,}")
    print(f"Reduced PLING edges: {len(edges):,}")
    print(f"Original PLING relationships: {summary['total_pling_relationships']:,}")
    print("Output:", OUTPUT.resolve())
    print("Original datasets: UNCHANGED")
    print("Website: UNCHANGED")
    print("Vercel production: UNCHANGED")
    print("============================================")


if __name__ == "__main__":
    main()
