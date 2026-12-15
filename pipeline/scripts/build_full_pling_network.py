#!/usr/bin/env python3
"""Build a compact full-PLSDB PLING network without modifying source data."""

import csv
import gzip
import heapq
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
DATA = REPO.parent / "PlasmidSurfer"

METADATA = DATA / "exports/integration_v1/PlasmidSurfer_Search_Index_72556.csv"
DISTANCES = DATA / "all_plasmids_distances.tsv"
OUTPUT = DATA / "exports/full_network_v1"

K_NEIGHBORS = 5


def main():
    print("=== FULL PLASMIDSURFER NETWORK BUILDER ===", flush=True)

    assert METADATA.is_file(), f"Missing metadata: {METADATA}"
    assert DISTANCES.is_file(), f"Missing distances: {DISTANCES}"

    with METADATA.open(newline="", encoding="utf-8") as handle:
        metadata = list(csv.DictReader(handle))

    accessions = [row["plasmid_id"] for row in metadata]
    lookup = {acc: i for i, acc in enumerate(accessions)}

    assert len(lookup) == len(metadata), "Duplicate plasmid accessions"
    assert len(metadata) == 72556, "Unexpected PLSDB cohort size"

    n = len(metadata)

    print(f"Plasmids: {n:,}", flush=True)

    parent = list(range(n))
    rank = [0] * n
    degree = [0] * n
    nearest = [[] for _ in range(n)]
    forest = []

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a, b):
        ra, rb = find(a), find(b)

        if ra == rb:
            return False

        if rank[ra] < rank[rb]:
            ra, rb = rb, ra

        parent[rb] = ra

        if rank[ra] == rank[rb]:
            rank[ra] += 1

        return True

    def keep_neighbor(a, b, distance):
        heap = nearest[a]
        entry = (-distance, -b)

        if len(heap) < K_NEIGHBORS:
            heapq.heappush(heap, entry)
        elif entry > heap[0]:
            heapq.heapreplace(heap, entry)

    count = 0

    with DISTANCES.open(newline="", encoding="utf-8") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        required = {"plasmid_1", "plasmid_2", "distance"}
        assert required.issubset(reader.fieldnames or []), (
            "Unexpected PLING distance columns"
        )

        for row in reader:
            a = lookup.get(row["plasmid_1"])
            b = lookup.get(row["plasmid_2"])

            if a is None or b is None:
                raise ValueError("PLING accession outside the PLSDB cohort")

            if a == b:
                raise ValueError("Unexpected self-relationship")

            distance = int(row["distance"])

            if distance < 0:
                raise ValueError("Negative PLING distance")

            count += 1
            degree[a] += 1
            degree[b] += 1

            keep_neighbor(a, b, distance)
            keep_neighbor(b, a, distance)

            if union(a, b):
                forest.append((min(a, b), max(a, b), distance))

            if count % 2_000_000 == 0:
                print(f"Processed {count:,} relationships", flush=True)

    print(f"PLING relationships processed: {count:,}", flush=True)

    # Keep the streaming spanning forest to preserve connectivity.
    # This is NOT a minimum spanning tree.
    edges = {
        (a, b): (distance, 1)
        for a, b, distance in forest
    }

    # Supplement with each plasmid's nearest reported PLING neighbors.
    for a, heap in enumerate(nearest):
        for negative_distance, negative_b in heap:
            b = -negative_b
            distance = -negative_distance

            key = (min(a, b), max(a, b))
            edges.setdefault(key, (distance, 0))

    roots = [find(i) for i in range(n)]

    active_roots = sorted({
        roots[i] for i in range(n) if degree[i] > 0
    })

    components = {
        root: i + 1
        for i, root in enumerate(active_roots)
    }

    nodes = []

    for i, row in enumerate(metadata):
        nodes.append([
            accessions[i],
            row.get("species", ""),
            row.get("length_bp", ""),
            degree[i],
            components.get(roots[i]) if degree[i] else None
        ])

    edge_rows = [
        [a, b, distance, is_forest]
        for (a, b), (distance, is_forest) in sorted(edges.items())
    ]

    covered = sum(d > 0 for d in degree)
    uncovered = n - covered

    summary = {
        "dataset": "PLSDB_2024_05_31_v2",
        "total_plasmids": n,
        "total_pling_relationships": count,
        "plasmids_with_reported_relationships": covered,
        "plasmids_without_reported_relationships": uncovered,
        "graph_connected_components_with_edges": len(components),
        "visualization_edges": len(edge_rows),
        "spanning_forest_edges": len(forest),
        "nearest_neighbors_per_plasmid": K_NEIGHBORS,
        "community_method": (
            "Connected components of all supplied PLING edges; "
            "not official PLING community assignments."
        ),
        "visualization_note": (
            "Displayed edges are a subset of reported PLING relationships. "
            "The spanning forest is streaming-derived, not minimum-weight."
        ),
        "missing_relationship_note": (
            "No reported relationship does not establish biological isolation."
        )
    }

    OUTPUT.mkdir(parents=True, exist_ok=True)

    with gzip.open(OUTPUT / "nodes.json.gz", "wt", encoding="utf-8") as handle:
        json.dump(nodes, handle, separators=(",", ":"), ensure_ascii=False)

    with gzip.open(OUTPUT / "edges.json.gz", "wt", encoding="utf-8") as handle:
        json.dump(edge_rows, handle, separators=(",", ":"))

    with (OUTPUT / "summary.json").open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2)

    print("\n=== GRAPH EXPORT SUMMARY ===")
    print(json.dumps(summary, indent=2))
    print(f"\nOutput: {OUTPUT}")
    print("BUILD COMPLETE — ORIGINAL NETWORK UNCHANGED")


if __name__ == "__main__":
    main()
