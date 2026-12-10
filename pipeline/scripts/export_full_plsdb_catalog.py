#!/usr/bin/env python3
"""Generate a compact, public-safe static catalog from the PlasmidSurfer search index.

This exporter does not modify the source CSV or Ricardo's existing data.js.
It deliberately excludes exact coordinates, BioSample records, disease and
individual sample location strings from the published catalog. Every feature
count is a tool-output record count, not a count of distinct validated genes.

Run from the PlasmidSurfer application repository root:

    python3 pipeline/scripts/export_full_plsdb_catalog.py \\
      --input ../PlasmidSurfer/exports/integration_v1/PlasmidSurfer_Search_Index_72556.csv \\
      --output wesbite/full_plsdb_catalog.json
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import tempfile
from collections import Counter
from pathlib import Path

FIELDS = (
    'plasmid_id', 'species', 'length_bp', 'predicted_mobility',
    'amrfinder_record_count', 'integron_element_count',
    'isescan_feature_count', 'ta_distinct_loci', 'has_pling_distance',
    'isescan_status',
)
COLUMNS = ('accession', 'species', 'length_bp', 'mobility', 'amrfinder_records',
           'integron_elements', 'isescan_features', 'ta_candidate_loci',
           'has_pling_edge', 'isescan_status')
DEFAULT_INPUT = Path('../PlasmidSurfer/exports/integration_v1/PlasmidSurfer_Search_Index_72556.csv')
DEFAULT_OUTPUT = Path('wesbite/full_plsdb_catalog.json')


def as_int(value: str, column: str, accession: str) -> int:
    try:
        parsed = int(value)
    except (ValueError, TypeError) as error:
        raise ValueError(f'{accession}: invalid integer in {column}: {value!r}') from error
    if parsed < 0:
        raise ValueError(f'{accession}: negative value in {column}: {parsed}')
    return parsed


def convert_row(row: dict[str, str]) -> list:
    accession = (row['plasmid_id'] or '').strip()
    if not accession:
        raise ValueError('Encountered an empty plasmid_id')
    length = as_int(row['length_bp'], 'length_bp', accession)
    # A missing ISEScan count for an unresolved run means unknown, not zero.
    # Completed runs must still report a valid nonnegative integer.
    isescan_status = (row['isescan_status'] or '').strip()
    if not isescan_status:
        raise ValueError(f'{accession}: missing isescan_status')
    isescan_raw = (row['isescan_feature_count'] or '').strip()
    isescan_count = (None if not isescan_raw and isescan_status.upper() != 'OK'
                     else as_int(isescan_raw, 'isescan_feature_count', accession))
    counts = [as_int(row[k], k, accession) for k in FIELDS[4:6]]
    counts.extend([isescan_count, as_int(row['ta_distinct_loci'],
                                        'ta_distinct_loci', accession)])
    pling = as_int(row['has_pling_distance'], 'has_pling_distance', accession)
    if pling not in (0, 1):
        raise ValueError(f'{accession}: PLING status must be 0 or 1')
    return [accession, row['species'], length, row['predicted_mobility'],
            *counts, pling, row['isescan_status']]


def export_catalog(source: Path, destination: Path, expected: int = 72_556) -> dict:
    if not source.is_file():
        raise FileNotFoundError(f'Missing search index: {source}')
    rows = []
    seen: set[str] = set()
    statuses: Counter[str] = Counter()
    with source.open(newline='', encoding='utf-8-sig') as file:
        reader = csv.DictReader(file)
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError('Source file has missing or duplicate CSV headers')
        missing = sorted(set(FIELDS) - set(reader.fieldnames))
        if missing:
            raise ValueError(f'Missing required fields: {missing}')
        for raw in reader:
            row = convert_row(raw)
            if row[0] in seen:
                raise ValueError(f'Duplicate accession: {row[0]}')
            seen.add(row[0])
            statuses[row[9]] += 1
            rows.append(row)
    if expected and len(rows) != expected:
        raise ValueError(f'Expected {expected:,} plasmids; found {len(rows):,}')
    rows.sort(key=lambda r: r[0])
    payload = {
        'schema_version': 1,
        'source': 'PLSDB 2024_05_31_v2 and independently generated annotations',
        'count': len(rows),
        'columns': list(COLUMNS),
        'rows': rows,
        'notes': {
            'amrfinder_records': 'Annotation records; not distinct resistance genes.',
            'integron_elements': 'IntegronFinder elements; not necessarily complete integrons.',
            'isescan_features': 'Predicted IS features; null means count unavailable for an unresolved run. Check isescan_status.',
            'ta_candidate_loci': 'Computationally predicted Type II TA loci, not validated systems.',
            'has_pling_edge': 'Indicates at least one reported PLING distance, not full typing coverage.',
            'location': 'Detailed locations intentionally excluded from static public catalog.',
        },
    }
    destination.parent.mkdir(parents=True, exist_ok=True)
    # Ensure an incomplete export never replaces a previously valid catalog.
    fd, tmp_name = tempfile.mkstemp(prefix='.full_plsdb_catalog_', suffix='.json',
                                    dir=destination.parent)
    try:
        with os.fdopen(fd, 'w', encoding='utf-8') as file:
            json.dump(payload, file, ensure_ascii=False, separators=(',', ':'), allow_nan=False)
            file.write('\n')
        os.replace(tmp_name, destination)
    finally:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
    return {'plasmids': len(rows), 'with_pling_edge': sum(row[8] for row in rows),
            'isescan_status_counts': dict(sorted(statuses.items())),
            'output_bytes': destination.stat().st_size}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, default=DEFAULT_INPUT)
    parser.add_argument('--output', type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument('--expect', type=int, default=72_556,
                        help='Expected record count (0 disables this check, for test fixtures)')
    args = parser.parse_args()
    result = export_catalog(args.input, args.output, args.expect)
    print('=== FULL PLSDB STATIC CATALOG READY ===')
    print(json.dumps(result, indent=2))
    print(f'Output: {args.output}')
    print('Existing PlasmidSurfer graph and scoring files unchanged.')


if __name__ == '__main__':
    main()
