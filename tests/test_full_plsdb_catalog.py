"""Unit tests for the standalone full-PLSDB web index exporter.

Run: python3 -m unittest discover -s tests -p 'test_full_plsdb_catalog.py' -v
"""
import csv
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / 'pipeline/scripts/export_full_plsdb_catalog.py'
spec = importlib.util.spec_from_file_location('full_plsdb_export', SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def good_row(accession):
    return {
        'plasmid_id': accession, 'species': 'Klebsiella pneumoniae',
        'length_bp': '187000', 'predicted_mobility': 'conjugative',
        'amrfinder_record_count': '4', 'integron_element_count': '1',
        'isescan_feature_count': '9', 'ta_distinct_loci': '2',
        'has_pling_distance': '1', 'isescan_status': 'OK',
        'location_name': 'Do not publish this sample location',
        'BIOSAMPLE__BIOSAMPLE_ethnicity': 'Do not publish this field',
    }


class ExportCatalogTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory()
        self.addCleanup(self.directory.cleanup)
        self.source = Path(self.directory.name) / 'index.csv'
        self.dest = Path(self.directory.name) / 'web' / 'catalog.json'

    def write_rows(self, rows):
        with self.source.open('w', newline='', encoding='utf-8') as stream:
            writer = csv.DictWriter(stream, fieldnames=list(good_row('x')))
            writer.writeheader()
            writer.writerows(rows)

    def test_export_is_compact_complete_and_omits_sensitive_columns(self):
        self.write_rows([good_row('B.1'), good_row('A.1')])
        stats = module.export_catalog(self.source, self.dest, expected=2)
        payload = json.loads(self.dest.read_text(encoding='utf-8'))
        self.assertEqual(stats['plasmids'], 2)
        self.assertEqual(stats['with_pling_edge'], 2)
        self.assertEqual(payload['rows'][0][0], 'A.1')
        self.assertEqual(payload['columns'], list(module.COLUMNS))
        self.assertNotIn('Do not publish', self.dest.read_text(encoding='utf-8'))
        self.assertEqual(payload['rows'][1][4:8], [4, 1, 9, 2])

    def test_unresolved_isescan_is_preserved(self):
        row = good_row('A.1')
        row['isescan_status'] = 'UNRESOLVED'
        row['isescan_feature_count'] = '0'
        row['has_pling_distance'] = '0'
        self.write_rows([row])
        stats = module.export_catalog(self.source, self.dest, expected=1)
        self.assertEqual(stats['isescan_status_counts'], {'UNRESOLVED': 1})
        self.assertEqual(json.loads(self.dest.read_text())['rows'][0][8:], [0, 'UNRESOLVED'])

    def test_unresolved_isescan_blank_count_is_null_not_zero(self):
        row = good_row('NZ_OY725831.1')
        row['isescan_status'] = 'UNRESOLVED'
        row['isescan_feature_count'] = ''
        self.write_rows([row])
        stats = module.export_catalog(self.source, self.dest, expected=1)
        payload = json.loads(self.dest.read_text(encoding='utf-8'))
        self.assertIsNone(payload['rows'][0][6])
        self.assertEqual(payload['rows'][0][9], 'UNRESOLVED')
        self.assertEqual(stats['isescan_status_counts'], {'UNRESOLVED': 1})

    def test_completed_isescan_blank_count_is_rejected(self):
        row = good_row('A.1')
        row['isescan_status'] = 'OK'
        row['isescan_feature_count'] = ''
        self.write_rows([row])
        with self.assertRaisesRegex(ValueError, 'invalid integer in isescan_feature_count'):
            module.export_catalog(self.source, self.dest, expected=1)

    def test_duplicate_accessions_rejected_without_overwriting_old_export(self):
        self.write_rows([good_row('A.1'), good_row('A.1')])
        self.dest.parent.mkdir(parents=True)
        self.dest.write_text('previous catalog')
        with self.assertRaisesRegex(ValueError, 'Duplicate accession'):
            module.export_catalog(self.source, self.dest, expected=2)
        self.assertEqual(self.dest.read_text(), 'previous catalog')

    def test_missing_columns_rejected(self):
        self.source.write_text('plasmid_id,species\nA.1,Klebsiella\n')
        with self.assertRaisesRegex(ValueError, 'Missing required fields'):
            module.export_catalog(self.source, self.dest, expected=1)

    def test_non_numeric_counts_rejected(self):
        row = good_row('A.1')
        row['amrfinder_record_count'] = 'unknown'
        self.write_rows([row])
        with self.assertRaisesRegex(ValueError, 'invalid integer'):
            module.export_catalog(self.source, self.dest, expected=1)


if __name__ == '__main__':
    unittest.main()
