"""Synthetic regression tests for per-accession annotation detail export."""

import csv
import hashlib
import importlib.util
import json
import tempfile
import unittest
from pathlib import Path


MODULE_PATH = Path(__file__).resolve().parents[1] / "pipeline/scripts/export_plasmid_annotation_shards.py"
spec = importlib.util.spec_from_file_location("annotation_shards", MODULE_PATH)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def write_csv(path, columns, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns)
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


class AnnotationShardTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.input = self.root / "master"
        self.input.mkdir()
        self.output = self.root / "public" / "annotations" / "v1"
        self.rows = [
            {
                "plasmid_id": "AB000510.1", "amrfinder_status": "OK", "amrfinder_features": "1",
                "mobtyper_status": "OK", "mobtyper_rows": "1", "integronfinder_status": "OK",
                "integronfinder_elements": "0", "isescan_status": "OK", "isescan_features": "0",
                "ta_status": "OK", "ta_distinct_loci": "0", "ta_annotation_negative": "YES",
            },
            {
                "plasmid_id": "NZ_CP128203.1", "amrfinder_status": "OK", "amrfinder_features": "0",
                "mobtyper_status": "OK", "mobtyper_rows": "1", "integronfinder_status": "OK",
                "integronfinder_elements": "0", "isescan_status": "UNRESOLVED", "isescan_features": "",
                "ta_status": "OK", "ta_distinct_loci": "1", "ta_annotation_negative": "NO",
            },
        ]
        self.write_fixture()

    def write_fixture(self):
        required = {"plasmid_id"}
        for layer in mod.FILES:
            required.add(layer + "_status")
            required.add(mod.MASTER_COUNTS[layer])
        required.update(mod.EXTRA_MASTER)
        write_csv(self.input / "master_plasmids.csv", sorted(required), self.rows)

        for layer, name in mod.FILES.items():
            records = []
            if layer == "amrfinder":
                records = [{"plasmid_id": "AB000510.1", "feature_id": "amr:001",
                            "Element symbol": "blaTEM-1", "Element name": "beta-lactamase",
                            "Start": "12", "Stop": "900", "Strand": "+", "Class": "BETA-LACTAM"}]
            elif layer == "mobtyper":
                records = [{"plasmid_id": a, "feature_id": a + ":mob",
                            "predicted_mobility": "non-mobilizable"} for a in ("AB000510.1", "NZ_CP128203.1")]
            elif layer == "ta":
                records = [{"plasmid_id": "NZ_CP128203.1", "ta_locus_id": "ta:001",
                            "preferred_toxin": "toxA", "preferred_antitoxin": "antiA",
                            "role_assignment_status": "UNAMBIGUOUS_BY_PAIRING_RULES"}]
            write_csv(self.input / name, ["plasmid_id", *mod.FIELDS[layer]], records)

    def test_hash_matches_sha256(self):
        acc = "AB000510.1"
        self.assertEqual(mod.shard_for(acc), hashlib.sha256(acc.encode()).hexdigest()[:2])

    def test_valid_shards_and_unresolved_semantics(self):
        manifest = mod.run(self.input, self.output, expected_plasmids=2)
        self.assertEqual(manifest["plasmid_count"], 2)
        self.assertEqual(manifest["feature_counts"]["amrfinder"], 1)
        self.assertEqual(manifest["feature_counts"]["ta"], 1)
        self.assertEqual(manifest["status_counts"]["isescan"], {"OK": 1, "UNRESOLVED": 1})
        self.assertFalse(any("biosample" in field.lower() for fields in manifest["columns"].values() for field in fields))

        prefix = mod.shard_for("NZ_CP128203.1")
        shard = json.loads((self.output / f"{prefix}.json").read_text())
        plasmid = shard["plasmids"]["NZ_CP128203.1"]
        self.assertEqual(plasmid["status"]["isescan"], "UNRESOLVED")
        self.assertIsNone(plasmid["counts"]["isescan"])
        self.assertNotIn("isescan", plasmid["features"])
        self.assertEqual(plasmid["features"]["ta"][0][0], "ta:001")
        self.assertEqual(plasmid["features"]["ta"][0][5], "UNAMBIGUOUS_BY_PAIRING_RULES")

        other = json.loads((self.output / f"{mod.shard_for('AB000510.1')}.json").read_text())
        self.assertEqual(other["plasmids"]["AB000510.1"]["features"]["amrfinder"][0][1], "blaTEM-1")
        self.assertEqual(other["plasmids"]["AB000510.1"]["counts"]["isescan"], 0)

    def test_rejects_mismatched_feature_count_without_publishing(self):
        self.rows[0]["amrfinder_features"] = "2"
        self.write_fixture()
        with self.assertRaisesRegex(ValueError, "master count=2, exported rows=1"):
            mod.run(self.input, self.output, expected_plasmids=2)
        self.assertFalse(self.output.exists())

    def test_rejects_missing_completed_count(self):
        self.rows[0]["isescan_features"] = ""
        self.write_fixture()
        with self.assertRaisesRegex(ValueError, "blank although status is OK"):
            mod.run(self.input, self.output, expected_plasmids=2)
        self.assertFalse(self.output.exists())

    def test_requires_output_to_be_absent(self):
        self.output.mkdir(parents=True)
        with self.assertRaises(FileExistsError):
            mod.run(self.input, self.output, expected_plasmids=2)

    def test_rejects_wrong_cohort_size(self):
        with self.assertRaisesRegex(ValueError, "expected 3"):
            mod.run(self.input, self.output, expected_plasmids=3)
        self.assertFalse(self.output.exists())

    def test_preserves_interpretability_fields(self):
        self.assertIn("reciprocal_role_assignment", mod.FIELDS["ta"])
        self.assertIn("competing_gene_partner", mod.FIELDS["ta"])
        self.assertIn("reference_support_class", mod.FIELDS["ta"])
        self.assertIn("% Identity to reference", mod.FIELDS["amrfinder"])
        self.assertIn("considered_topology", mod.FIELDS["integronfinder"])


if __name__ == "__main__":
    unittest.main()
