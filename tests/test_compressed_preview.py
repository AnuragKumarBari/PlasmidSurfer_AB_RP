"""Stdlib-only synthetic regression tests for the compressed preview builder."""
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import tempfile
import unittest

BUILDER = Path(__file__).resolve().parents[1] / 'pipeline' / 'scripts' / 'build_compressed_preview.py'
spec = importlib.util.spec_from_file_location('build_compressed_preview', str(BUILDER))
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class CompressedPreviewTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.site = self.root / 'website'
        self.dest = self.root / 'preview'
        self.data = self.site / 'annotations' / 'v1'
        self.data.mkdir(parents=True)
        (self.site / 'index.html').write_text('<html></html>')
        (self.site / 'annotation_explorer.js').write_text('/* test */')
        self.ids = ['AB011548.2', 'AP018579.2']
        self.layers = ['amrfinder', 'mobtyper', 'integronfinder', 'isescan', 'ta']
        self.manifest = {'schema_version': 1, 'plasmid_count': 2,
                         'feature_counts': dict((layer, 0) for layer in self.layers),
                         'columns': dict((layer, []) for layer in self.layers)}
        (self.data / 'manifest.json').write_text(json.dumps(self.manifest))
        (self.site / 'full_plsdb_catalog.json').write_text(json.dumps({
            'count': 2, 'rows': [[accession] for accession in self.ids]}))
        shards = {}
        for accession in self.ids:
            prefix = hashlib.sha256(accession.encode()).hexdigest()[:2]
            entry = {'counts': dict((layer, 0) for layer in self.layers),
                     'features': dict((layer, []) for layer in self.layers),
                     'status': dict((layer, 'OK') for layer in self.layers)}
            shards.setdefault(prefix, {'schema_version': 1, 'shard': prefix,
                                       'plasmids': {}})['plasmids'][accession] = entry
        self.shards = shards
        for prefix, data in shards.items():
            (self.data / (prefix + '.json')).write_text(json.dumps(data))

    def build(self, **kwargs):
        return module.build(self.site, self.dest, expected_plasmids=2,
                            expected_shards=len(self.shards), **kwargs)

    def test_lossless_roundtrip_and_manifest_flag(self):
        result = self.build()
        self.assertEqual(result['plasmids'], 2)
        manifest = json.loads((self.dest/'annotations'/'v1'/'manifest.json').read_text())
        self.assertEqual(manifest['shard_encoding'], 'gzip')
        for prefix in self.shards:
            raw = (self.data / (prefix + '.json')).read_bytes()
            packed = (self.dest / 'annotations' / 'v1' / (prefix + '.json.gz')).read_bytes()
            self.assertEqual(gzip.decompress(packed), raw)
        self.assertFalse(list((self.dest/'annotations'/'v1').glob('[0-9a-f][0-9a-f].json')))
        self.assertTrue((self.site/'annotations'/'v1'/'manifest.json').exists())

    def test_refuses_overwrite(self):
        self.dest.mkdir()
        with self.assertRaises(FileExistsError):
            self.build()
        self.assertTrue(self.dest.is_dir())

    def test_rejects_bad_feature_count_without_publishing(self):
        prefix = next(iter(self.shards))
        path = self.data / (prefix + '.json')
        data = json.loads(path.read_text())
        accession = next(iter(data['plasmids']))
        data['plasmids'][accession]['counts']['amrfinder'] = 1
        path.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, 'Feature count mismatch'):
            self.build()
        self.assertFalse(self.dest.exists())
        self.assertFalse((self.root/'preview.partial').exists())

    def test_rejects_wrong_partition(self):
        prefix = next(iter(self.shards))
        path = self.data / (prefix + '.json')
        data = json.loads(path.read_text())
        accession = next(iter(data['plasmids']))
        data['plasmids']['WRONG_ID'] = data['plasmids'].pop(accession)
        path.write_text(json.dumps(data))
        with self.assertRaisesRegex(ValueError, 'Incorrect accession shard'):
            self.build()
        self.assertFalse(self.dest.exists())

    def test_size_cap_refuses_publication(self):
        with self.assertRaisesRegex(ValueError, 'exceeds'):
            self.build(max_bytes=1)
        self.assertFalse(self.dest.exists())
        self.assertFalse((self.root/'preview.partial').exists())


if __name__ == '__main__':
    unittest.main()
