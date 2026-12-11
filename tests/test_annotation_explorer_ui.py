"""Regression tests for isolated, idempotent catalog annotation UI integration."""
import importlib.util
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[1] / 'pipeline/scripts/install_annotation_explorer_ui.py'
spec = importlib.util.spec_from_file_location('install_annotation_explorer_ui', SCRIPT)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


class AnnotationExplorerUITests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.html = Path(self.temp.name) / 'catalog.html'
        self.original = '<html><head></head><body>\n' + module.ANCHOR + '\n</body></html>'
        self.html.write_text(self.original, encoding='utf-8')

    def test_inserts_three_hooks(self):
        self.assertTrue(module.install(self.html))
        content = self.html.read_text(encoding='utf-8')
        self.assertEqual(content.count(module.CSS), 1)
        self.assertEqual(content.count(module.JS), 1)
        self.assertEqual(content.count(module.CALL), 1)

    def test_install_is_idempotent(self):
        module.install(self.html)
        first = self.html.read_bytes()
        self.assertFalse(module.install(self.html))
        self.assertEqual(first, self.html.read_bytes())

    def test_refuses_partial_install(self):
        self.html.write_text(self.original.replace('</head>', module.CSS + '</head>'), encoding='utf-8')
        before = self.html.read_bytes()
        with self.assertRaisesRegex(ValueError, 'Partial'):
            module.install(self.html)
        self.assertEqual(before, self.html.read_bytes())

    def test_generated_shards_ignored_idempotently(self):
        path = Path(self.temp.name) / '.gitignore'
        path.write_text('*.sqlite\n', encoding='utf-8')
        self.assertTrue(module.ignore_generated_shards(path))
        self.assertFalse(module.ignore_generated_shards(path))
        self.assertEqual(path.read_text().count('/wesbite/annotations/v1/'), 1)

    def test_refuses_unexpected_structure_without_change(self):
        self.html.write_text('<html><head></head><body></body></html>', encoding='utf-8')
        before = self.html.read_bytes()
        with self.assertRaisesRegex(ValueError, 'Unexpected'):
            module.install(self.html)
        self.assertEqual(before, self.html.read_bytes())


if __name__ == '__main__':
    unittest.main()
