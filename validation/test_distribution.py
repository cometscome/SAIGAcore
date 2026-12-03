"""Publication regressions: references must exist in the reviewed export."""
from pathlib import Path
import tempfile
import unittest

from check_distribution import MANIFEST, check


class DistributionTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        (self.root / 'validation').mkdir()
        (self.root / 'docs').mkdir()
        (self.root / 'README.md').write_text('[Guide](docs/guide.md#scope)\n')
        (self.root / 'docs/guide.md').write_text('# Scope\n')
        self.paths = {MANIFEST, 'README.md', 'docs/guide.md'}
        self.write_manifest()

    def write_manifest(self):
        (self.root / MANIFEST).write_text('\n'.join(sorted(self.paths)) + '\n')

    def test_complete_export(self):
        self.assertEqual(check(self.root, self.paths), [])

    def test_unrelated_staged_file_is_rejected(self):
        errors = check(self.root, self.paths | {'examples/private-study/report.md'})
        self.assertTrue(any('unreviewed candidate' in e for e in errors))

    def test_untracked_reference_cannot_mask_missing_export(self):
        self.paths.remove('docs/guide.md')
        self.write_manifest()
        self.assertTrue((self.root / 'docs/guide.md').exists())
        errors = check(self.root, self.paths)
        self.assertTrue(any('reference missing from distribution' in e for e in errors))

    def test_missing_required_file(self):
        (self.root / 'docs/guide.md').unlink()
        self.assertTrue(any('missing file' in e for e in check(self.root, self.paths)))

    def test_external_links_do_not_require_network(self):
        (self.root / 'README.md').write_text('[External](https://example.org/doc)\n')
        self.assertEqual(check(self.root, self.paths), [])

    def test_escape_is_rejected(self):
        (self.root / 'README.md').write_text('[Outside](../outside.md)\n')
        self.assertTrue(any('escapes distribution' in e for e in check(self.root, self.paths)))

    def test_symlink_is_not_a_portable_export(self):
        (self.root / 'docs/guide.md').unlink()
        (self.root / 'docs/guide.md').symlink_to('../README.md')
        self.assertTrue(any('nonportable' in e for e in check(self.root, self.paths)))


if __name__ == '__main__':
    unittest.main()
