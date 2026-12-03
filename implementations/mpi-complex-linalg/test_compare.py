"""Reject incomplete or mislabeled MPI evidence without rerunning numerical AD."""
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from compare import ROOT, validate


class ComparisonTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.results = Path(self.temp.name)
        for file in (ROOT / 'results').glob('*.log'):
            shutil.copy2(file, self.results / file.name)

    def test_complete_recorded_matrix(self):
        self.assertEqual(len(validate(self.results)['runs']), 16)

    def test_missing_language_does_not_pass(self):
        for file in self.results.glob('julia-*.log'):
            file.unlink()
        with self.assertRaises(FileNotFoundError):
            validate(self.results)

    def test_missing_reordered_case_does_not_pass(self):
        (self.results / 'cpp-4-reordered.log').unlink()
        with self.assertRaises(FileNotFoundError):
            validate(self.results)

    def replace_cpp_record(self, **updates):
        path = self.results / 'cpp-4.log'
        lines = path.read_text().splitlines()
        for i, line in enumerate(lines):
            if line.startswith('{"status"'):
                data = json.loads(line)
                data.update(updates)
                lines[i] = json.dumps(data, separators=(',', ':'))
        path.write_text('\n'.join(lines) + '\n')

    def test_copied_rank_log_does_not_pass(self):
        self.replace_cpp_record(ranks=1)
        with self.assertRaisesRegex(ValueError, 'Wrong rank count'):
            validate(self.results)

    def test_missing_completion_marker(self):
        path = self.results / 'julia-2.log'
        path.write_text(path.read_text().replace('MPI_JULIA_PASS', ''))
        with self.assertRaisesRegex(ValueError, 'completion marker'):
            validate(self.results)

    def test_nonfinite_primal_error(self):
        self.replace_cpp_record(max_primal=float('nan'))
        with self.assertRaisesRegex(ValueError, 'primal error'):
            validate(self.results)

    def test_failed_cli_removes_stale_success_summary(self):
        script = self.results / 'compare.py'
        shutil.copy2(ROOT / 'compare.py', script)
        evidence = self.results / 'results'
        evidence.mkdir()
        summary = evidence / 'validation.json'
        summary.write_text('{"status":"passed"}\n')
        run = subprocess.run([sys.executable, str(script)], capture_output=True)
        self.assertNotEqual(run.returncode, 0)
        self.assertFalse(summary.exists())


if __name__ == '__main__':
    unittest.main()
