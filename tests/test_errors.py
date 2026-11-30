"""
Errors reach the caller as exceptions (Python API) or as a non-zero exit code (command line),
instead of silently ending the process.

Run with:   python tests/test_errors.py     (or: pytest tests/)
"""

import io
import os
import sys
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from unittest import mock

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'src'))  # so the tests also run without installing

import rapa  # noqa: E402
from rapa import global_constants as gc  # noqa: E402

PDB = os.path.join(REPO, 'examples', '1stp_btnH.pdb')


class TestErrors(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def test_hierarchy(self):
        self.assertTrue(issubclass(rapa.RapaInputError, rapa.RapaError))
        self.assertTrue(issubclass(rapa.RapaInputError, ValueError))
        self.assertTrue(issubclass(rapa.RapaInternalError, rapa.RapaError))
        self.assertTrue(issubclass(rapa.RapaInternalError, RuntimeError))

    def test_input_error_raised_by_api(self):
        with self.assertRaises(rapa.RapaInputError):
            rapa.run(os.path.join(self.tmp.name, 'missing.pdb'), output_dir=self.tmp.name)

    def test_internal_error_raised_by_api(self):
        # MAX_ITER = 0 trips the recursion guard on the first call: stands in for any "should never happen" branch
        with mock.patch.object(gc, 'MAX_ITER', 0):
            with self.assertRaises(rapa.RapaInternalError):
                rapa.run(PDB, output_dir=os.path.join(self.tmp.name, 'out'))

    def test_internal_error_exit_code(self):
        err = io.StringIO()
        with mock.patch.object(gc, 'MAX_ITER', 0), redirect_stdout(io.StringIO()), redirect_stderr(err):
            with self.assertRaises(SystemExit) as cm:
                rapa.main(['-pID', PDB, '-o', os.path.join(self.tmp.name, 'cli')])
        self.assertEqual(cm.exception.code, 2)
        self.assertIn('INTERNAL ERROR', err.getvalue())

    def test_input_error_exit_code(self):
        with redirect_stdout(io.StringIO()):
            with self.assertRaises(SystemExit) as cm:
                rapa.main(['-pID', os.path.join(self.tmp.name, 'missing.pdb')])
        self.assertEqual(cm.exception.code, 1)


if __name__ == '__main__':
    unittest.main(verbosity=2)
