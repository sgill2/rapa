"""
Per-residue confidence: the Boltzmann weight of the chosen state among its candidate states (summary.py).

Run with:   python tests/test_confidence.py     (or: pytest tests/)
Takes a few seconds.
"""

import csv
import math
import os
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'src'))  # so the tests also run without installing

import rapa  # noqa: E402
from rapa.summary import boltzmann_confidence  # noqa: E402
from rapa import global_constants as gc  # noqa: E402

KT = gc.confidence_kT


class TestBoltzmannConfidence(unittest.TestCase):

    def test_two_states(self):
        p = boltzmann_confidence({'ASN': -2.0, 'ASNR': -1.0}, 'ASN')
        self.assertAlmostEqual(p, 1 / (1 + math.exp(-1.0 / KT)), places=6)
        self.assertAlmostEqual(p + boltzmann_confidence({'ASN': -2.0, 'ASNR': -1.0}, 'ASNR'), 1.0, places=9)

    def test_tie_and_clear_winner(self):
        self.assertAlmostEqual(boltzmann_confidence({'GLN': 0.0, 'GLNR': 0.0}, 'GLN'), 0.5)
        self.assertGreater(boltzmann_confidence({'GLN': -6.0, 'GLNR': 12.0}, 'GLN'), 0.99)

    def test_hip_only_competes_when_chosen(self):
        energies = {'HID': -2.0, 'HIDR': 0.0, 'HIE': 3.0, 'HIER': 0.0, 'HIP': -2.1, 'HIPR': 0.0}
        without_hip = {k: v for k, v in energies.items() if k not in ('HIP', 'HIPR')}
        self.assertAlmostEqual(boltzmann_confidence(energies, 'HID'), boltzmann_confidence(without_hip, 'HID'))
        self.assertLess(boltzmann_confidence(energies, 'HIP'), 0.6)  # HIP vs HID nearly tied

    def test_unknown_state(self):
        self.assertIsNone(boltzmann_confidence({'ASN': 0.0}, 'ASP'))
        self.assertIsNone(boltzmann_confidence(None, 'ASN'))


class TestConfidenceInOutput(unittest.TestCase):

    def test_rows_and_csv(self):
        with tempfile.TemporaryDirectory() as d:
            result = rapa.run(os.path.join(REPO, 'examples', '1stp_btnH.pdb'), ligands=['BTN'],
                              output_dir=os.path.join(d, 'o'))
            scored = [r for r in result.residues if r['confidence'] is not None]
            self.assertTrue(scored)
            for r in scored:
                self.assertIn(r['source'], ('assigned', 'degenerate_branch'))
                self.assertGreaterEqual(r['confidence'], 0.0)
                self.assertLessEqual(r['confidence'], 1.0)
            for r in result.residues:
                if r['source'] in ('default', 'no_polar_neighbors', 'metal', 'fixed'):
                    self.assertIsNone(r['confidence'])
            with open(result.summary_csv, newline='') as f:
                self.assertIn('confidence', next(csv.reader(f)))
            with open(result.info_file) as f:
                self.assertIn('confidence', f.read())


if __name__ == '__main__':
    unittest.main(verbosity=2)
