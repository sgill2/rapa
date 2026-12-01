"""
Chain termini: a free N-terminus is scored as an NH3+ (NH2+ for Pro) donor, and the C-terminal OXT as an acceptor.
Before, the first residue of a chain had no N-H (it is placed from the previous residue's C) and OXT was typed as
doing nothing, so neither took part in hydrogen bonds.

Run with:   python tests/test_termini.py     (or: pytest tests/)
Takes a few seconds.
"""

import os
import sys
import tempfile
import unittest

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'src'))  # so the tests also run without installing

import rapa  # noqa: E402
from rapa import close_atoms as cats  # noqa: E402
from rapa import global_constants as gc  # noqa: E402
from rapa import rapa_residue_atom as rra  # noqa: E402
from rapa import setup_protein as stp  # noqa: E402
from Bio.PDB import PDBParser, Vector  # noqa: E402
from Bio.PDB.Atom import Atom  # noqa: E402

EXAMPLES = os.path.join(REPO, 'examples')


def load(name):
    return PDBParser(QUIET=True).get_structure(name, os.path.join(EXAMPLES, name + '.pdb'))


class TestTermini(unittest.TestCase):

    def test_free_n_termini_flagged(self):
        structure = load('1xl2_noH')
        lines = stp.mark_termini(structure)
        flagged = [(r.get_parent().id, r.id[1]) for r in structure.get_residues() if getattr(r, 'is_n_terminus', False)]
        self.assertEqual(flagged, [('A', 1), ('B', 1)])
        self.assertIn(' PHE-99 of chain A: C-terminus (COO-, OXT accepts)\n', lines)
        stp_1stp = load('1stp_btnH')
        stp.mark_termini(stp_1stp)
        self.assertTrue(stp_1stp[0]['A'][13].is_n_terminus)

    def test_capped_n_terminus_not_flagged(self):
        structure = load('1bcd_noH')  # chain starts with an ACE cap
        stp.mark_termini(structure)
        self.assertFalse([r for r in structure.get_residues() if getattr(r, 'is_n_terminus', False)])

    def test_atom_typing(self):
        structure = load('1xl2_noH')
        stp.mark_termini(structure)
        oxt = rra.rapa_atom(structure[0]['A'][99]['OXT'])
        self.assertIs(oxt.get_behavior(), gc.acceptor)
        self.assertEqual(oxt.get_lonepair_names(), gc.LPOXT)
        self.assertIs(rra.rapa_atom(structure[0]['A'][1]['N']).get_behavior(), gc.donor)   # N-terminal Pro: NH2+
        self.assertIs(rra.rapa_atom(structure[0]['A'][2]['N']).get_behavior(), gc.donor)   # ordinary backbone N
        self.assertIs(rra.rapa_atom(structure[0]['A'][81]['N']).get_behavior(), gc.doesNothing)  # internal Pro

    def test_n_terminus_donates(self):
        # an acceptor 2.9 A from the N-terminal N of 1stp (Ala13), in a direction an N-H of the NH3+ can point to:
        # on the tetrahedral cone, 109.5 degrees from the N->CA bond.
        # (1xl2's Pro1 N is 2.5 A from the other chain's OXT: a salt bridge on the repulsive wall of the potential,
        # which was fitted to neutral H-bonds, so it is not a useful test contact.)
        structure = load('1stp_btnH')
        residue = structure[0]['A'][13]
        n_term, ca = residue['N'], residue['CA']
        away = (n_term.coord - ca.coord) / (n_term - ca)
        perp = np.cross(away, [1.0, 0.0, 0.0])
        perp /= np.linalg.norm(perp)
        tilt = np.radians(180 - 109.47)
        direction = np.cos(tilt) * away + np.sin(tilt) * perp
        acceptor = Atom('O', n_term.coord + 2.9 * direction, 0.0, 1.0, ' ', ' O  ', 99999, element='O')
        lp_vec = Vector(acceptor.coord - direction)  # acceptor lone pair pointing back at the N

        def energy():
            _, total = cats.compute_energy_as_acceptor(acceptor, lp_vec, n_term, attractive=1,
                                                       pre_cal_acceptor_info=[[], 'NONE'])
            return total

        self.assertEqual(energy(), 0)            # unflagged: the first N has no hydrogen, so no H-bond
        stp.mark_termini(structure)
        self.assertLess(energy(), -1.0)          # NH3+ donates

    def test_gamma_exact_alignment_is_not_nan(self):
        # a lone pair pointing exactly at the donor used to give arccos(1 + rounding error) = NaN and a crash
        acceptor = np.array([1.1, 2.3, -0.7])
        direction = np.array([0.31, 0.77, 0.56]) / np.linalg.norm([0.31, 0.77, 0.56])
        gamma = cats.get_gamma(Vector(acceptor - 2.9 * direction), Vector(acceptor), Vector(acceptor - direction))
        self.assertEqual(gamma, 0.0)

    def test_no_terminal_lone_pairs_in_output(self):
        with tempfile.TemporaryDirectory() as d:
            result = rapa.run(os.path.join(EXAMPLES, '1xl2_noH.pdb'), output_dir=os.path.join(d, 'o'))
            with open(result.output_files[0]) as f:
                self.assertFalse([line for line in f if line[12:16].strip() in gc.LPOXT])


if __name__ == '__main__':
    unittest.main(verbosity=2)
