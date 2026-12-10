"""
Residues with missing atoms are left as they are instead of crashing RAPA, and backbone N-H hydrogens are only placed
across real peptide bonds.

Run with:   python tests/test_incomplete.py     (or: pytest tests/)
Takes a few seconds.
"""

import os
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'src'))  # so the tests also run without installing

import rapa  # noqa: E402
from rapa import hydrogen_placement_sp2 as hsp2  # noqa: E402
from rapa import rapa_residue_atom as rra  # noqa: E402
from Bio.PDB import PDBParser  # noqa: E402

PDB = os.path.join(REPO, 'examples', '1stp_btnH.pdb')
# (chain, resnum, atom) removed from the input: an Asn side-chain O, an Asp carboxylate O, a Lys NZ, a backbone O
REMOVED = {('A', 49, 'OD1'), ('A', 67, 'OD1'), ('A', 80, 'NZ'), ('A', 100, 'O')}


def write_incomplete(path):
    with open(PDB) as f:
        lines = [line for line in f if not (line.startswith(('ATOM', 'HETATM'))
                                            and (line[21], int(line[22:26]), line[12:16].strip()) in REMOVED)]
    with open(path, 'w') as f:
        f.writelines(lines)


class TestIncompleteResidues(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.pdb = os.path.join(cls.tmp.name, 'incomplete.pdb')
        write_incomplete(cls.pdb)
        cls.result = rapa.run(cls.pdb, ligands=['BTN'], output_dir=os.path.join(cls.tmp.name, 'out'))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_residue_names_and_types_check(self):
        structure = PDBParser(QUIET=True).get_structure('x', self.pdb)
        chain = structure[0]['A']
        self.assertEqual(rra.rapa_residue(chain[49]).missing_atoms(), ('OD1',))
        self.assertFalse(rra.rapa_residue(chain[49]).is_valid_amino_acid())
        self.assertEqual(rra.rapa_residue(chain[100]).missing_atoms(), ('O',))
        self.assertEqual(rra.rapa_residue(chain[23]).missing_atoms(), ())  # complete Asn
        self.assertTrue(rra.rapa_residue(chain[23]).is_valid_amino_acid())

    def test_run_completes_and_reports(self):
        self.assertTrue(self.result.output_files)
        with open(self.result.info_file) as f:
            info = f.read()
        self.assertIn('4 residue(s) with missing atoms are left as they are', info)
        self.assertIn('ASN-49 of chain A: missing OD1', info)
        rows = {(r['chain'], r['resnum']): r for r in self.result.residues_in(self.result.output_files[0])}
        self.assertEqual(rows[('A', 49)]['source'], 'incomplete')
        self.assertEqual(rows[('A', 67)]['source'], 'incomplete')
        self.assertFalse(rows[('A', 49)]['flipped'])

    def test_no_backbone_hydrogen_across_a_gap(self):
        structure = PDBParser(QUIET=True).get_structure('x', PDB)
        chain = structure[0]['A']
        chain.detach_child(chain[60].id)  # a gap: residue 61 has no bonded predecessor
        hsp2.placeHydrogens_backbone(structure, 100000)
        self.assertNotIn('H', chain[61])
        self.assertIn('H', chain[62])
        self.assertNotIn('H', chain[13])  # first residue of the chain


if __name__ == '__main__':
    unittest.main(verbosity=2)
