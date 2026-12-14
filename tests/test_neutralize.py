"""
--neutralize: change the states of solvent-exposed charged residues away from the ligands until the protein's net
charge reaches the target, or fail.

Run with:   python tests/test_neutralize.py     (or: pytest tests/)
Takes about 15 seconds.
"""

import os
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'src'))  # so the tests also run without installing

import rapa  # noqa: E402
from rapa import neutralize as nz  # noqa: E402
from rapa import setup_protein as stp  # noqa: E402
from Bio.PDB import PDBParser, NeighborSearch  # noqa: E402

EXAMPLES = os.path.join(REPO, 'examples')
CHARGE_FROM_NAME = {'ASP': -1, 'GLU': -1, 'LYS': 1, 'ARG': 1, 'HIP': 1, 'CYM': -1}


def output_charge(pdb_path):
    """Net charge of an output PDB from its residue names and termini (recomputed independently of RAPA)."""
    structure = PDBParser(QUIET=True).get_structure('x', pdb_path)
    charge = 0
    for chain in structure[0]:
        residues = [r for r in chain if r.id[0] == ' ' and r.resname not in ('ACE', 'NME')]
        if not residues:
            continue
        charge += sum(CHARGE_FROM_NAME.get(r.resname, 0) for r in residues)
        first = residues[0]
        previous = [r for r in chain if r.id[1] < first.id[1] and 'C' in r]
        if not (previous and previous[-1]['C'] - first['N'] < 2.0):
            charge += 1  # free N-terminus
        charge -= sum('OXT' in r for r in residues)
    return charge


class TestNeutralize(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.pdb = os.path.join(EXAMPLES, '1xl2_noH.pdb')
        cls.plain = rapa.run(cls.pdb, ligands=['189'], output_dir=os.path.join(cls.tmp.name, 'plain'))
        cls.neutral = rapa.run(cls.pdb, ligands=['189'], neutralize=0, output_dir=os.path.join(cls.tmp.name, 'neutral'))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_net_charge_counts_termini(self):
        structure = PDBParser(QUIET=True).get_structure('x', self.pdb)
        stp.mark_termini(structure)
        # two free N-termini (+2) and two C-termini (-2) cancel; the residues give the rest
        residues = sum(nz.RESIDUE_CHARGE.get(r.resname, 0) for r in structure[0].get_residues() if r.id[0] == ' ')
        self.assertEqual(nz.net_charge(structure), residues)
        self.assertEqual(output_charge(self.plain.output_files[0]), +5)

    def test_reaches_zero(self):
        for path in self.neutral.output_files:
            self.assertEqual(output_charge(path), 0, path)

    def test_changed_residues_meet_the_criteria(self):
        changed = [r for r in self.neutral.residues_in(self.neutral.output_files[0]) if r['source'] == 'neutralized']
        self.assertEqual(len(changed), 5)
        self.assertTrue(all(r['input_name'] == 'LYS' and r['output_name'] == 'LYN' for r in changed))
        structure = PDBParser(QUIET=True).get_structure('x', self.neutral.output_files[0])
        ligand = [a for r in structure.get_residues() if r.resname.strip() == '189' for a in r]
        search = NeighborSearch(ligand)
        for r in changed:
            res = structure[0][r['chain']][r['resnum']]
            self.assertFalse(any(search.search(a.coord, 10.0) for a in res), f"{r['chain']}:{r['resnum']} near ligand")
        with open(self.neutral.info_file) as f:
            info = f.read()
        self.assertIn('protein net charge +5 -> +0', info)

    def test_other_residues_unchanged(self):
        plain = {(r['chain'], r['resnum']): r['output_name'] for r in self.plain.residues_in(self.plain.output_files[0])}
        for r in self.neutral.residues_in(self.neutral.output_files[0]):
            if r['source'] != 'neutralized':
                self.assertEqual(r['output_name'], plain[(r['chain'], r['resnum'])])

    def test_his_preferred_when_adding_positive_charge(self):
        result = rapa.run(os.path.join(EXAMPLES, '1bcd_noH.pdb'), neutralize=0,
                          output_dir=os.path.join(self.tmp.name, '1bcd'))
        changed = [r for r in result.residues_in(result.output_files[0]) if r['source'] == 'neutralized']
        self.assertTrue(changed)
        self.assertTrue(all(r['output_name'] == 'HIP' for r in changed))
        self.assertEqual(output_charge(result.output_files[0]), 0)

    def test_fails_loudly_when_target_cannot_be_reached(self):
        with self.assertRaises(rapa.RapaNeutralizationError) as cm:
            rapa.run(self.pdb, ligands=['189'], neutralize=-40, output_dir=os.path.join(self.tmp.name, 'fail'))
        self.assertIn('cannot reach net charge -40', str(cm.exception))
        with self.assertRaises(rapa.RapaNeutralizationError):  # nothing is far enough from the ligand
            rapa.run(self.pdb, ligands=['189'], neutralize=0, neutralize_distance=200,
                     output_dir=os.path.join(self.tmp.name, 'fail2'))

    def test_command_line_option(self):
        out = os.path.join(self.tmp.name, 'cli')
        with self.assertRaises(SystemExit) as cm:
            rapa.main(['-pID', self.pdb, '--ligand', '189', '--neutralize', '-40', '--output_dir', out])
        self.assertEqual(cm.exception.code, 1)  # reported as an input error, not a crash
        args = rapa.cli.parse_arguments(['-pID', self.pdb, '--neutralize'])
        self.assertEqual(args.neutralize, 0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
