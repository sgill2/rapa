"""
Input preparation (prepare.py): mmCIF input, hydrogen/deuterium removal, CHARMM residue names, and the warning for
protein residues RAPA does not recognize.

Run with:   python tests/test_prepare.py     (or: pytest tests/)
Takes a few seconds.
"""

import os
import sys
import tempfile
import unittest

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'src'))  # so the tests also run without installing

import rapa  # noqa: E402
from rapa import prepare  # noqa: E402
from Bio.PDB import PDBParser, MMCIFIO  # noqa: E402

PDB = os.path.join(REPO, 'examples', '1stp_btnH.pdb')


def read_lines():
    with open(PDB) as f:
        return f.readlines()


def atom_records(path):
    with open(path) as f:
        return [line for line in f if line.startswith(('ATOM', 'HETATM'))]


def result_key(result):
    return [(r['output_file'].rsplit('_', 1)[-1], r['chain'], r['resnum'], r['output_name'], r['flipped'],
             r['state_energies']) for r in result.residues]


class TestPrepareInput(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def write(self, name, lines):
        path = os.path.join(self.tmp.name, name)
        with open(path, 'w') as f:
            f.writelines(lines)
        return path

    def test_hydrogen_and_deuterium_removed_except_ligand(self):
        lines = []
        for line in read_lines():
            lines.append(line)
            if line.startswith('ATOM') and line[12:16].strip() == 'N':
                lines.append(line[:12] + ' H  ' + line[16:76] + ' H\n')
                lines.append(line[:12] + ' D  ' + line[16:76] + ' D\n')
        path = self.write('withH.pdb', lines)
        out, report = prepare.prepare_input(path, self.tmp.name, keep_resnames={'BTN'})
        records = atom_records(out)
        self.assertFalse([r for r in records if r[76:78].strip() in ('H', 'D') and r[17:20] != 'BTN'])
        self.assertEqual(len(records), len(atom_records(PDB)))  # only the added H/D are gone; BTN keeps its H
        self.assertTrue(any('hydrogen/deuterium' in line for line in report))

    def test_charmm_names_mapped_and_unknown_residues_reported(self):
        lines = []
        for line in read_lines():
            if line.startswith('ATOM') and line[17:20] == 'HIS':
                line = line[:17] + 'HSD' + line[20:]
            elif line.startswith('ATOM') and line[17:20] == 'LEU' and line[22:26].strip() == '25':
                line = line[:17] + 'XYZ' + line[20:]
            lines.append(line)
        path = self.write('charmm.pdb', lines)
        out, report = prepare.prepare_input(path, self.tmp.name)
        names = {r[17:20] for r in atom_records(out)}
        self.assertIn('HID', names)
        self.assertNotIn('HSD', names)
        self.assertIn('Renamed 2 HSD residue(s) to HID (CHARMM -> AMBER name)\n', report)
        self.assertTrue(any(line.startswith('WARNING: 1 XYZ residue(s) (A:25)') for line in report), report)

    def test_missing_file(self):
        with self.assertRaises(rapa.RapaInputError):
            prepare.prepare_input(os.path.join(self.tmp.name, 'missing.pdb'), self.tmp.name)


class TestAlternativeInputsGiveSameResult(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.base = rapa.run(PDB, ligands=['BTN'], output_dir=os.path.join(cls.tmp.name, 'pdb'))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_mmcif_input(self):
        io = MMCIFIO()
        io.set_structure(PDBParser(QUIET=True).get_structure('1stp', PDB))
        cif = os.path.join(self.tmp.name, '1stp_btnH.cif')
        io.save(cif)
        result = rapa.run(cif[:-len('.cif')], ligands=['BTN'], output_dir=os.path.join(self.tmp.name, 'cif'))
        self.assertEqual(result_key(result), result_key(self.base))
        with open(result.info_file) as f:
            self.assertIn('Read mmCIF input', f.read())

    def test_charmm_named_input(self):
        lines = [line[:17] + 'HSE' + line[20:] if line.startswith('ATOM') and line[17:20] == 'HIS' else line
                 for line in read_lines()]
        path = os.path.join(self.tmp.name, 'charmm.pdb')
        with open(path, 'w') as f:
            f.writelines(lines)
        result = rapa.run(path, ligands=['BTN'], output_dir=os.path.join(self.tmp.name, 'charmm'))
        his = [r for r in result.residues if r['input_name'] == 'HIE']
        self.assertTrue(his)  # HSE was read as HIE


if __name__ == '__main__':
    unittest.main(verbosity=2)
