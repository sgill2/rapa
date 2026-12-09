"""
Input preparation (prepare.py): mmCIF input, hydrogen/deuterium removal, alternate conformations, CHARMM residue
names, and the warning for protein residues RAPA does not recognize.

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


def with_altlocs(occ_a, occ_b, resname_b=None):
    """1stp with Asn49's side chain split into conformers A (input position) and B (shifted 0.8 A in x)."""
    lines = []
    for line in read_lines():
        if (line.startswith('ATOM') and line[17:20] == 'ASN' and line[22:26].strip() == '49'
                and line[12:16].strip() in ('CG', 'OD1', 'ND2')):
            b_line = line[:30] + f"{float(line[30:38]) + 0.8:8.3f}" + line[38:]
            if resname_b:
                b_line = b_line[:17] + resname_b + b_line[20:]
            lines.append(line[:16] + 'A' + line[17:54] + f"{occ_a:6.2f}" + line[60:])
            lines.append(b_line[:16] + 'B' + b_line[17:54] + f"{occ_b:6.2f}" + b_line[60:])
        else:
            lines.append(line)
    return lines


class TestAltlocs(unittest.TestCase):

    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)

    def prepared_asn49(self, lines):
        path = os.path.join(self.tmp.name, 'alt.pdb')
        with open(path, 'w') as f:
            f.writelines(lines)
        out, report = prepare.prepare_input(path, self.tmp.name)
        atoms = [r for r in atom_records(out) if r[22:26].strip() == '49' and r[21] == 'A']
        return atoms, report

    def test_highest_occupancy_conformer_kept(self):
        for occ_a, occ_b, expect_x_shift in ((0.6, 0.4, 0.0), (0.3, 0.7, 0.8), (0.5, 0.5, 0.0)):  # tie -> A
            with self.subTest(occ_a=occ_a, occ_b=occ_b):
                atoms, report = self.prepared_asn49(with_altlocs(occ_a, occ_b))
                self.assertEqual(len(atoms), 8)                      # one copy of each atom
                self.assertTrue(all(r[16] == ' ' for r in atoms))    # altloc column cleared
                original = {r[12:16]: float(r[30:38]) for r in atom_records(PDB)
                            if r[21] == 'A' and r[22:26].strip() == '49'}
                cg = [r for r in atoms if r[12:16].strip() == 'CG'][0]
                self.assertAlmostEqual(float(cg[30:38]) - original[cg[12:16]], expect_x_shift, places=3)
                self.assertTrue(any(line.startswith('Alternate conformations') for line in report))

    def test_altlocs_on_hydrogens_only(self):
        # neutron models often give only exchangeable H/D alternate locations; this used to raise KeyError
        lines = []
        for line in read_lines():
            lines.append(line)
            if line.startswith('ATOM') and line[22:26].strip() == '49' and line[12:16].strip() == 'ND2':
                lines.append(line[:12] + ' D21' + 'A' + line[17:54] + '  0.60' + line[60:76] + ' D\n')
                lines.append(line[:12] + ' H21' + 'B' + line[17:54] + '  0.40' + line[60:76] + ' H\n')
        atoms, report = self.prepared_asn49(lines)
        self.assertEqual(len(atoms), 8)  # hydrogens removed, heavy atoms untouched

    def test_point_mutation_heterogeneity(self):
        # conformer B is a different residue type: only conformer A (the higher occupancy) survives
        atoms, _ = self.prepared_asn49(with_altlocs(0.7, 0.3, resname_b='ASP'))
        self.assertEqual({r[17:20] for r in atoms}, {'ASN'})

    def test_altloc_run_matches_input_without_altlocs(self):
        path = os.path.join(self.tmp.name, 'alt.pdb')
        with open(path, 'w') as f:
            f.writelines(with_altlocs(0.6, 0.4))
        alt = rapa.run(path, ligands=['BTN'], output_dir=os.path.join(self.tmp.name, 'alt'))
        base = rapa.run(PDB, ligands=['BTN'], output_dir=os.path.join(self.tmp.name, 'base'))
        self.assertEqual(result_key(alt), result_key(base))
        with open(alt.output_files[0]) as f:
            asn49 = [line for line in f if line.startswith('ATOM') and line[22:26].strip() == '49' and line[21] == 'A']
        self.assertTrue(all(line[16] == ' ' for line in asn49))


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
