"""
Tests for --waters (crystallographic waters as hydrogen-bond partners) and --clash (steric clash term),
on streptavidin-biotin (examples/1stp_btnH.pdb).

Run with:   python tests/test_waters_clash.py     (or: pytest tests/)
Takes about 15 seconds.
"""

import os
import sys
import tempfile
import unittest

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'src'))  # so the tests also run without installing

import rapa  # noqa: E402
from rapa import ligand as lig  # noqa: E402
from rapa import global_constants as gc  # noqa: E402
from Bio.PDB import PDBParser  # noqa: E402

PDB = os.path.join(REPO, 'examples', '1stp_btnH.pdb')

# Asn85 side chain in 1stp; the probe carbon sits 2.7 A from ND2 along the N-H that points away from OD1,
# i.e. ~1.7 A from that hydrogen when Asn85 keeps its input orientation, and far from any hydrogen when flipped.
ASN85 = {'CG': (10.149, 13.875, -17.262), 'OD1': (9.665, 12.989, -16.532), 'ND2': (9.971, 15.168, -17.076)}


def row(result, chain, resnum):
    """The residue's row in the first (lowest-energy) output model."""
    first = os.path.basename(result.output_files[0])
    rows = [r for r in result.residues if r['chain'] == chain and r['resnum'] == resnum and r['output_file'] == first]
    assert len(rows) == 1, rows
    return rows[0]


def write_with_probe(path):
    cg, od1, nd2 = (np.array(ASN85[k]) for k in ('CG', 'OD1', 'ND2'))
    u = (nd2 - cg) / np.linalg.norm(nd2 - cg)
    w = (od1 - cg) - np.dot(od1 - cg, u) * u
    w /= np.linalg.norm(w)
    probe = nd2 + 2.7 * (0.5 * u - np.sqrt(3) / 2 * w)
    line = f"HETATM 9001  C1  MTH A 900    {probe[0]:8.3f}{probe[1]:8.3f}{probe[2]:8.3f}  1.00 20.00           C  \n"
    with open(PDB) as f:
        lines = f.readlines()
    last = max(i for i, text in enumerate(lines) if text.startswith(('ATOM', 'HETATM')))
    with open(path, 'w') as f:
        f.writelines(lines[:last + 1] + [line] + lines[last + 1:])


class TestWaters(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.base = rapa.run(PDB, ligands=['BTN'], output_dir=os.path.join(cls.tmp.name, 'base'))
        cls.waters = rapa.run(PDB, ligands=['BTN'], waters=True, output_dir=os.path.join(cls.tmp.name, 'waters'))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_setup_marks_water_oxygens_as_both(self):
        structure = PDBParser(QUIET=True).get_structure('x', PDB)
        lines = lig.setup_waters(structure)
        waters = lig.find_water_residues(structure)
        self.assertEqual(len(waters), 84)
        self.assertIn('84', lines[0])
        for res in waters:
            self.assertTrue(lig.is_water_residue(res))
            self.assertTrue(all(atom.ligand_behavior is gc.both for atom in res))
        with lig.waters_ignored():
            self.assertFalse(lig.is_water_residue(waters[0]))
        self.assertTrue(lig.is_water_residue(waters[0]))

    def test_pseudo_hydrogen_points_at_partner(self):
        structure = PDBParser(QUIET=True).get_structure('x', PDB)
        water = lig.find_water_residues(structure)[0]['O']
        partner = next(a for a in structure.get_atoms() if a.get_id() == 'OD1')
        h = lig.pseudo_hydrogen_toward(water, partner)
        self.assertAlmostEqual(float(np.linalg.norm(h - water.coord)), gc.water_OH_dist, places=4)
        to_h, to_partner = h - water.coord, partner.coord - water.coord
        cos = np.dot(to_h, to_partner) / (np.linalg.norm(to_h) * np.linalg.norm(to_partner))
        self.assertAlmostEqual(float(cos), 1.0, places=5)

    def test_waters_score_his_only(self):
        # His127 has crystallographic waters next to its ring: its tautomers score better with them
        base, wet = row(self.base, 'A', 127)['state_energies'], row(self.waters, 'A', 127)['state_energies']
        self.assertLess(min(wet.values()), min(base.values()) - 1.0)
        # Gln24 also has waters next to its amide, but waters do not score Asn/Gln (gc.waters_for = 'his')
        self.assertEqual(row(self.waters, 'A', 24)['state_energies'], row(self.base, 'A', 24)['state_energies'])

    def test_waters_alone_do_not_make_histidines_charged(self):
        for r in self.waters.residues:  # every output model
            if r['input_name'] in ('HIS', 'HID', 'HIE'):
                base = row(self.base, r['chain'], r['resnum'])
                if base['output_name'] != 'HIP':
                    self.assertNotEqual(r['output_name'], 'HIP', f"{r['chain']}:{r['resnum']}")

    def test_waters_are_not_ligands(self):
        with self.assertRaises(rapa.RapaInputError):
            rapa.run(PDB, ligands=['HOH'], output_dir=os.path.join(self.tmp.name, 'hoh'))


class TestClash(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        pdb = os.path.join(cls.tmp.name, 'probe.pdb')
        write_with_probe(pdb)
        cls.no_probe = rapa.run(PDB, clash=True, output_dir=os.path.join(cls.tmp.name, 'no_probe'))
        cls.plain = rapa.run(PDB, output_dir=os.path.join(cls.tmp.name, 'plain'))
        cls.without = rapa.run(pdb, output_dir=os.path.join(cls.tmp.name, 'without'))
        cls.with_clash = rapa.run(pdb, clash=True, output_dir=os.path.join(cls.tmp.name, 'with'))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_no_change_without_clashes(self):
        # the input structure has no polar-H overlaps beyond the allowance, so --clash changes nothing
        for a, b in zip(self.plain.residues, self.no_probe.residues):
            self.assertEqual(a['state_energies'], b['state_energies'], f"{a['chain']}:{a['resnum']}")

    def test_probe_is_ignored_without_clash(self):
        # (the extra atom renumbers the file, which can move energies in the third decimal)
        without, plain = row(self.without, 'A', 85)['state_energies'], row(self.plain, 'A', 85)['state_energies']
        for state in plain:
            self.assertAlmostEqual(without[state], plain[state], delta=0.01)

    def test_clash_penalizes_only_the_clashing_orientation(self):
        before = row(self.without, 'A', 85)['state_energies']
        after = row(self.with_clash, 'A', 85)['state_energies']
        self.assertGreater(after['ASN'] - before['ASN'], 3.0)    # its N-H runs into the probe carbon
        self.assertAlmostEqual(after['ASNR'], before['ASNR'], delta=0.01)  # flipped: no hydrogen near the probe


if __name__ == '__main__':
    unittest.main(verbosity=2)
