"""
Metal sites (gc.metal_sites): residues that coordinate a metal are fixed instead of assigned.

Uses HIV protease (examples/1xl2_noH.pdb), which has no metals, with metal ions added next to:
  - the catalytic Asp25 of chain A (Ca2+ on OD1): Asp A25 must stay deprotonated, and its pair partner Asp B25
    (normally resolved together with it) is kept deprotonated too. Without the metal RAPA protonates one of them.
  - His A69 (Fe on NE2): HIS -> HID (the hydrogen sits on the free ring N, ND1)
  - Cys A67 (Zn on SG): CYS -> CYM
Zn-bound His in carbonic anhydrase (1bcd): His94/His96 bind through NE2 (HID), His119 through ND1 (HIE).

Run with:   python tests/test_metals.py     (or: pytest tests/)
Takes about 10 seconds.
"""

import os
import sys
import tempfile
import unittest

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(REPO, 'src'))  # so the tests also run without installing

import rapa  # noqa: E402
from rapa import state_assignment as sa  # noqa: E402
from Bio.PDB import PDBParser  # noqa: E402

PDB = os.path.join(REPO, 'examples', '1xl2_noH.pdb')


def hetatm(serial, resname, element, resnum, coord):
    name = element.rjust(2) + '  '
    return (f"HETATM{serial:5d} {name} {resname:>3s} A{resnum:4d}    "
            f"{coord[0]:8.3f}{coord[1]:8.3f}{coord[2]:8.3f}  1.00 20.00          {element.rjust(2)}  \n")


def along(origin_atom, through_atom, distance):
    """Point `distance` Angstrom beyond through_atom, on the line origin_atom -> through_atom."""
    v = through_atom.coord - origin_atom.coord
    return through_atom.coord + distance * v / np.linalg.norm(v)


def write_with_metals(path):
    chain = PDBParser(QUIET=True).get_structure('x', PDB)[0]['A']
    asp, his, cys = chain[25], chain[69], chain[67]
    ring = np.mean([his[a].coord for a in ('CG', 'ND1', 'CD2', 'CE1', 'NE2')], axis=0)
    ne2_out = his['NE2'].coord + 2.1 * (his['NE2'].coord - ring) / np.linalg.norm(his['NE2'].coord - ring)
    metals = [hetatm(9001, 'CA', 'CA', 901, along(asp['CG'], asp['OD1'], 2.4)),
              hetatm(9002, 'FE2', 'FE', 902, ne2_out),
              hetatm(9003, 'ZN', 'ZN', 903, along(cys['CB'], cys['SG'], 2.3))]
    with open(PDB) as f:
        lines = f.readlines()
    last = max(i for i, text in enumerate(lines) if text.startswith(('ATOM', 'HETATM')))
    with open(path, 'w') as f:
        f.writelines(lines[:last + 1] + metals + lines[last + 1:])


def row(result, chain, resnum):
    first = os.path.basename(result.output_files[0])
    rows = [r for r in result.residues if r['chain'] == chain and r['resnum'] == resnum and r['output_file'] == first]
    assert len(rows) == 1, rows
    return rows[0]


class TestMetals(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.TemporaryDirectory()
        cls.pdb = os.path.join(cls.tmp.name, '1xl2_metals.pdb')
        write_with_metals(cls.pdb)
        cls.plain = rapa.run(PDB, output_dir=os.path.join(cls.tmp.name, 'plain'))
        cls.metals = rapa.run(cls.pdb, output_dir=os.path.join(cls.tmp.name, 'metals'))

    @classmethod
    def tearDownClass(cls):
        cls.tmp.cleanup()

    def test_metal_names(self):
        self.assertIsNotNone(sa.metal_params('ZN'))
        self.assertEqual(sa.metal_params('FE2'), sa.metal_params('FE'))
        self.assertIsNone(sa.metal_params('HOH'))
        self.assertIsNone(sa.metal_params('CA')['N'])  # calcium binds oxygen only

    def test_zinc_his_tautomers_in_carbonic_anhydrase(self):
        # His94 and His96 bind Zn through NE2 (-> HID), His119 through ND1 (-> HIE)
        structure = PDBParser(QUIET=True).get_structure('1bcd', os.path.join(REPO, 'examples', '1bcd_noH.pdb'))
        metals = sa.get_metal_atoms(structure)
        chain = structure[0]['A']
        self.assertEqual([sa.metal_his_state(chain[n], metals) for n in (94, 96, 119)], ['HID', 'HID', 'HIE'])

    def test_flipped_ring_in_input(self):
        # swap the ring atom labels of Zn-bound His94 (NE2-bound) and His119 (ND1-bound), as in a misoriented input
        structure = PDBParser(QUIET=True).get_structure('1bcd', os.path.join(REPO, 'examples', '1bcd_noH.pdb'))
        chain = structure[0]['A']
        for n in (94, 119):
            for a, b in (('ND1', 'CD2'), ('CE1', 'NE2')):
                ca, cb = chain[n][a].get_coord().copy(), chain[n][b].get_coord().copy()
                chain[n][a].set_coord(cb)
                chain[n][b].set_coord(ca)
        metals = sa.get_metal_atoms(structure)
        self.assertEqual([sa.metal_his_state(chain[n], metals) for n in (94, 119)], ['HIDR', 'HIER'])
        self.assertIsNone(sa.metal_his_state(chain[64], metals))  # His64 is not a zinc ligand

    def test_without_metal_dyad_has_one_ash(self):
        # the catalytic Asp25 pair shares one proton; which of the two (nearly symmetric) carries it may vary
        self.assertEqual(sorted(row(self.plain, c, 25)['output_name'] for c in 'AB'), ['ASH', 'ASP'])

    def test_calcium_keeps_carboxylate_and_partner_deprotonated(self):
        a25, b25 = row(self.metals, 'A', 25), row(self.metals, 'B', 25)
        self.assertEqual((a25['output_name'], a25['source']), ('ASP', 'metal'))
        self.assertEqual((b25['output_name'], b25['source']), ('ASP', 'pair_partner_fixed'))

    def test_iron_his_is_him(self):
        r = row(self.metals, 'A', 69)
        self.assertEqual((r['output_name'], r['source']), ('HID', 'metal'))
        self.assertNotEqual(row(self.metals, 'B', 69)['source'], 'metal')  # no metal on chain B

    def test_zinc_cys_is_cym(self):
        r = row(self.metals, 'A', 67)
        self.assertEqual((r['output_name'], r['source']), ('CYM', 'metal'))
        # no metal on chain B: Cys B67 is left alone (untouched residues have no summary row)
        self.assertFalse([x for x in self.metals.residues if x['chain'] == 'B' and x['resnum'] == 67])

    def test_metal_sites_reported(self):
        with open(self.metals.info_file) as f:
            info = f.read()
        self.assertIn('ASP-25 of chain A coordinates CA-901', info)
        self.assertIn('HIS-69 of chain A coordinates FE2-902: set to HID', info)
        self.assertIn('CYS-67 of chain A coordinates ZN-903', info)


if __name__ == '__main__':
    unittest.main(verbosity=2)
