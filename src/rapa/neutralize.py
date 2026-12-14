"""
Net-charge neutralization (--neutralize): after RAPA has assigned every residue, change the protonation state of
solvent-exposed charged residues away from the binding site until the protein's net charge reaches a target
(default 0). Useful for solvent simulations whose analysis is affected by neutralizing counter-ions.

Allowed changes (protein net charge in parentheses):
    to remove positive charge (-1):  HIP -> HID/HIE (the tautomer RAPA scored lower), then LYS -> LYN
    to remove negative charge (+1):  HID/HIE -> HIP, then GLU -> GLH, then ASP -> ASH
The order follows the side-chain pKa (His ~6.5 is the easiest to change, then Glu ~4.3 / Asp ~3.9, Lys ~10.5).
Within a residue type, the most solvent-exposed residues come first, then those farthest from the ligands.

A residue is a candidate only if it is
    - solvent exposed: relative SASA >= gc.neutralize_exposure (Shrake-Rupley over heavy atoms, waters excluded,
      relative to the theoretical maximum of Tien et al., PLoS ONE 2013)
    - farther than gc.neutralize_distance from every --ligand atom (no limit without --ligand)
    - not in a salt bridge (charged atoms within 4 A of an opposite charge), and for HID/HIE -> HIP, not next to
      another positive group
    - assigned by RAPA (not --fix, metal-bound, or incomplete)

Net charge counts the protein only: residues (ASP/GLU/CYM -1, SEP/TPO/PTR -2, LYS/ARG/HIP +1, HIM -1) plus free
termini (+1 N-terminus, -1 C-terminus with OXT). Ligands and ions are listed but not counted, since RAPA does not
know their charges. If the target cannot be reached, RapaNeutralizationError is raised.

Copyright (c) 2025 Ventus Therapeutics U.S., Inc.
Released under the MIT License (see LICENSE).
"""

import copy

import numpy as np
from Bio.PDB import NeighborSearch
from Bio.PDB.SASA import ShrakeRupley

from . import global_constants as gc
from . import ligand as lig
from .errors import RapaNeutralizationError

RESIDUE_CHARGE = {'ASP': -1, 'GLU': -1, 'CYM': -1, 'HIM': -1, 'SEP': -2, 'TPO': -2, 'PTR': -2,
                  'LYS': 1, 'ARG': 1, 'HIP': 1}
NEGATIVE_ATOMS = {'ASP': ('OD1', 'OD2'), 'GLU': ('OE1', 'OE2'), 'CYM': ('SG',)}
POSITIVE_ATOMS = {'LYS': ('NZ',), 'ARG': ('NE', 'NH1', 'NH2'), 'HIP': ('ND1', 'NE2')}
HIS_RING_N = ('ND1', 'NE2')
SALT_BRIDGE_DIST = 4.0
# theoretical maximum SASA (A^2) of residue X in Gly-X-Gly, Tien et al. 2013
MAX_SASA = {'ALA': 129, 'ARG': 274, 'ASN': 195, 'ASP': 193, 'CYS': 167, 'GLN': 225, 'GLU': 223, 'GLY': 104,
            'HIS': 224, 'ILE': 197, 'LEU': 201, 'LYS': 236, 'MET': 224, 'PHE': 240, 'PRO': 159, 'SER': 155,
            'THR': 172, 'TRP': 285, 'TYR': 263, 'VAL': 174}
FAMILY = {'ASH': 'ASP', 'GLH': 'GLU', 'LYN': 'LYS', 'HID': 'HIS', 'HIE': 'HIS', 'HIP': 'HIS', 'HIM': 'HIS',
          'CYX': 'CYS', 'CYM': 'CYS'}
# change -> (new name, charge change, preference: lower first)
CHANGES = {'HIP': (None, -1, 0), 'LYS': ('LYN', -1, 1), 'HID': ('HIP', +1, 0), 'HIE': ('HIP', +1, 0),
           'GLU': ('GLH', +1, 1), 'ASP': ('ASH', +1, 2)}


def _is_protein(residue):
    return residue.id[0] == ' ' and residue.resname in gc.validResnames


def residue_charge(residue):
    """Formal charge of a protein residue in its current state, including free termini."""
    charge = RESIDUE_CHARGE.get(residue.resname, 0)
    if getattr(residue, 'is_n_terminus', False):
        charge += 1
    if 'OXT' in residue:
        charge -= 1
    return charge


def net_charge(structure):
    """Net formal charge of the protein (first model): residues plus free termini; ligands and ions not counted."""
    model = next(iter(structure))
    return sum(residue_charge(r) for r in model.get_residues() if _is_protein(r))


def _charged_atoms(model):
    """(atom, sign) for the charged groups of the protein in its current states."""
    out = []
    for res in model.get_residues():
        if not _is_protein(res):
            continue
        for name in NEGATIVE_ATOMS.get(res.resname, ()):
            if name in res:
                out.append((res[name], -1))
        for name in POSITIVE_ATOMS.get(res.resname, ()):
            if name in res:
                out.append((res[name], +1))
        if getattr(res, 'is_n_terminus', False) and 'N' in res:
            out.append((res['N'], +1))
        if 'OXT' in res:
            out += [(res['O'], -1), (res['OXT'], -1)]
    return out


def relative_sasa(model):
    """{residue full_id: relative SASA} for the protein residues, heavy atoms only, waters excluded."""
    work = copy.deepcopy(model)
    sr = ShrakeRupley()
    radii = sr.radii_dict
    for res in list(work.get_residues()):
        chain = res.get_parent()
        if lig.is_water_residue(res) or res.resname.strip() in gc.water_resnames:
            chain.detach_child(res.id)
            continue
        for atom in list(res):
            element = (atom.element or '').strip().upper()
            if element in ('H', 'D') or atom.get_id().startswith('LP') or element not in radii:
                res.detach_child(atom.get_id())
    sr.compute(work, level='R')
    out = {}
    for res in work.get_residues():
        family = FAMILY.get(res.resname, res.resname)
        if _is_protein(res) and family in MAX_SASA:
            out[(res.get_parent().id, res.id)] = res.sasa / MAX_SASA[family]
    return out


def _his_neutral_state(residue):
    """HID or HIE for a HIP being neutralized: the one RAPA scored lower (HIE if it has no energies)."""
    energies = getattr(residue, 'rapa_state_energies', None) or {}
    suffix = 'R' if getattr(residue, 'isRotamer', 0) else ''
    scored = {t: energies[t + suffix] for t in ('HID', 'HIE') if t + suffix in energies}
    return min(scored, key=scored.get) if scored else 'HIE'


def _strip_added_atoms(residue):
    """Remove hydrogens/lone pairs RAPA added to a residue whose state is changed (outputs are written without them)."""
    for atom in list(residue):
        if atom.get_id().startswith('LP') or ((atom.element or '').strip().upper() == 'H' and atom.get_id() != 'H'):
            residue.detach_child(atom.get_id())


def neutralize(structure, output_name):
    """
    Change states of eligible residues until the protein's net charge is gc.neutralize_target.
    Returns report lines for the .info file; raises RapaNeutralizationError if the target cannot be reached.
    """
    model = next(iter(structure))
    target = gc.neutralize_target
    before = net_charge(structure)
    lines = [f"\nNeutralization (--neutralize {target}) of {output_name}: protein net charge {before:+d}\n"]
    not_counted = sorted({f"{r.resname.strip()}-{r.id[1]}" for r in model.get_residues() if not _is_protein(r)
                          and not lig.is_water_residue(r) and r.resname.strip() not in gc.water_resnames})
    if not_counted:
        lines.append(f" not counted (ligands/ions): {', '.join(not_counted[:12])}{' ...' if len(not_counted) > 12 else ''}\n")
    needed = target - before
    if needed == 0:
        lines.append(" already at the target, nothing changed\n")
        return lines
    direction = 1 if needed > 0 else -1

    ligand_atoms = [a for r in model.get_residues() if lig.is_ligand_residue(r) for a in r
                    if (a.element or '').strip().upper() not in ('H', 'D')]
    ligand_search = NeighborSearch(ligand_atoms) if ligand_atoms else None
    charged = _charged_atoms(model)
    charge_search = NeighborSearch([a for a, _ in charged]) if charged else None
    sign_of = {id(a): s for a, s in charged}
    exposure = relative_sasa(model)

    candidates, rejected = [], {'buried': 0, 'near ligand': 0, 'salt bridge / like charge': 0}
    for res in model.get_residues():
        if not _is_protein(res) or res.resname not in CHANGES:
            continue
        new_name, delta, preference = CHANGES[res.resname]
        if delta != direction or getattr(res, 'rapa_source', 'default') in ('fixed', 'metal', 'incomplete'):
            continue
        rel = exposure.get((res.get_parent().id, res.id), 0.0)
        if rel < gc.neutralize_exposure:
            rejected['buried'] += 1
            continue
        distance = None
        if ligand_search is not None:
            heavy = [a for a in res if (a.element or '').strip().upper() not in ('H', 'D') and not a.get_id().startswith('LP')]
            distance = min(min((a - b for b in ligand_search.search(a.coord, gc.neutralize_distance + 30.0)),
                               default=np.inf) for a in heavy)
            if distance <= gc.neutralize_distance:
                rejected['near ligand'] += 1
                continue
        # removing charge must not break a salt bridge; adding charge (His -> HIP) must not sit next to a positive group
        group = (NEGATIVE_ATOMS.get(res.resname) or POSITIVE_ATOMS.get(res.resname) or HIS_RING_N)
        charge = RESIDUE_CHARGE.get(res.resname, 0)
        partner_sign = -charge if charge else delta  # removing charge: opposite charges; adding +1: other positives
        contact = charge_search is not None and any(
            sign_of[id(b)] == partner_sign and b.get_parent() is not res
            for name in group if name in res for b in charge_search.search(res[name].coord, SALT_BRIDGE_DIST))
        if contact:
            rejected['salt bridge / like charge'] += 1
            continue
        candidates.append((preference, -rel, -(distance if distance is not None else 0.0), res, new_name, rel, distance))

    candidates.sort(key=lambda c: (c[0], c[1], c[2], c[3].get_parent().id, c[3].id[1]))
    if len(candidates) < abs(needed):
        kind = 'add positive charge (protonate His/Glu/Asp)' if direction > 0 else 'remove positive charge (HIP, Lys)'
        reasons = ', '.join(f"{n} {k}" for k, n in rejected.items() if n)
        raise RapaNeutralizationError(
            f"cannot reach net charge {target:+d} for {output_name}: the protein's net charge is {before:+d}, so "
            f"{abs(needed)} residue(s) must change to {kind}, but only {len(candidates)} meet the criteria "
            f"(relative SASA >= {gc.neutralize_exposure}, more than {gc.neutralize_distance} A from the ligands, not in "
            f"a salt bridge; excluded: {reasons or 'none'}). Lower --neutralize_exposure or --neutralize_distance, or "
            f"choose another target")

    for _, _, _, res, new_name, rel, distance in candidates[:abs(needed)]:
        old = res.resname + ('R' if res.resname in ('HID', 'HIE', 'HIP') and getattr(res, 'isRotamer', 0) else '')
        new_name = new_name or _his_neutral_state(res)
        _strip_added_atoms(res)
        res.resname = new_name
        res.rapa_source = 'neutralized'
        where = f", {distance:.1f} A from the ligands" if distance is not None else ''
        lines.append(f" {res.get_parent().id}:{res.id[1]}{res.id[2].strip()} {old} -> {new_name} "
                     f"(relative SASA {rel:.2f}{where})\n")
    after = net_charge(structure)
    lines.append(f" protein net charge {before:+d} -> {after:+d}\n")
    return lines
