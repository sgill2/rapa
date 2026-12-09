"""
Ligand support for RAPA.

Ligand (HETATM) residues selected with --ligand take part in the hydrogen-bond
energy evaluation as fixed ("known") partners. Ligand atoms are typed as
donor / acceptor / both from their element and the explicit hydrogens present
in the input PDB:

    O bonded to H  -> both (e.g. hydroxyl)
    O without H    -> acceptor
    N bonded to H  -> donor
    N without H    -> acceptor
    anything else  -> no hydrogen-bonding behavior

Ligand hydrogens are kept from the input and used directly when a ligand atom
acts as a donor. Ligands carry no lone-pair atoms, so when a ligand atom acts
as an acceptor its lone pair is assumed to point straight at the partner atom
(the best-case orientation, gamma = 0).

If a ligand has no hydrogens at all, donors cannot be identified: its O atoms
are treated as acceptors, its N atoms are ignored, and a warning is reported.

Copyright (c) 2025 Ventus Therapeutics U.S., Inc.
Released under the MIT License (see LICENSE).
"""

import contextlib

import numpy as np

from . import global_constants as gc
from .errors import RapaInputError


def is_ligand_residue(residue):
    """True if this residue was selected as a ligand with --ligand."""
    return getattr(residue, 'is_ligand', False)


def is_ligand_atom(atom):
    """True if this atom belongs to a residue selected as a ligand."""
    return is_ligand_residue(atom.get_parent())


_waters_ignored = False


def is_water_residue(residue):
    """True if this residue is a crystallographic water included with --waters (and not inside waters_ignored())."""
    return not _waters_ignored and getattr(residue, 'is_water', False)


@contextlib.contextmanager
def waters_ignored():
    """
    Leave waters out of scoring inside this block. Used for the HIP test: without an electrostatics or pKa term,
    best-case waters next to both ring nitrogens would make every solvated His look protonated.
    """
    global _waters_ignored
    previous, _waters_ignored = _waters_ignored, True
    try:
        yield
    finally:
        _waters_ignored = previous


def is_water_atom(atom):
    """True if this atom belongs to a water included with --waters."""
    return is_water_residue(atom.get_parent())


def is_fixed_partner_residue(residue):
    """True for non-protein residues that take part in scoring as fixed partners: --ligand residues and --waters."""
    return is_ligand_residue(residue) or is_water_residue(residue)


def is_fixed_partner_atom(atom):
    return is_fixed_partner_residue(atom.get_parent())


def pseudo_hydrogen_toward(donor_atom, partner_atom, bond_length=None):
    """
    Hydrogen coordinate for a water donor: one O-H bond length from the oxygen, pointing straight at the partner
    (the best-case orientation, theta = 0). Waters are free to rotate, so each contact is scored as if the water
    were oriented for it.
    """
    bond_length = gc.water_OH_dist if bond_length is None else bond_length
    direction = partner_atom.coord - donor_atom.coord
    norm = np.linalg.norm(direction)
    if norm < 1e-8:
        return donor_atom.coord.copy()
    return donor_atom.coord + bond_length * direction / norm


def _is_hydrogen(atom):
    """Hydrogen or deuterium (neutron structures model exchanged hydrogens as D)."""
    element = (atom.element or '').strip().upper()
    if element:
        return element in ('H', 'D')
    return atom.get_id().lstrip('0123456789').upper().startswith(('H', 'D'))


def get_ligand_hydrogens_bonded_to(atom):
    """Hydrogen atoms of the same ligand residue that are bonded to the given heavy atom."""
    return [h for h in atom.get_parent() if _is_hydrogen(h) and (h - atom) < gc.ligand_hbond_H_dist]


def pseudo_lonepair_toward(acceptor_atom, partner_atom):
    """
    Lone-pair coordinate for a ligand acceptor: 1 Angstrom from the acceptor, pointing straight at the partner.
    """
    direction = partner_atom.coord - acceptor_atom.coord
    norm = np.linalg.norm(direction)
    if norm < 1e-8:
        return acceptor_atom.coord.copy()
    return acceptor_atom.coord + direction / norm


def type_ligand_residue(residue):
    """
    Mark a residue as a ligand and assign a hydrogen-bonding behavior to each of its atoms.
    Returns a dict summarizing the typing: {'donor': [...], 'acceptor': [...], 'both': [...], 'has_H': bool}
    """
    residue.is_ligand = True
    hydrogens = [a for a in residue if _is_hydrogen(a)]
    has_H = len(hydrogens) > 0
    summary = {'donor': [], 'acceptor': [], 'both': [], 'has_H': has_H}

    for atom in residue:
        element = (atom.element or '').strip().upper()
        behavior = gc.doesNothing
        if element in ('N', 'O') and not _is_hydrogen(atom):
            bonded_H = [h for h in hydrogens if (h - atom) < gc.ligand_hbond_H_dist]
            if element == 'O':
                behavior = gc.both if bonded_H else gc.acceptor
            elif bonded_H:
                behavior = gc.donor
            elif has_H:
                # nitrogen with no hydrogen in a ligand that does have explicit hydrogens
                behavior = gc.acceptor
            # else: ligand has no hydrogens at all, N could be donor or acceptor, so ignore it

        atom.ligand_behavior = behavior
        if behavior is gc.donor:
            summary['donor'].append(atom.get_id())
        elif behavior is gc.acceptor:
            summary['acceptor'].append(atom.get_id())
        elif behavior is gc.both:
            summary['both'].append(atom.get_id())

    return summary


def find_ligand_residues(structure, ligand_names):
    """All residues in the structure whose residue name is in ligand_names."""
    return [res for res in structure.get_residues() if res.resname.strip() in ligand_names]


def setup_ligands(structure, ligand_names):
    """
    Find and type all ligand residues. Returns a list of report lines describing what was found.
    Raises RapaInputError if a requested ligand name is not present in the structure.
    """
    ligands = find_ligand_residues(structure, ligand_names)
    found_names = {res.resname.strip() for res in ligands}
    missing = sorted(set(ligand_names) - found_names)
    if missing:
        raise RapaInputError(f"--ligand residue name(s) not found in the input PDB: {', '.join(missing)}")

    lines = []
    for res in ligands:
        if res.resname.strip() in gc.water_resnames:
            raise RapaInputError(f"{res.resname.strip()} is a water; use --waters instead of --ligand")
        summary = type_ligand_residue(res)
        label = f"{res.resname.strip()}-{res.id[1]} of chain {res.get_parent().id}"
        lines.append(f" {label}: donors {summary['donor'] or '-'}, acceptors {summary['acceptor'] or '-'}, "
                     f"donor/acceptor {summary['both'] or '-'}\n")
        if not summary['has_H']:
            lines.append(f"  WARNING: {label} has no hydrogens, so its donors cannot be identified. "
                         f"O atoms are treated as acceptors and N atoms are ignored. "
                         f"Provide the ligand with explicit hydrogens for a better result.\n")
    return lines


def find_water_residues(structure):
    """All water residues in the structure (residue names in gc.water_resnames)."""
    return [res for res in structure.get_residues() if res.resname.strip() in gc.water_resnames]


def setup_waters(structure):
    """
    Mark crystallographic waters as fixed hydrogen-bond partners for --waters.

    Each water oxygen can donate and accept (behavior "both"). Water hydrogens are not used: a water is free to
    rotate, so every contact is scored at its best-case geometry (hydrogen or lone pair pointing straight at the
    partner) and like-like repulsion is not applied. This is optimistic for a water with many partners, but it
    lets bridging waters take part in the scoring without having to orient them.

    Returns report lines for the .info file.
    """
    waters = find_water_residues(structure)
    for res in waters:
        res.is_water = True
        for atom in res:
            element = (atom.element or '').strip().upper() or atom.get_id().lstrip('0123456789')[:1].upper()
            atom.ligand_behavior = gc.both if element == 'O' else gc.doesNothing
    if not waters:
        return ["Waters (--waters): none found in the input\n"]
    names = sorted({res.resname.strip() for res in waters})
    return [f"Waters used as hydrogen-bond partners (--waters): {len(waters)} ({', '.join(names)}), "
            f"scored at best-case orientation\n"]
