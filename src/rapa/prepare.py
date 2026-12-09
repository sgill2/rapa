"""
Input preparation: turn the user's structure file into the hydrogen-free PDB that RAPA works on.

    - mmCIF input (.cif/.mmcif) is converted to PDB format
    - hydrogen and deuterium atoms are removed (except in --ligand residues, whose hydrogens are used for typing)
    - alternate conformations are resolved: per residue, the conformer with the highest occupancy is kept
    - CHARMM residue names are mapped to their AMBER equivalents (HSD/HSE/HSP -> HID/HIE/HIP, LSN -> LYN)
    - protein (ATOM) residues RAPA does not recognize are reported: they are not used as hydrogen-bond partners

Standard PDB residue names need no conversion. The user's input file is never modified: everything is written
to the output folder, and the caller deletes the intermediate files.

Copyright (c) 2025 Ventus Therapeutics U.S., Inc.
Released under the MIT License (see LICENSE).
"""

import os

from . import global_constants as gc
from .errors import RapaInputError

MMCIF_EXTENSIONS = ('.cif', '.mmcif')

# CHARMM (3-letter) residue names -> AMBER names used by RAPA
RESIDUE_NAME_MAP = {'HSD': 'HID', 'HSE': 'HIE', 'HSP': 'HIP', 'LSN': 'LYN'}

# protein residues that are fine to see but are not hydrogen-bond residues RAPA assigns or scores (terminal caps)
KNOWN_NON_SCORED = {'ACE', 'NME', 'NMA'}


def is_hydrogen_atom_line(line):
    """
    Determine whether an ATOM/HETATM PDB line is a hydrogen (or deuterium) atom.

    Primary check uses the element symbol column (columns 77-78, 0-indexed
    76:78) per the PDB format spec. If that column is blank/absent (common in
    older or loosely-formatted PDBs), falls back to a heuristic on the atom
    name field (columns 13-16, 0-indexed 12:16).
    """
    element = line[76:78].strip() if len(line) >= 78 else ''
    if element:
        return element.upper() in ('H', 'D')

    # Fallback: infer from atom name when element column is missing.
    atom_name = line[12:16].strip() if len(line) >= 16 else ''
    if not atom_name:
        return False
    # Standard PDB atom-name convention: hydrogens either start with 'H'
    # (e.g. "H", "HA", "HB2") or, when the name is 4 characters and starts
    # with a digit due to right-justification rules, have 'H' as the next
    # character (e.g. "1HB2", "2HD1").
    if atom_name[0] == 'H':
        return True
    if atom_name[0].isdigit() and len(atom_name) > 1 and atom_name[1] == 'H':
        return True
    return False


def is_mmcif(path):
    return path.lower().endswith(MMCIF_EXTENSIONS)


def mmcif_to_pdb(in_path, out_folder):
    """Convert an mmCIF file to PDB format in out_folder. Returns the path of the written file."""
    from Bio.PDB import MMCIFParser, PDBIO

    try:
        structure = MMCIFParser(QUIET=True).get_structure('input', in_path)
    except Exception as exc:  # Biopython raises several exception types for malformed files
        raise RapaInputError(f"could not read mmCIF file {in_path}: {exc}") from exc
    long_chains = sorted({chain.id for chain in structure.get_chains() if len(chain.id) > 1})
    if long_chains:
        raise RapaInputError(f"chain IDs longer than one character cannot be written to PDB format: "
                             f"{', '.join(long_chains)}. Rename the chains or split the structure")
    if sum(1 for _ in structure.get_atoms()) > 99999:
        raise RapaInputError("the structure has more than 99,999 atoms, which PDB format cannot hold")
    base = os.path.splitext(os.path.basename(in_path))[0]
    out_path = os.path.join(out_folder, f"{base}_fromcif.pdb")
    io = PDBIO()
    io.set_structure(structure)
    io.save(out_path)
    return out_path


def _residue_position(line):
    """Chain, residue number and insertion code: an alternate conformer can even have another residue name."""
    return line[21], line[22:27]


def _occupancy(line):
    try:
        return float(line[54:60])
    except ValueError:
        return 1.0


def choose_altlocs(lines):
    """
    For each residue with alternate conformations, the altloc to keep: highest mean occupancy over its atoms
    (hydrogens ignored), ties to the first listed. Returns {residue position: (kept altloc, {altloc: occupancy})}.
    """
    totals, hydrogen_totals = {}, {}
    for line in lines:
        if line.startswith(('ATOM', 'HETATM')) and line[16] != ' ':
            target = hydrogen_totals if is_hydrogen_atom_line(line) else totals
            per_altloc = target.setdefault(_residue_position(line), {})
            total, count = per_altloc.get(line[16], (0.0, 0))
            per_altloc[line[16]] = (total + _occupancy(line), count + 1)
    for position, per_altloc in hydrogen_totals.items():
        totals.setdefault(position, per_altloc)  # only hydrogens have alternate locations: choose by those
    chosen = {}
    for position, per_altloc in totals.items():
        mean = {alt: total / count for alt, (total, count) in per_altloc.items()}
        order = list(mean)
        keep = max(order, key=lambda alt: (round(mean[alt], 3), -order.index(alt)))
        chosen[position] = (keep, mean)
    return chosen


def prepare_input(in_path, out_folder, keep_resnames=()):
    """
    Write the hydrogen-free, renamed PDB that RAPA works on to {out_folder}/{basename}_stripH.pdb.
    Returns (path, report lines for the .info file). The caller deletes the file.
    """
    if not os.path.exists(in_path):
        raise RapaInputError(f"the input pdb file {in_path} does not exist")

    lines = []
    source = in_path
    converted = None
    if is_mmcif(in_path):
        converted = source = mmcif_to_pdb(in_path, out_folder)
        lines.append(f"Read mmCIF input {os.path.basename(in_path)} (converted to PDB format)\n")

    base = os.path.splitext(os.path.basename(in_path))[0]
    out_path = os.path.join(out_folder, f"{base}_stripH.pdb")
    num_removed = num_kept = 0
    renamed = {}
    unrecognized = {}
    with open(source) as fin:
        input_lines = fin.readlines()
    altlocs = choose_altlocs(input_lines)
    with open(out_path, 'w') as fout:
        for line in input_lines:
            if line.startswith(('ATOM', 'HETATM', 'ANISOU')) and line[16] != ' ':
                # alternate conformation: keep only the chosen conformer, written as a plain atom
                if line[16] != altlocs[_residue_position(line)][0]:
                    continue
                line = line[:16] + ' ' + line[17:]
            if line.startswith('ANISOU') and is_hydrogen_atom_line(line):
                continue
            if line.startswith(('ATOM', 'HETATM')):
                resname = line[17:20].strip()
                if is_hydrogen_atom_line(line) and resname not in keep_resnames:
                    num_removed += 1
                    continue
                num_kept += 1
                new_name = RESIDUE_NAME_MAP.get(resname)
                if new_name:
                    line = line[:17] + f"{new_name:>3s}" + line[20:]
                    renamed.setdefault((resname, new_name), set()).add((line[21], line[22:27].strip()))
                elif (line.startswith('ATOM') and resname not in gc.validResnames and resname not in KNOWN_NON_SCORED
                      and resname not in keep_resnames):
                    unrecognized.setdefault(resname, set()).add((line[21], line[22:27].strip()))
            fout.write(line)
    if converted:
        os.remove(converted)

    print(f"Removed {num_removed} hydrogen/deuterium atom record(s) from {in_path}; "
          f"{num_kept} non-hydrogen atom record(s) written to {out_path}")
    if num_removed:
        lines.append(f"Removed {num_removed} hydrogen/deuterium atom(s) from the input; RAPA places its own\n")
    if altlocs:
        detail = ', '.join(
            f"{chain}:{num.strip()} " + ' '.join(f"{alt}{'*' if alt == keep else ''}={occ:.2f}" for alt, occ in occ_by_alt.items())
            for (chain, num), (keep, occ_by_alt) in sorted(altlocs.items())[:10])
        more = ', ...' if len(altlocs) > 10 else ''
        lines.append(f"Alternate conformations: kept the highest-occupancy conformer (*) of {len(altlocs)} residue(s): "
                     f"{detail}{more}\n")
    for (old, new), residues in sorted(renamed.items()):
        lines.append(f"Renamed {len(residues)} {old} residue(s) to {new} (CHARMM -> AMBER name)\n")
    for name, residues in sorted(unrecognized.items()):
        examples = ', '.join(f"{c}:{n}" for c, n in sorted(residues)[:5]) + (', ...' if len(residues) > 5 else '')
        lines.append(f"WARNING: {len(residues)} {name} residue(s) ({examples}) are not recognized by RAPA and are "
                     f"not used as hydrogen-bond partners\n")
    return out_path, lines
