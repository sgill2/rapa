"""
Build the RAPA benchmark set from neutron-diffraction structures in the PDB.

Neutron diffraction locates hydrogen/deuterium atoms, so His tautomers, Asn/Gln amide orientations and Asp/Glu
protonation states can be read from the deposited model. This script selects a non-redundant set:

    1. all entries whose experimental methods include NEUTRON DIFFRACTION (RCSB search API)
    2. protein only (no nucleic acid), resolution <= --max_resolution, at most --max_residues deposited residues
    3. one entry per protein: entries are grouped by their sorted UniProt accessions (or, without UniProt, by their
       sequences) and the best-resolution entry of each group is kept (ties: the most recent ID)
    4. each protein group goes to the 'tune' or the 'holdout' half (hash of its UniProt accessions). Parameters are
       chosen on the tune half only; the holdout half is for the final check.

Writes benchmark/neutron_set.csv (committed, so runs are reproducible). Needs network access to rcsb.org.

    python benchmark/build_set.py [--max_resolution 2.5] [--max_residues 1500]
"""

import argparse
import csv
import hashlib
import json
import os
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
SEARCH_URL = 'https://search.rcsb.org/rcsbsearch/v2/query'
GRAPHQL_URL = 'https://data.rcsb.org/graphql'
FIELDS = ['pdb_id', 'resolution', 'residues', 'uniprot', 'group_size', 'methods', 'split']


def split_for(uniprot, pdb_id):
    """Tune/holdout half, decided by the protein group (UniProt accessions, else the entry), so that a protein never
    appears in both halves. Deterministic: rebuilding the set keeps every group in the same half."""
    key = uniprot if uniprot != '-' else pdb_id
    return 'tune' if int(hashlib.sha1(key.encode()).hexdigest(), 16) % 2 == 0 else 'holdout'


def post_json(url, payload):
    request = urllib.request.Request(url, data=json.dumps(payload).encode(),
                                     headers={'Content-Type': 'application/json'})
    with urllib.request.urlopen(request, timeout=120) as response:
        return json.load(response)


def neutron_entry_ids():
    query = {'query': {'type': 'terminal', 'service': 'text',
                       'parameters': {'attribute': 'exptl.method', 'operator': 'exact_match',
                                      'value': 'NEUTRON DIFFRACTION'}},
             'return_type': 'entry', 'request_options': {'return_all_hits': True}}
    return sorted(hit['identifier'] for hit in post_json(SEARCH_URL, query)['result_set'])


def entry_metadata(ids):
    query = '''query($ids: [String!]!) { entries(entry_ids: $ids) {
        rcsb_id exptl { method }
        rcsb_entry_info { resolution_combined deposited_polymer_monomer_count
                          polymer_entity_count_protein polymer_entity_count_nucleic_acid }
        polymer_entities { rcsb_polymer_entity_container_identifiers { uniprot_ids }
                           entity_poly { pdbx_seq_one_letter_code_can } } } }'''
    entries = []
    for start in range(0, len(ids), 100):
        entries += post_json(GRAPHQL_URL, {'query': query, 'variables': {'ids': ids[start:start + 100]}})['data']['entries']
    return entries


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--max_resolution', type=float, default=2.5)
    parser.add_argument('--max_residues', type=int, default=1500)
    parser.add_argument('--out', default=os.path.join(HERE, 'neutron_set.csv'))
    args = parser.parse_args()

    ids = neutron_entry_ids()
    print(f"{len(ids)} entries with neutron diffraction")
    groups = {}
    skipped = {'nucleic acid / no protein': 0, 'resolution': 0, 'size': 0}
    for entry in entry_metadata(ids):
        info = entry['rcsb_entry_info']
        if info['polymer_entity_count_nucleic_acid'] or not info['polymer_entity_count_protein']:
            skipped['nucleic acid / no protein'] += 1
            continue
        resolution = round(min(info['resolution_combined'] or [99.0]), 3)
        if resolution > args.max_resolution:
            skipped['resolution'] += 1
            continue
        if info['deposited_polymer_monomer_count'] > args.max_residues:
            skipped['size'] += 1
            continue
        uniprot = sorted({u for e in entry['polymer_entities']
                          for u in (e['rcsb_polymer_entity_container_identifiers']['uniprot_ids'] or [])})
        key = ('uniprot', tuple(uniprot)) if uniprot else \
              ('sequence', tuple(sorted(e['entity_poly']['pdbx_seq_one_letter_code_can'] for e in entry['polymer_entities'])))
        groups.setdefault(key, []).append({
            'pdb_id': entry['rcsb_id'], 'resolution': resolution, 'residues': info['deposited_polymer_monomer_count'],
            'uniprot': ' '.join(uniprot) or '-', 'methods': '+'.join(sorted(m['method'] for m in entry['exptl']))})

    chosen = []
    for members in groups.values():
        best = sorted(members, key=lambda m: (m['resolution'], m['pdb_id']))
        top = [m for m in best if m['resolution'] == best[0]['resolution']]
        pick = max(top, key=lambda m: m['pdb_id'])  # most recent ID among the best resolution
        pick['group_size'] = len(members)
        pick['split'] = split_for(pick['uniprot'], pick['pdb_id'])
        chosen.append(pick)
    chosen.sort(key=lambda m: m['pdb_id'])

    with open(args.out, 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(chosen)
    print(f"skipped: {skipped}")
    print(f"{sum(len(m) for m in groups.values())} entries in {len(groups)} non-redundant groups -> {args.out}")


if __name__ == '__main__':
    main()
