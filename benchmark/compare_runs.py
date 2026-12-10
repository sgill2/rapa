"""
Compare benchmark runs side by side (from each run's residues.csv).

    python benchmark/compare_runs.py full-v1 step1-cutoff step2-metal-his step3-penalty [--configs default,waters]

Prints a Markdown table per configuration. Metrics:
    Asn/Gln          orientation correct, all scored residues / only where RAPA decided (gap > 0)
    His orient.      ring orientation correct (assigned His; chance level 50% on scrambled input)
    His taut.        tautomer correct (assigned His)
    His both         orientation and tautomer correct
    metal His        state correct for metal-bound His (fixed by the metal rule, scored separately)
    Asp/Glu prot.    protonated Asp/Glu predicted correctly (of those protonated in the truth) / false positives
    ECE              expected calibration error of `confidence` for Asn/Gln/His (lower is better)
    entries          entries that ran
"""

import argparse
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))
BINS = [(0.0, 0.5), (0.5, 0.7), (0.7, 0.9), (0.9, 0.99), (0.99, 1.0001)]


SPLITS = {}


def split_of(pdb_id):
    if not SPLITS:
        with open(os.path.join(HERE, 'neutron_set.csv'), newline='') as f:
            SPLITS.update({r['pdb_id']: r.get('split', '') for r in csv.DictReader(f)})
    return SPLITS.get(pdb_id, '')


def load(label, split='all'):
    with open(os.path.join(HERE, 'runs', label, 'residues.csv'), newline='') as f:
        rows = [r for r in csv.DictReader(f) if split in ('all', split_of(r['pdb_id']))]
    entries_path = os.path.join(HERE, 'runs', label, 'entries.csv')
    with open(entries_path, newline='') as f:
        entries = [e for e in csv.DictReader(f) if split in ('all', split_of(e['pdb_id']))]
    return rows, entries


def frac(rows, key):
    rows = list(rows)
    if not rows:
        return '-'
    ok = sum(r[key] == 'True' for r in rows)
    return f"{100.0 * ok / len(rows):.1f}%"


def ece(rows):
    rows = [r for r in rows if r['confidence'] not in ('', None)]
    if not rows:
        return '-'
    total = 0.0
    for lo, hi in BINS:
        b = [r for r in rows if lo <= float(r['confidence']) < hi]
        if b:
            accuracy = sum(r['correct'] == 'True' for r in b) / len(b)
            confidence = sum(float(r['confidence']) for r in b) / len(b)
            total += len(b) * abs(accuracy - confidence)
    return f"{total / len(rows):.3f}"


def metrics(rows, entries, config):
    rows = [r for r in rows if r['config'] == config]
    scored = [r for r in rows if r['status'] == 'scored']
    amide = [r for r in scored if r['type'] in ('ASN', 'GLN')]
    his = [r for r in scored if r['type'] == 'HIS']
    metal_his = [r for r in rows if r['status'] == 'metal' and r['type'] == 'HIS']
    acids = [r for r in scored if r['type'] in ('ASP', 'GLU')]
    protonated = [r for r in acids if r['truth'] == 'protonated']
    false_pos = sum(r['truth'] == 'deprotonated' and r['predicted_protonated'] == 'True' for r in acids)
    ok_entries = sum(e['status'] == 'ok' for e in entries if e['config'] == config)
    return {
        'Asn/Gln': f"{frac(amide, 'correct')} / {frac([r for r in amide if r['decided'] == 'True'], 'correct')}",
        'His orient.': frac(his, 'orientation_correct'),
        'His taut.': frac(his, 'tautomer_correct'),
        'His both': frac(his, 'correct'),
        'n His (+metal)': f"{len(his)} (+{len(metal_his)})",
        'metal His': frac(metal_his, 'tautomer_correct') if metal_his and metal_his[0].get('tautomer_correct') else
                     ('0.0%' if metal_his else '-'),
        'Asp/Glu prot.': f"{sum(r['predicted_protonated'] == 'True' for r in protonated)}/{len(protonated)} (FP {false_pos})",
        'ECE': ece([r for r in scored if r['type'] in ('ASN', 'GLN', 'HIS')]),
        'entries': str(ok_entries),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('labels', nargs='+')
    parser.add_argument('--configs', default='default,waters')
    parser.add_argument('--split', default='tune', choices=['all', 'tune', 'holdout'],
                        help='which half of the set to report (default: tune; holdout only for final checks)')
    args = parser.parse_args()
    runs = {label: load(label, args.split) for label in args.labels}
    print(f"split: {args.split}")
    for config in args.configs.split(','):
        table = {label: metrics(rows, entries, config) for label, (rows, entries) in runs.items()}
        columns = list(next(iter(table.values())))
        print(f"\n### {config}\n")
        print('| run | ' + ' | '.join(columns) + ' |')
        print('|---|' + '---|' * len(columns))
        for label, m in table.items():
            print(f"| {label} | " + ' | '.join(m[c] for c in columns) + ' |')


if __name__ == '__main__':
    main()
