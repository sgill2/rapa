"""
Fit the temperature of RAPA's `confidence` (gc.confidence_kT) on the tune half of a benchmark run, and report how
well calibrated it is on the tune and holdout halves before and after.

confidence = Boltzmann weight of the chosen state among the candidate states (rapa.summary.boltzmann_confidence).
The fit minimizes the log-loss of "the chosen state was correct" (Asn/Gln orientation; His orientation + tautomer)
over the tune half, by a grid search over kT. Only residues RAPA assigned by energy are used.

    python benchmark/fit_kT.py v2-robust [--config default]
"""

import argparse
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), 'src'))
sys.path.insert(0, HERE)

from rapa import global_constants as gc  # noqa: E402
from rapa.summary import boltzmann_confidence  # noqa: E402
import run_benchmark as rb  # noqa: E402

BINS = [(0.0, 0.5), (0.5, 0.7), (0.7, 0.9), (0.9, 0.99), (0.99, 1.0001)]


def chosen_label(row):
    name = row['output_name']
    return name + 'R' if row['flipped'] and name in ('HID', 'HIE', 'HIP', 'ASN', 'GLN') else name


def load(label, config):
    with open(os.path.join(HERE, 'neutron_set.csv'), newline='') as f:
        splits = {r['pdb_id']: r['split'] for r in csv.DictReader(f)}
    items = []
    with open(os.path.join(HERE, 'runs', label, 'raw.jsonl')) as f:
        for line in f:
            entry = json.loads(line)
            if entry['config'] != config:
                continue
            raw_rows = {tuple(item['key']): item['row'] for item in entry.get('residues', [])}
            for scored in rb.score(entry):
                if scored.get('status') != 'scored' or scored['type'] not in ('ASN', 'GLN', 'HIS'):
                    continue
                row = raw_rows[(scored['chain'], scored['resnum'], scored['icode'])]
                if row['source'] not in ('assigned', 'degenerate_branch') or not row['state_energies']:
                    continue
                items.append({'split': splits[entry['pdb_id']], 'energies': row['state_energies'],
                              'chosen': chosen_label(row), 'correct': bool(scored['correct'])})
    return items


def evaluate(items, kT):
    probs = [(boltzmann_confidence(i['energies'], i['chosen'], kT), i['correct']) for i in items]
    probs = [(p, c) for p, c in probs if p is not None]
    eps = 1e-6
    loss = -sum(math.log(max(p, eps)) if c else math.log(max(1 - p, eps)) for p, c in probs) / len(probs)
    ece = 0.0
    for lo, hi in BINS:
        b = [(p, c) for p, c in probs if lo <= p < hi]
        if b:
            ece += len(b) * abs(sum(c for _, c in b) / len(b) - sum(p for p, _ in b) / len(b))
    return loss, ece / len(probs), len(probs)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('label')
    parser.add_argument('--config', default='default')
    args = parser.parse_args()
    items = load(args.label, args.config)
    tune = [i for i in items if i['split'] == 'tune']
    holdout = [i for i in items if i['split'] == 'holdout']
    grid = [round(0.2 * 1.05 ** k, 4) for k in range(80)]  # 0.2 .. ~9.5 kcal/mol
    best = min(grid, key=lambda kT: evaluate(tune, kT)[0])
    print(f"run {args.label}, config {args.config}: {len(tune)} tune / {len(holdout)} holdout residues")
    print('| kT (kcal/mol) | tune log-loss | tune ECE | holdout log-loss | holdout ECE |')
    print('|---|---|---|---|---|')
    for name, kT in (('current', gc.confidence_kT), ('fitted on tune', best)):
        lt, et, _ = evaluate(tune, kT)
        lh, eh, _ = evaluate(holdout, kT)
        print(f"| {name}: {kT:.3f} | {lt:.3f} | {et:.3f} | {lh:.3f} | {eh:.3f} |")


if __name__ == '__main__':
    main()
