"""
Benchmark RAPA against neutron-diffraction structures (benchmark/neutron_set.csv, see build_set.py).

Ground truth comes from the hydrogen/deuterium atoms in the deposited model:
    HIS      tautomer from which ring N carries H/D: HID (ND1), HIE (NE2), HIP (both)
    ASN/GLN  amide orientation: the N is the atom carrying H/D (normally the deposited ND2/NE2)
    ASP/GLU  protonated (ASH/GLH) if a carboxylate O carries H/D
A polar atom carries H/D if the H/D atoms within 1.3 A have a summed occupancy >= 0.25 (exchange sites are often
partly deuterated, with the remaining H not modelled, or modelled as H and D at the same position). Residues without evidence (no H/D modelled where it would decide),
with alternate conformations in the side chain, or bound to a metal (RAPA fixes those) are not scored.

Scrambling: RAPA keeps the input orientation when it cannot decide, and the deposited orientation is the answer,
so ties would always count as correct. Before running, half of the scored Asn/Gln/His side chains (chosen with a
fixed seed per entry) are flipped 180 degrees in the input; RAPA has to flip them back.

Each entry runs in its own subprocess with a timeout, in parallel, for each configuration:
    default, waters (--waters), clash (--clash), waters+clash
All non-water, non-metal HETATM residues are passed as --ligand.

    python benchmark/run_benchmark.py                     # all entries, all configurations
    python benchmark/run_benchmark.py --limit 10 --configs default --jobs 4
    python benchmark/run_benchmark.py --ids 1L2K,4Y0J --label quick

Writes benchmark/runs/<label>/: residues.csv (one row per scored residue and configuration), entries.csv (status
and timing per entry and configuration), summary.md and summary.json. Downloads go to benchmark/data/ (cached).
"""

import argparse
import concurrent.futures
import csv
import datetime
import gzip
import json
import os
import random
import shutil
import subprocess
import sys
import tempfile
import time
import traceback
import urllib.request

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, 'src'))

import numpy as np  # noqa: E402

CONFIGS = {
    'default': {},
    'waters': {'waters': True},
    'clash': {'clash': True},
    'waters+clash': {'waters': True, 'clash': True},
}
HD_BOND = 1.3          # Angstrom: H/D within this distance of a heavy atom are bonded to it
HD_OCCUPANCY = 0.25    # summed H/D occupancy needed to call a polar atom protonated. Exchangeable sites are often
                       # partly deuterated with the H remainder not modelled, so this is below 0.5
FLIP_PAIRS = {'ASN': [('OD1', 'ND2')], 'GLN': [('OE1', 'NE2')], 'HIS': [('ND1', 'CD2'), ('CE1', 'NE2')]}
SIDE_CHAIN = {'ASN': ('CG', 'OD1', 'ND2'), 'GLN': ('CD', 'OE1', 'NE2'),
              'HIS': ('CG', 'ND1', 'CD2', 'CE1', 'NE2'), 'ASP': ('CG', 'OD1', 'OD2'), 'GLU': ('CD', 'OE1', 'OE2')}
POLAR = {'ASN': ('OD1', 'ND2'), 'GLN': ('OE1', 'NE2'), 'HIS': ('ND1', 'NE2'),
         'ASP': ('OD1', 'OD2'), 'GLU': ('OE1', 'OE2')}
CONFIDENCE_BINS = [(0.0, 0.5), (0.5, 0.7), (0.7, 0.9), (0.9, 0.99), (0.99, 1.0001)]


# ---------------------------------------------------------------------------------------------------------------
# data

def download(pdb_id, data_dir):
    path = os.path.join(data_dir, f"{pdb_id.upper()}.cif")
    if not os.path.exists(path):
        os.makedirs(data_dir, exist_ok=True)
        url = f"https://files.rcsb.org/download/{pdb_id.upper()}.cif.gz"
        with urllib.request.urlopen(url, timeout=120) as response, open(path + '.part', 'wb') as out:
            out.write(gzip.decompress(response.read()))
        os.replace(path + '.part', path)
    return path


def _is_hd(atom):
    return (atom.element or '').strip().upper() in ('H', 'D')


def _hd_occupancy(heavy, hd_atoms):
    return sum(a.get_occupancy() or 0.0 for a in hd_atoms if (a - heavy) < HD_BOND)


def _first_model(structure):
    return next(iter(structure))


def extract_truth(structure):
    """{(chain, resnum, icode): truth dict} for the residues with decisive H/D evidence, plus skip counts."""
    truth, skipped = {}, {}

    def skip(reason):
        skipped[reason] = skipped.get(reason, 0) + 1

    for residue in _first_model(structure).get_residues():
        name = residue.get_resname().strip()
        if residue.id[0] != ' ' or name not in SIDE_CHAIN:
            continue
        atoms = {a.get_id(): a for a in residue}
        if any(n not in atoms for n in SIDE_CHAIN[name]):
            skip('missing side-chain atoms')
            continue
        if any(atoms[n].is_disordered() for n in SIDE_CHAIN[name]):
            skip('alternate conformations')
            continue
        hd = [a for a in residue.get_unpacked_list() if _is_hd(a)]
        occ = {n: _hd_occupancy(atoms[n], hd) for n in POLAR[name]}
        on = {n for n, o in occ.items() if o >= HD_OCCUPANCY}
        key = (residue.get_parent().id, residue.id[1], residue.id[2].strip())
        if name in ('ASN', 'GLN'):
            o_name, n_name = FLIP_PAIRS[name][0]
            if on == {n_name}:
                truth[key] = {'type': name, 'truth_flipped': False}
            elif on == {o_name}:
                truth[key] = {'type': name, 'truth_flipped': True}   # deposited model has O and N swapped
            else:
                skip(f'{name}: no decisive H/D')
        elif name == 'HIS':
            ring_n = on
            if not ring_n:
                skip('HIS: no H/D on either ring N')
            else:
                state = 'HIP' if ring_n == {'ND1', 'NE2'} else ('HID' if ring_n == {'ND1'} else 'HIE')
                truth[key] = {'type': name, 'truth_state': state, 'truth_flipped': False}
        else:
            truth[key] = {'type': name, 'truth_protonated': bool(on)}
    return truth, skipped


def _kept_residues(model):
    """Residues as RAPA's input preparation keeps them: of alternate residues at one position (e.g. Cys/CSO, which
    Biopython stores either as a DisorderedResidue or, with different record types, as two residues), the one with the
    highest mean heavy-atom occupancy (ties: the first)."""
    def mean_occupancy(residue):
        atoms = [a for a in residue.get_unpacked_list() if not _is_hd(a)] or residue.get_unpacked_list()
        return round(float(np.mean([a.get_occupancy() or 0.0 for a in atoms])), 3)
    for chain in model:
        positions = {}
        for residue in chain:
            options = residue.disordered_get_list() if residue.is_disordered() == 2 else [residue]
            positions.setdefault((residue.id[1], residue.id[2]), []).extend(options)
        for options in positions.values():
            yield max(options, key=lambda r: (mean_occupancy(r), -options.index(r)))


def auto_ligands(structure):
    from rapa import global_constants as gc
    from rapa import state_assignment as sa
    names = set()
    for residue in _kept_residues(_first_model(structure)):
        name = residue.get_resname().strip()
        if residue.id[0] != ' ' and name not in gc.water_resnames and sa.metal_params(name) is None:
            names.add(name)
    return sorted(names)


def write_scrambled_input(structure, truth, pdb_id, path, fraction=0.5):
    """Flip a fraction of the scored Asn/Gln/His side chains (seeded by the entry ID). Returns the flipped keys."""
    from Bio.PDB import PDBIO
    rng = random.Random(f"rapa-benchmark-{pdb_id.upper()}")
    flipped = set()
    if fraction <= 0:
        rng = None
    for residue in _first_model(structure).get_residues():
        key = (residue.get_parent().id, residue.id[1], residue.id[2].strip())
        name = residue.get_resname().strip()
        if rng is not None and key in truth and name in FLIP_PAIRS and rng.random() < fraction:
            for a, b in FLIP_PAIRS[name]:
                ca, cb = residue[a].get_coord().copy(), residue[b].get_coord().copy()
                residue[a].set_coord(cb)
                residue[b].set_coord(ca)
            flipped.add(key)
    io = PDBIO()
    io.set_structure(structure)
    io.save(path)
    return flipped


# ---------------------------------------------------------------------------------------------------------------
# one entry, one configuration (runs in a subprocess)

def worker(job):
    """Prepare and run RAPA for one entry and configuration; returns a JSON-serializable result."""
    import warnings
    warnings.simplefilter('ignore')
    from Bio.PDB import MMCIFParser
    import rapa

    from rapa import global_constants as gc
    for key, value in job.get('gc', {}).items():  # internal settings under test (--gc)
        if not hasattr(gc, key):
            raise ValueError(f"unknown global_constants setting: {key}")
        setattr(gc, key, type(getattr(gc, key))(value))
    result = {'pdb_id': job['pdb_id'], 'config': job['config'], 'status': 'ok'}
    start = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        try:
            structure = MMCIFParser(QUIET=True).get_structure(job['pdb_id'], job['cif'])
            truth, skipped = extract_truth(structure)
            result['skipped'] = skipped
            if not truth:
                result['status'] = 'no scorable residues'
                return result
            if any(len(c.id) > 1 for c in _first_model(structure)):
                result['status'] = 'multi-character chain IDs'
                return result
            pdb = os.path.join(tmp, f"{job['pdb_id']}.pdb")
            scrambled = write_scrambled_input(structure, truth, job['pdb_id'], pdb, job.get('scramble', 0.5))
            ligands = auto_ligands(structure)
            run = rapa.run(pdb, ligands=ligands, max_outputs=job['max_outputs'],
                           output_dir=os.path.join(tmp, 'out'), **CONFIGS[job['config']])
            rows = {(r['chain'], r['resnum'], r['icode']): r for r in run.residues_in(run.output_files[0])}
            result.update(ligands=ligands, n_outputs=len(run.output_files),
                          residues=[dict(truth=t, key=list(k), scrambled=k in scrambled, row=rows.get(k))
                                    for k, t in truth.items()])
        except Exception as exc:
            result['status'] = 'error'
            result['error'] = f"{type(exc).__name__}: {exc}"
            result['traceback'] = traceback.format_exc(limit=6)
        finally:
            result['seconds'] = round(time.time() - start, 1)
    return result


def run_job(job, timeout):
    """Run worker() in a subprocess so a hang or crash cannot take the benchmark down."""
    try:
        proc = subprocess.run([sys.executable, __file__, '--worker', json.dumps(job)],
                              capture_output=True, text=True, timeout=timeout)
    except subprocess.TimeoutExpired:
        return {'pdb_id': job['pdb_id'], 'config': job['config'], 'status': 'timeout', 'seconds': timeout}
    lines = [line for line in proc.stdout.splitlines() if line.startswith('{"pdb_id"')]
    if proc.returncode != 0 or not lines:
        return {'pdb_id': job['pdb_id'], 'config': job['config'], 'status': 'crash',
                'error': (proc.stderr or proc.stdout)[-800:]}
    return json.loads(lines[-1])


# ---------------------------------------------------------------------------------------------------------------
# scoring

def score(entry):
    """Residue-level rows (dicts) for one entry result."""
    out = []
    for item in entry.get('residues', []):
        truth, row, scrambled = item['truth'], item['row'], item['scrambled']
        chain, resnum, icode = item['key']
        base = {'pdb_id': entry['pdb_id'], 'config': entry['config'], 'chain': chain, 'resnum': resnum,
                'icode': icode, 'type': truth['type'], 'scrambled': scrambled}
        if row is None:
            out.append(dict(base, status='not in RAPA output'))
            continue
        source, confidence = row['source'], row['confidence']
        base.update(source=source, confidence=confidence, gap=row['gap_to_next_best'],
                    output_name=row['output_name'], flipped=row['flipped'])
        if source == 'metal':
            # fixed by RAPA's metal rule, so not counted with the assigned residues; His is still checked
            extra = {}
            if truth['type'] == 'HIS':
                orientation_ok = row['flipped'] == scrambled
                extra = dict(truth=truth['truth_state'], orientation_correct=orientation_ok,
                             tautomer_correct=row['output_name'] == truth['truth_state'],
                             correct=orientation_ok and row['output_name'] == truth['truth_state'])
            out.append(dict(base, status='metal', **extra))
            continue
        decided = source in ('assigned', 'degenerate_branch') and (row['gap_to_next_best'] or 0) != 0
        base['decided'] = decided
        if truth['type'] in ('ASN', 'GLN'):
            expected_flip = scrambled != truth['truth_flipped']
            base.update(status='scored', truth=('flipped' if truth['truth_flipped'] else 'as deposited'),
                        correct=row['flipped'] == expected_flip)
        elif truth['type'] == 'HIS':
            orientation_ok = row['flipped'] == scrambled
            base.update(status='scored', truth=truth['truth_state'], orientation_correct=orientation_ok,
                        tautomer_correct=row['output_name'] == truth['truth_state'],
                        correct=orientation_ok and row['output_name'] == truth['truth_state'])
        else:
            predicted = row['output_name'] in ('ASH', 'GLH')
            base.update(status='scored', truth='protonated' if truth['truth_protonated'] else 'deprotonated',
                        predicted_protonated=predicted, correct=predicted == truth['truth_protonated'])
        out.append(base)
    return out


def pct(numerator, denominator):
    return f"{100.0 * numerator / denominator:.1f}% ({numerator}/{denominator})" if denominator else '-'


def summarize(rows, entries, configs):
    summary = {'configs': {}}
    lines = []
    for config in configs:
        scored = [r for r in rows if r['config'] == config and r.get('status') == 'scored']
        ents = [e for e in entries if e['config'] == config]
        c = {'entries_ok': sum(e['status'] == 'ok' for e in ents), 'entries_total': len(ents),
             'entry_status': {}}
        for e in ents:
            c['entry_status'][e['status']] = c['entry_status'].get(e['status'], 0) + 1
        lines += [f"## {config}", '',
                  f"Entries run: {c['entries_ok']}/{c['entries_total']} "
                  f"({', '.join(f'{k}: {v}' for k, v in sorted(c['entry_status'].items()))}); "
                  f"median time {np.median([e.get('seconds', 0) for e in ents if e['status'] == 'ok'] or [0]):.0f} s", '',
                  '| Residues | Scored | Correct | Correct where RAPA decided (gap > 0) | Undecided (tie/default) |',
                  '|---|---|---|---|---|']
        for label, types in (('Asn/Gln orientation', ('ASN', 'GLN')), ('His orientation + tautomer', ('HIS',)),
                             ('Asp/Glu protonation', ('ASP', 'GLU'))):
            sel = [r for r in scored if r['type'] in types]
            dec = [r for r in sel if r['decided']]
            n_ok = sum(r['correct'] for r in sel)
            d_ok = sum(r['correct'] for r in dec)
            lines.append(f"| {label} | {len(sel)} | {pct(n_ok, len(sel))} | {pct(d_ok, len(dec))} | {len(sel) - len(dec)} |")
            c[label] = {'scored': len(sel), 'correct': n_ok, 'decided': len(dec), 'decided_correct': d_ok}
        his = [r for r in scored if r['type'] == 'HIS']
        if his:
            lines += ['', 'His details: ' + ', '.join([
                f"ring orientation {pct(sum(r['orientation_correct'] for r in his), len(his))}",
                f"tautomer {pct(sum(r['tautomer_correct'] for r in his), len(his))}",
                "baseline 'always HIE' " + pct(sum(r['truth'] == 'HIE' for r in his), len(his)),
                'truth ' + ', '.join(f"{s}: {sum(r['truth'] == s for r in his)}" for s in ('HID', 'HIE', 'HIP'))])]
            confusion = {}
            for r in his:
                confusion[(r['truth'], r['output_name'])] = confusion.get((r['truth'], r['output_name']), 0) + 1
            lines += ['', '| His truth \\ RAPA | HID | HIE | HIP |', '|---|---|---|---|']
            for t in ('HID', 'HIE', 'HIP'):
                lines.append(f"| {t} | " + ' | '.join(str(confusion.get((t, p), 0)) for p in ('HID', 'HIE', 'HIP')) + ' |')
        metal_his = [r for r in rows if r['config'] == config and r.get('status') == 'metal' and r['type'] == 'HIS']
        if metal_his:
            predicted = ', '.join(f"{n}: {sum(r['output_name'] == n for r in metal_his)}" for n in ('HID', 'HIE', 'HIM'))
            actual = ', '.join(f"{n}: {sum(r['truth'] == n for r in metal_his)}" for n in ('HID', 'HIE', 'HIP'))
            n_ok = sum(r['tautomer_correct'] for r in metal_his)
            lines += ['', f"Metal-bound His (fixed by the metal rule, not in the table above): {len(metal_his)}; "
                          f"state correct {pct(n_ok, len(metal_his))} (RAPA: {predicted}; truth: {actual})"]
            c['metal-bound His'] = {'n': len(metal_his), 'correct': n_ok}
        acids = [r for r in scored if r['type'] in ('ASP', 'GLU')]
        if acids:
            tp = sum(r['predicted_protonated'] and r['truth'] == 'protonated' for r in acids)
            fp = sum(r['predicted_protonated'] and r['truth'] == 'deprotonated' for r in acids)
            fn = sum(not r['predicted_protonated'] and r['truth'] == 'protonated' for r in acids)
            lines += ['', f"Asp/Glu: {sum(r['truth'] == 'protonated' for r in acids)} protonated in the truth; "
                          f"RAPA protonated {tp + fp} (correct {tp}, wrong {fp}), missed {fn}. "
                          f"Baseline 'always deprotonated' {pct(sum(r['truth'] == 'deprotonated' for r in acids), len(acids))}"]
        calib = [r for r in scored if r['type'] in ('ASN', 'GLN', 'HIS') and r['confidence'] is not None]
        if calib:
            lines += ['', 'Confidence calibration (Asn/Gln/His):', '',
                      '| Confidence | Residues | Correct |', '|---|---|---|']
            c['calibration'] = []
            for lo, hi in CONFIDENCE_BINS:
                b = [r for r in calib if lo <= r['confidence'] < hi]
                lines.append(f"| {lo:.2f}-{min(hi, 1.0):.2f} | {len(b)} | {pct(sum(r['correct'] for r in b), len(b))} |")
                c['calibration'].append({'bin': [lo, min(hi, 1.0)], 'n': len(b), 'correct': sum(r['correct'] for r in b)})
        lines.append('')
        summary['configs'][config] = c
    return summary, lines


# ---------------------------------------------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--set', default=os.path.join(HERE, 'neutron_set.csv'))
    parser.add_argument('--ids', default='', help='comma-separated PDB IDs (default: the whole set)')
    parser.add_argument('--limit', type=int, default=0, help='only the first N entries of the set')
    parser.add_argument('--split', default='all', choices=['all', 'tune', 'holdout'],
                        help='run only one half of the set (default: all; results are split in compare_runs.py)')
    parser.add_argument('--configs', default=','.join(CONFIGS), help=f"comma-separated, from {', '.join(CONFIGS)}")
    parser.add_argument('--jobs', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    parser.add_argument('--timeout', type=int, default=900, help='seconds per entry and configuration')
    parser.add_argument('--max_outputs', type=int, default=1,
                        help='RAPA --max_outputs (default 1: only the lowest-energy model is scored)')
    parser.add_argument('--gc', action='append', default=[], metavar='KEY=VALUE',
                        help='override a rapa.global_constants setting in every run, e.g. --gc like_like_mode=flat')
    parser.add_argument('--no_scramble', action='store_true',
                        help='keep the deposited orientations in the input (ties then count as correct; for checks)')
    parser.add_argument('--label', default=datetime.datetime.now().strftime('%Y%m%d-%H%M'))
    parser.add_argument('--data_dir', default=os.path.join(HERE, 'data'))
    parser.add_argument('--worker', help=argparse.SUPPRESS)
    args = parser.parse_args()

    if args.worker:
        print(json.dumps(worker(json.loads(args.worker))))
        return

    with open(args.set) as f:
        set_rows = list(csv.DictReader(f))
    splits = {row['pdb_id']: row.get('split', '') for row in set_rows}
    ids = [row['pdb_id'] for row in set_rows if args.split in ('all', row.get('split'))]
    if args.ids:
        ids = [i.strip().upper() for i in args.ids.split(',') if i.strip()]
    if args.limit:
        ids = ids[:args.limit]
    configs = [c.strip() for c in args.configs.split(',') if c.strip()]
    unknown = set(configs) - set(CONFIGS)
    if unknown:
        parser.error(f"unknown configuration(s): {', '.join(sorted(unknown))}")

    print(f"Downloading {len(ids)} entries to {args.data_dir} ...")
    cifs = {}
    for pdb_id in ids:
        try:
            cifs[pdb_id] = download(pdb_id, args.data_dir)
        except Exception as exc:
            print(f"  {pdb_id}: download failed ({exc})")

    jobs = [{'pdb_id': p, 'cif': cifs[p], 'config': c, 'max_outputs': args.max_outputs,
             'scramble': 0.0 if args.no_scramble else 0.5,
             'gc': dict(item.split('=', 1) for item in args.gc)} for p in cifs for c in configs]
    print(f"Running {len(jobs)} jobs ({len(cifs)} entries x {len(configs)} configurations) on {args.jobs} workers")
    entries = []
    start = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(run_job, job, args.timeout) for job in jobs]
        for i, future in enumerate(concurrent.futures.as_completed(futures), 1):
            entry = future.result()
            entries.append(entry)
            print(f"  [{i}/{len(jobs)}] {entry['pdb_id']} {entry['config']}: {entry['status']}"
                  f"{' - ' + entry.get('error', '').splitlines()[0][:120] if entry.get('error') else ''}"
                  f" ({entry.get('seconds', '?')} s)", flush=True)

    rows = [dict(r, split=splits.get(r['pdb_id'], '')) for e in entries for r in score(e)]
    out_dir = os.path.join(HERE, 'runs', args.label)
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, 'raw.jsonl'), 'w') as f:  # everything the workers returned, for re-scoring
        for e in entries:
            f.write(json.dumps(e) + '\n')
    fields = ['pdb_id', 'split', 'config', 'chain', 'resnum', 'icode', 'type', 'status', 'truth', 'scrambled', 'output_name',
              'flipped', 'source', 'gap', 'confidence', 'decided', 'correct', 'orientation_correct',
              'tautomer_correct', 'predicted_protonated']
    with open(os.path.join(out_dir, 'residues.csv'), 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=fields, extrasaction='ignore')
        writer.writeheader()
        writer.writerows(sorted(rows, key=lambda r: (r['config'], r['pdb_id'], r['chain'], r['resnum'])))
    with open(os.path.join(out_dir, 'entries.csv'), 'w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=['pdb_id', 'config', 'status', 'seconds', 'n_outputs', 'ligands',
                                               'skipped', 'error'], extrasaction='ignore')
        writer.writeheader()
        for e in sorted(entries, key=lambda e: (e['config'], e['pdb_id'])):
            writer.writerow(dict(e, ligands=' '.join(e.get('ligands', [])), skipped=json.dumps(e.get('skipped', {})),
                                 error=(e.get('error') or '').splitlines()[0][:300] if e.get('error') else ''))
    summary, lines = summarize(rows, entries, configs)
    header = [f"# RAPA neutron benchmark: {args.label}", '',
              f"{len(cifs)} entries from {os.path.relpath(args.set, REPO)}, configurations: {', '.join(configs)}, "
              f"max_outputs={args.max_outputs}, wall time {time.time() - start:.0f} s."
              + (f" Settings: {', '.join(args.gc)}." if args.gc else ''),
              ('Input NOT scrambled (--no_scramble): ties keep the deposited, correct orientation.' if args.no_scramble
               else 'Half of the scored Asn/Gln/His side chains were flipped in the input (seeded per entry), so a '
                    'residue RAPA cannot decide is right about half the time.'), '']
    with open(os.path.join(out_dir, 'summary.md'), 'w') as f:
        f.write('\n'.join(header + lines))
    with open(os.path.join(out_dir, 'summary.json'), 'w') as f:
        json.dump(dict(summary, label=args.label, entries=len(cifs), max_outputs=args.max_outputs), f, indent=2)
    shutil.rmtree(os.path.join(out_dir, 'tmp'), ignore_errors=True)
    print('\n'.join(header + lines))
    print(f"Results in {out_dir}")


if __name__ == '__main__':
    main()
