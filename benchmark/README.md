# RAPA neutron benchmark

Measures how often RAPA recovers the protonation and side-chain orientation states that neutron diffraction
**observes** in deposited PDB structures.

## Why neutron structures
Neutron scattering from hydrogen/deuterium is comparable to that of heavy atoms, so neutron (and joint X-ray/neutron)
models place H/D atoms from density rather than by convention. From the deposited H/D atoms:

| Residue | Ground truth |
|---|---|
| His | tautomer: H/D on ND1 → HID, on NE2 → HIE, on both → HIP |
| Asn/Gln | amide orientation: the N is the atom carrying H/D (normally the deposited ND2/NE2) |
| Asp/Glu | protonated (ASH/GLH) if a carboxylate O carries H/D |

A polar atom carries H/D when the H/D atoms within 1.3 Å have a summed occupancy ≥ 0.25 (exchangeable sites are often
partly deuterated, with the H remainder not modelled). Residues are **not scored** when there is no decisive H/D
(e.g. neither ring N of a His carries any), when the side chain has alternate conformations, or when RAPA treats the
residue as metal-bound. Skip counts per entry are in `entries.csv`.

## Removing the tie bias
The deposited orientation is the answer, and RAPA keeps the input orientation when it cannot decide, so ties would
always count as correct. The benchmark therefore **flips half of the scored Asn/Gln/His side chains in the input**
(seeded per entry, so runs are reproducible): a residue RAPA cannot decide is right about half the time.
`--no_scramble` turns this off for checks.

## The set
`neutron_set.csv` (committed) is built by `build_set.py` from all PDB entries with neutron diffraction: protein only,
resolution ≤ 2.5 Å, one entry per protein (grouped by UniProt accessions, or by sequence; best resolution kept).
The first build gave 102 entries from 263 neutron structures (77 of them joint X-ray/neutron).

The set is split by protein into a **tune** half and a **holdout** half (`split` column, hash of the UniProt
accessions, so a protein is never in both). Choose settings on the tune half (`compare_runs.py` reports it by default)
and look at the holdout half (`--split holdout`) only for a final check.

## Running
```bash
pip install -e .                                    # RAPA itself (the scripts also work from the repo)
python benchmark/build_set.py                       # optional: rebuild the set (needs network)
python benchmark/run_benchmark.py                   # all entries, configurations default/waters/clash/waters+clash
python benchmark/run_benchmark.py --limit 10 --configs default --jobs 4 --label quick
```
Structures are downloaded once to `benchmark/data/`. Every entry and configuration runs in its own subprocess
(`--timeout`, default 900 s), in parallel (`--jobs`). All non-water, non-metal HETATM residues are passed to
`--ligand`. Only the lowest-energy output model is scored (`--max_outputs 1`).

Results go to `benchmark/runs/<label>/`:
- `summary.md` / `summary.json`: accuracy per residue type and configuration, accuracy where RAPA actually decided
  (energy gap > 0), His tautomer confusion matrix, baselines ("always HIE", "always deprotonated"), and calibration
  of the `confidence` column
- `residues.csv`: one row per scored residue and configuration
- `entries.csv`: status, run time, ligands and skip counts per entry and configuration

Other tools:
- `compare_runs.py RUN1 RUN2 ... [--split tune|holdout|all]`: runs side by side
- `fit_kT.py RUN [--config default]`: fit the temperature of `confidence` on the tune half, report tune and holdout
- `run_benchmark.py --gc KEY=VALUE`: override a `rapa.global_constants` setting in every run, for experiments

`data/` and `runs/` are not committed; results worth keeping are written up in `RESULTS.md`.
