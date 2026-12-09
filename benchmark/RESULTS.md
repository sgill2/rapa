# Neutron benchmark results

## full-v1 (2026-12-09)

Code: `working` branch after the termini/confidence commits (7d1fd25) plus the prepare/ligand fixes committed with
the benchmark. Set: `neutron_set.csv`, 102 non-redundant neutron structures. Half of the scored Asn/Gln/His side
chains were flipped in the input, so **50% is chance level** for orientations. Only the lowest-energy model is scored.
Command: `python benchmark/run_benchmark.py --label full-v1 --timeout 1200` (84 min on 10 cores).

### Headline numbers (default settings, 84 structures that ran)

| | Scored | Correct | Correct where RAPA decided (gap > 0) | Baseline |
|---|---|---|---|---|
| Asn/Gln orientation | 1811 | **80.3%** | 88.1% (1398 decided) | 50% (chance) |
| His ring orientation | 567 | **57.1%** | 68.3% (379 decided) | 50% (chance) |
| His tautomer (HID/HIE/HIP) | 567 | **51.1%** | | 50.3% (always HIE) |
| His orientation + tautomer | 567 | **36.9%** | 46.4% | |
| Asp/Glu protonation | 2790 | 98.1% | | 98.3% (always deprotonated) |

His ground truth: 119 HID, 285 HIE, 163 HIP. Asp/Glu: 47 of 2790 protonated in the truth.

### Configurations

| | default | waters | clash | waters+clash |
|---|---|---|---|---|
| Asn/Gln orientation | 80.3% | 79.4% | 80.3% | 79.4% |
| Asn/Gln, decided only | 88.1% (1398) | 83.5% (1706) | 88.0% (1400) | 83.5% (1706) |
| His ring orientation | 57.1% | **70.0%** | 57.0% | 70.0% |
| His tautomer | 51.1% | 49.9% | 51.1% | 50.1% |
| median time per structure | 12 s | 18 s | 13 s | 19 s |

### Findings

1. **Asn/Gln orientation is RAPA's strength**: 80% overall and 88% where it decides, against 50% chance.
2. **His is close to chance.** Ring orientation 57% (68% where decided), tautomer 51%, no better than always
   predicting HIE. HIP is almost never predicted (7 of 163 true HIP). Undecided His orientations are right only 35%
   of the time (65/188), below the 50% a neutral tie-break would give on scrambled input: His ties are broken with a
   systematic bias toward flipping.
3. **Protonated Asp/Glu are essentially never found** (1 of 47). 45 of the 47 are never examined: RAPA only
   considers ASH/GLH for carboxylates with a partner carboxylate in reach (`source: default`).
4. **`--waters` helps His orientation a lot** (57% → 70%) but makes Asn/Gln decisions slightly worse (88.1% → 83.5%
   where decided, while deciding 300 more residues); overall Asn/Gln accuracy is about the same.
5. **`--clash` changes almost nothing**: as on the examples, overlaps beyond 0.4 Å are rare in refined structures.
6. **`confidence` is over-confident.** Residues at ≥ 0.99 are right 88% of the time, 0.90–0.99 only 63%, and
   0.5–0.9 about 43%, no better than chance. 107 of the 167 wrong Asn/Gln decisions had confidence ≥ 0.99. The energy
   gaps are too large for kT = 0.593 kcal/mol to be a calibrated scale (see 7).
7. **A flat 2.5 kcal/mol like-like penalty** (`hbond_energy`, repulsive branch: `derivative == 0` returns `off_set`,
   although the comment says the energy is zero) charges any donor-donor or acceptor-acceptor pair in range,
   whatever the hydrogen directions. Example: 4Y0J Gln92 NE2 sits 3.08 Å from Asn67 ND2 with the hydrogens pointing
   away from each other (neutron model), but RAPA scores +5.0 (2 × 2.5) for it and flips Gln92 with confidence 1.0.
8. **18 of 102 structures fail** (same in all configurations; `entries.csv`):
   - incomplete residues raise bare `KeyError`/`IndexError` deep inside RAPA (1WQ2, 4GPG, 4RSG, 3Q3L, 3X2P, 7XVX,
     7YL8, 3VXF, 5KWF, 4CVI, 5MOQ, 6KK8, 7AZA, 7JOR, 6PTP); RAPA requires complete residues but should say so
   - 7A0L, 8W6X: the benchmark's automatic ligand list names residues that are not in the converted input
     (benchmark harness issue)
   - 9SQT: `AttributeError` (not yet investigated)
9. `--waters` runs can be slow: a few large structures took 15-20 min (one timed out at 1200 s).

### Suggested next steps (in order of expected gain)
- Fix the flat like-like penalty (7) and re-run: likely affects Asn/Gln and His decisions and the calibration.
- Investigate the His tie-break bias and HIP rule (2).
- Consider isolated Asp/Glu for protonation, or document that only carboxylate pairs are examined (3).
- Validate input completeness up front with a clear `RapaInputError` listing the incomplete residues (8).
- Recalibrate `confidence` (fit kT, or report it per energy-gap bin) once the energies are fixed (6).
