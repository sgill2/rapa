# Neutron benchmark results

## Robustness, waters, refinement and calibration, with a tune/holdout split (2026-12-09)

The set is now split by protein into a **tune** half (54 entries) and a **holdout** half (48). Changes below were
chosen on the tune half only; the holdout half is reported at the end. (The earlier metal-His and like-like penalty
decisions were made on the whole set, so the holdout is clean only for this round's changes.) Baseline `v2-robust` =
code after the robustness fixes; final `v2-final` = all changes (9ec84bb), confidence recalibrated afterwards.

1. **Incomplete residues and other crashes** (9da14a9). All 102 structures now run (84 before): residues missing
   atoms RAPA needs are left as they are and reported; backbone N-H only across real peptide bonds; ASP/GLU pairs
   across chains (a real bug: the 1xl2 dyad was scoring chain A's Asp25 for chain B's states); orphaned pair members.
   Adds 83 His to the tune half and 40 to the holdout; accuracy on them is similar.
2. **Water capacity** (2 donations / 2 acceptances per water): tune Asn/Gln 84.4% → 84.8% decided, otherwise
   unchanged. Kept as the physically sounder model.
3. **Waters score His only** (a6afdba), chosen over waters for all residues and half-weight waters (tune, `--waters`):

   | waters | Asn/Gln (all / decided) | His orient. | His both | ECE |
   |---|---|---|---|---|
   | all residues | 81.5% / 84.8% | 70.5% | 41.2% | 0.159 |
   | **His only** | 82.1% / 89.3% | 70.7% | 41.2% | 0.125 |
   | half weight | 81.6% / 85.0% | 68.5% | 38.4% | 0.140 |

4. **Refinement pass** (re-score Asn/Gln/His once all neighbours are assigned; 3 passes, margin 1.0 kcal/mol;
   9ec84bb). Tune: 8 residues wrong → right, none right → wrong (margin 0.25 broke some). **Holdout (default): 4 fixed,
   5 broken**, so its benefit does not generalize; the effect is within noise. The main loop already defers residues
   without settled neighbours, so ordering cascades like 4Y0J are rare.
5. **Confidence temperature** fitted on the tune half (`benchmark/fit_kT.py`): 2.9 (default) / 3.2 (`--waters`) →
   kT = 3.0 kcal/mol instead of 0.593. Holdout calibration:

   | | ECE | log-loss |
   |---|---|---|
   | default, kT 0.593 → 3.0 | 0.155 → **0.048** | 1.050 → 0.449 |
   | `--waters`, kT 0.593 → 3.0 | 0.147 → **0.031** | 1.112 → 0.478 |

**Holdout, baseline vs final** (`python benchmark/compare_runs.py v2-robust v2-final --split holdout`; the ECE column
there uses the run-time kT 0.593, see 5 for the recalibrated values):

| holdout | Asn/Gln (all / decided) | His orient. | His taut. | His both |
|---|---|---|---|---|
| default, v2-robust | 77.5% / 86.0% | 58.7% | 50.8% | 36.2% |
| default, v2-final | 77.5% / 85.8% | 58.4% | 50.5% | 35.9% |
| `--waters`, v2-robust | 77.7% / 82.1% | 71.4% | 49.2% | 40.3% |
| `--waters`, v2-final | 77.5% / **85.7%** | 70.8% | 50.2% | **41.0%** |

The His-only waters change replicates on the holdout (Asn/Gln decisions with waters 82.1% → 85.7%); the refinement
pass does not; the confidence recalibration does. Joint X-ray/neutron entries were already included (77 of 102);
the redundancy filter leaves out 152 further entries of proteins already in the set, which would add His mostly in
repeated environments.

## Like-like penalty and tie-breaking (2026-12-09)

Code 6ed7862 (metal-His changes kept, flat penalty restored), with the experimental settings `gc.like_like_mode`
(what a like-like pair costs where it would not interact at its geometry) and `gc.tiebreak` set via
`run_benchmark.py --gc`. Default configuration, scrambled input unless noted.

| like-like mode / tie-break | Asn/Gln (all / decided) | His orient. | His taut. | His both | ECE |
|---|---|---|---|---|---|
| **flat / input** (current default; step2-metal-his) | 80.3% / 88.0% | 58.3% | 52.0% | 37.5% | 0.162 |
| none / input (step3-penalty) | 78.3% / 88.6% | 57.7% | 51.7% | 36.6% | 0.139 |
| distance / input | 80.3% / 88.1% | 57.5% | 51.7% | 36.8% | 0.145 |
| **angle / input** | **80.5% / 88.2%** | 58.1% | 50.9% | 36.4% | **0.137** |
| flat / contacts | 80.1% / 88.1% | 59.0% | 49.4% | 37.3% | 0.165 |
| none / contacts | 78.9% / 88.8% | 57.9% | 47.2% | 35.7% | 0.137 |
| distance / contacts | 80.1% / 88.1% | 58.5% | 48.9% | 36.6% | 0.148 |
| angle / contacts | 80.2% / 88.3% | 59.0% | 48.0% | 36.2% | 0.135 |

Checks of flat vs angle (tie-break input):

| | Asn/Gln (all / decided) | His orient. | His taut. | ECE |
|---|---|---|---|---|
| `--waters`, flat | 79.5% / 83.5% | 70.5% | 49.6% | 0.192 |
| `--waters`, angle | 79.4% / 83.5% | 71.8% | 49.5% | 0.168 |
| unscrambled input, flat | 90.9% / 88.3% | 71.1% | 51.1% | 0.154 |
| unscrambled input, angle | 91.2% / 88.6% | 71.0% | 50.0% | 0.146 |

- **Penalty.** The flat penalty carries real information (removing it costs 2 points of Asn/Gln accuracy), but only
  when the two groups' hydrogens/lone pairs face each other. Scaling it by cos θ · cos γ (`angle`) keeps the accuracy
  of `flat` and improves calibration as much as removing it, in every setting tested (ECE 0.162 → 0.137 scrambled,
  0.192 → 0.168 with waters, 0.154 → 0.146 unscrambled). Paired with `flat`, Asn/Gln change 13 wrong→right and
  10 right→wrong; His 5 and 11; His tautomer accuracy is about 1 point lower in each setting (about 5 residues,
  within noise but consistently in that direction).
- **Tie-break.** The contact score (+1/r like-like, −1/r donor-acceptor to 4.5 Å) does not help: Asn/Gln are unchanged
  or slightly worse and His tautomers 2-5 points worse with every penalty mode. Keeping the input orientation is also
  worth about 10 points of Asn/Gln accuracy when the input is right (90.9% unscrambled vs 80.3% scrambled), so for real
  inputs, where deposited orientations are mostly right, it is the better tie-break. The many remaining ties
  (about 400 Asn/Gln, 180 His) are residues for which RAPA's 3.4 Å hydrogen-bond terms have no information.

**Decision:** `angle` is now the default like-like mode (`flat`, `none` and `distance` remain available as
`gc.like_like_mode` for comparison); the contact tie-break was removed and ties keep the input orientation as before.
The current default is measured by the `angle / input` rows above. Example outputs changed: 1bcd His17 HIE → HID
(flipped) and His122 is no longer degenerate (one output model instead of two); in the 1xl2 Asp25 dyad the proton
moves from chain A to chain B (confidence 0.93 → 0.36, as the dyad is nearly symmetric) and His69 of chain B becomes
HID instead of flipped HIE.

## Metal-His and like-like penalty changes (2026-12-09)

Three changes, measured cumulatively against `full-v1` with the same set and harness (default and `--waters`;
`--clash` had no effect in full-v1). Table from `python benchmark/compare_runs.py full-v1 step1-cutoff
step2-metal-his step3-penalty`. Asn/Gln: all scored / only where RAPA decided. His columns: assigned His (metal-bound
His are scored separately). ECE: calibration error of `confidence`, lower is better.

| run (default settings) | Asn/Gln | His orient. | His taut. | His both | metal His | ECE |
|---|---|---|---|---|---|---|
| full-v1 | 80.3% / 88.1% | 57.1% | 51.1% | 36.9% | 0% (22) | 0.166 |
| 1. His-metal N cutoff +0.2 Å (3c8dc69) | 80.3% / 88.1% | 57.1% | 51.2% | 36.9% | 0% (25) | 0.166 |
| 2. metal His as HID/HIE, flipped rings detected (e8920ae, 4e81c4a) | 80.3% / 88.0% | 58.3% | 52.0% | 37.5% | **100% (45)** | 0.162 |
| 3. no flat like-like penalty (a837a09) | 78.3% / **88.6%** | 57.7% | 51.7% | 36.6% | 100% (45) | **0.139** |

| run (`--waters`) | Asn/Gln | His orient. | His taut. | His both | metal His | ECE |
|---|---|---|---|---|---|---|
| full-v1 | 79.4% / 83.5% | 70.0% | 49.9% | 40.3% | 0% (22) | 0.194 |
| 1. cutoff | 79.4% / 83.5% | 70.0% | 50.0% | 40.3% | 0% (25) | 0.194 |
| 2. metal His | 79.5% / 83.5% | 70.5% | 49.6% | 40.2% | 100% (45) | 0.192 |
| 3. penalty | 78.3% / 83.6% | **71.8%** | 50.0% | **40.9%** | 100% (45) | **0.171** |

- **1** on its own finds 3 more metal-bound His (e.g. carbonic anhydrase His94, Zn-NE2 2.42 Å) but they were still
  HIM, so nothing else moves.
- **2** is the clear win: metal-bound His went from always wrong (HIM never matches a neutral tautomer) to all 45
  right, and 20 more metal sites are found because a metal on a ring-carbon position is now read as a flipped ring.
  Assigned His improve slightly (their metal-bound neighbours now donate).
- **3** removes decisions that were driven by the flat 2.5 kcal/mol charge: 123 Asn/Gln that were decided become
  ties (95 of them had been right, 28 wrong), so overall Asn/Gln accuracy drops 2 points on scrambled input, where a
  tie is a coin flip, while accuracy where RAPA decides rises and `confidence` is better calibrated (ECE 0.162 →
  0.139). Among residues decided both before and after, 16 went wrong → right and 21 right → wrong. With waters it
  also helps His orientation (70.5% → 71.8%).
- Carbonic anhydrase 4Y0J (Gln92 and His94, the case that motivated this): wrong in full-v1; with all three changes
  both are right, from the deposited input and from the scrambled input (both flipped back; Gln92 by 7 kcal/mol).

**Decision:** changes 1 and 2 are kept; change 3 was reverted because of its mixed effect. The code on `working` is
identical to step 2 (4e81c4a), so `step2-metal-his` is the current result. Carbonic anhydrase 4Y0J is right without
change 3 as well: His94 is HID, and Gln92 keeps its orientation because His94's ND1-H donation now outweighs the flat
penalty from its Asn67 contact (GLN 4.66 vs GLNR 6.64 kcal/mol).

Open: the many new ties after 3 mean RAPA lacks information to orient those amides rather than that the old flat
charge was right; how ties are broken (now: keep the input) matters for real, unscrambled inputs. His tautomers stay
near the always-HIE baseline, and protonated Asp/Glu are still not examined unless paired.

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
