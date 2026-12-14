# 1. Overview
RAPA (Rotamer And Protonation Assignment) is a command line tool that aids in protein preparation by assigning various protonation and rotamer states of unassigned amino-acids of the given structure and outputs all the models that are energetically accessible. Details of the algorithm can be found in the following manuscript:\
[DOI: 10.1021/acs.jcim.5c00859](https://pubs.acs.org/doi/full/10.1021/acs.jcim.5c00859)

Copyright (c) 2025 Ventus Therapeutics U.S., Inc.

# 2. Algorithm
The code follows the following flowchart (fig1 in the [paper](https://pubs.acs.org/doi/full/10.1021/acs.jcim.5c00859)):
![Flowchart](flowchart.jpeg)

# 3. Getting started

Minimum of Python 3.10 is required.

## Installation
1. Download or git clone using: https://github.com/Ventus-Therapeutics/rapa.git
2. From the rapa folder, install RAPA and its dependencies (Biopython, NumPy):
   ```bash
   $pip install .            # or "pip install -e ." to edit the code in place
   ```
   This provides the `rapa` command and the `rapa` Python package.

   Without installing: install the dependencies (``` pip install -r requirement.txt ``` or ``` conda install --yes --file requirement.txt ```) and run `python -m rapa ...` with the `src` folder on `PYTHONPATH`:
   ```bash
   $PYTHONPATH=<path to rapa folder>/src python -m rapa -pID input.pdb
   ```

**Upgrading from 1.1:** the command is now `rapa` (or `python -m rapa`) instead of `<path to rapa folder>/src/rapa.py`; the options are unchanged.


## Usage
### Preparing Files for RAPA
#### Input requirements
1. **No gaps** – Protein structure must be contiguous. There must be no missing residues or missing atoms (gap filling is not supported by this repository).
2. **No steric clashes** – The structure must not contain steric clashes.

#### Handled automatically
- **File format:** PDB or mmCIF (`.cif`/`.mmcif`). mmCIF is converted to PDB format internally, so chain IDs must be a single character and the structure must have at most 99,999 atoms.
- **Hydrogens:** hydrogen and deuterium atoms in the input are removed (RAPA places its own); `--ligand` residues keep theirs, as they are used to type the ligand.
- **Alternate conformations:** for each residue with alternate locations, the conformer with the highest mean occupancy is kept (ties: the first listed, usually A) and written as a plain atom; the others are dropped. This includes residues whose conformers are different amino acids.
- **Residue names:** standard PDB names (HIS, ASP, CYS, ...) and AMBER names (HID/HIE/HIP, ASH/GLH, CYX/CYM, LYN, ...) are read as they are, and CHARMM names HSD/HSE/HSP/LSN are mapped to HID/HIE/HIP/LYN. Protein residues RAPA does not recognize (e.g. MSE) are listed with a warning in the `.info` file: they are kept in the output but not used as hydrogen-bond partners.

All of this happens on a copy in the output folder; the input file is never modified. What was done is listed under "Input preparation" in the `.info` file.

---
### Running RAPA  

#### Basic Usage  
RAPA is executed with a PDB or mmCIF file as input. For instance, to run RAPA on the PDB file `1xl2_noH.pdb` (**no gaps, no steric clashes**) in the examples folder:
``` bash
$cd <path to rapa folder>/examples/
$rapa -pID [input_pdb_name.pdb] -o [out_name]   
$rapa -pID 1xl2_noH.pdb -o 1xl2_out  
```
##### Notes
1. The provided PDBs in the example folder have **no gaps and no steric clashes**, hence meeting the conditions to run RAPA on them.

#### Command-Line Arguments  

##### `-pID` or `--protein_id` (Required)  
- **Type:** String  
- **Description:** Specifies the input PDB or mmCIF file. It can include a directory (e.g. `examples/1bcd_noH.pdb`) and the `.pdb`/`.cif` extension can be omitted. The input folder is never modified.
- **Example:**  
  ```bash 
  $cd <path to rapa folder>/examples/
  $rapa -p 1bcd_noH
  or
  $rapa -p 1bcd_noH.pdb
  ```

##### `-o` or `--out_name` (Optional)  
- **Type:** String  
- **Default:** `[pID]`  
- **Description:** Defines the prefix for the output PDB files and folders. If not provided, it will use pID of the input PDB. The output PDBs will be {prefix}_#.pdb in {prefix}_output folder
- **Example:**  
  ```bash  
  $cd <path to rapa folder>/examples/
  $rapa -pID 1bcd_noH.pdb -o test 
  ```  
  This will generate output files in the folder `test_outputs`: `test_0.pdb`, `test_1.pdb`, etc.  
  If omitted: 
  ```bash  
  $rapa -pID 1bcd_noH.pdb'  
  ```
  This will generate output files in the folder `1bcd_noH_outputs`: `1bcd_noH_0.pdb`, `1bcd_noH_1.pdb`, etc
  

##### `--ligand` (Optional)
- **Type:** String (comma-separated residue names)
- **Description:** Includes the named HETATM residues (ligands) as fixed hydrogen-bond partners when RAPA scores states. Ligand atoms are typed from their element and the hydrogens in the input PDB: O bonded to H is donor/acceptor, O without H is an acceptor, N bonded to H is a donor, N without H is an acceptor. Ligand hydrogens in the input are kept (in the output too). Ligand lone pairs are assumed to point straight at their partner (best-case geometry). **Provide the ligand with explicit hydrogens:** without them donors cannot be identified, so only the ligand's O atoms are used (as acceptors) and a warning is written to the `.info` file.
- **Example:**
  ```bash
  $rapa -pID 1xl2_noH.pdb --ligand 189
  ```

##### `--fix` (Optional)
- **Type:** String, `CHAIN:RESNUM:STATE` (comma-separated or repeated)
- **Description:** Pins residues to a state instead of letting RAPA assign them; RAPA then assigns everything else around them. States: `HID`, `HIE`, `HIP`, `ASN`, `GLN`, `ASP`, `GLU`, plus `HIDR`, `HIER`, `HIPR`, `ASNR`, `GLNR` for a side chain flipped 180° relative to the input. ASH/GLH cannot be pinned. When one ASP/GLU of an interacting pair is pinned, its partner is kept deprotonated too.
- **Example:**
  ```bash
  $rapa -pID 1bcd_noH.pdb --fix A:64:HIP,A:67:ASNR
  ```

##### `--around` (Optional, requires `--ligand`)
- **Type:** Float (Å)
- **Description:** Only assigns HIS/ASN/GLN/ASP/GLU residues with any atom within this distance of the `--ligand` residues. All other residues keep their input state (HID/HIE/HIP/ASH/GLH names are kept; an unspecified HIS becomes HIE). Much faster on large systems. Note that kept ASH/GLH residues outside the region do not contribute hydrogen-bond energy to residues inside it.
- **Example:**
  ```bash
  $rapa -pID 1xl2_noH.pdb --ligand 189 --around 8
  ```

##### `--waters` (Optional)
- **Description:** Includes crystallographic waters (residue names HOH, WAT, H2O, DOD, TIP, SOL) as hydrogen-bond partners when scoring **His** states. A water can rotate, so its hydrogens and lone pairs are not modelled: each contact is scored as if the water were turned toward that partner (hydrogen or lone pair pointing straight at it), like-like repulsion with waters is not applied, and each water donates to at most two and accepts from at most two partners (contacts beyond that, to partners farther than its two closest of that kind, do not count). Waters do not score Asn/Gln orientations: a water can satisfy either amide orientation, and in the neutron benchmark letting waters decide Asn/Gln flips made them worse, while they improve His ring orientations from 55% to 71%. Water contacts are never repulsive, so a water too close to a residue (often a misplaced or partially occupied one) cannot count against a state. Waters do **not** count toward making a His HIP: without an electrostatics or pKa term, best-case waters on both ring nitrogens would make every solvated His look protonated.
- **Notes:** Off by default. Water positions are taken as given; there is no occupancy or B-factor filter.
- **Example:**
  ```bash
  $rapa -pID 1xl2_noH.pdb --ligand 189 --waters
  ```

##### `--neutralize` (Optional)
- **Type:** Integer (optional value), target protein net charge; `--neutralize` alone means 0
- **Description:** After RAPA has assigned every residue, changes the protonation state of solvent-exposed charged residues away from the binding site until the protein's net charge equals the target. Useful for solvent simulations whose analysis is affected by neutralizing counter-ions.
  - Allowed changes: to remove positive charge, HIP → HID/HIE (the tautomer RAPA scored lower) and then Lys → LYN; to remove negative charge, HID/HIE → HIP and then Glu → GLH, then Asp → ASH (in order of side-chain pKa). Within a residue type, the most exposed residues are changed first, then those farthest from the ligands.
  - A residue is only changed if its relative solvent exposure is at least `--neutralize_exposure` (default 0.3; Shrake-Rupley SASA over heavy atoms without waters, relative to the theoretical maximum of Tien et al. 2013), it is farther than `--neutralize_distance` Å (default 10) from every `--ligand` residue (no distance limit without `--ligand`), it is not in a salt bridge (a His is also not made HIP next to another positive group), and RAPA assigned it (not `--fix`, metal-bound or incomplete).
  - The net charge counts the protein: residues (Asp, Glu, CYM −1; phosphorylated SEP/TPO/PTR −2; Lys, Arg, HIP +1) and free termini (+1 N-terminus, −1 C-terminus). Ligands and ions are listed in the `.info` file but not counted, since RAPA does not know their charges.
  - **If the target cannot be reached** with the residues that meet the criteria, RAPA stops with an error that says how many residues were needed and why the others were excluded (exit code 1; `rapa.RapaNeutralizationError` from Python). Each output model is neutralized separately; the changes are listed per model in the `.info` file and marked `neutralized` in the summary.
- **Example:**
  ```bash
  $rapa -pID 1xl2_noH.pdb --ligand 189 --neutralize            # net charge +5 -> 0: five exposed Lys -> LYN
  $rapa -pID 1xl2_noH.pdb --ligand 189 --neutralize 2 --neutralize_distance 12
  ```

##### `--clash` (Optional)
- **Description:** Adds a steric term to every candidate state: each polar hydrogen the state places (amide NH2, His NH, ASH/GLH OH) is checked against carbon and sulfur atoms of other residues, and van der Waals overlap beyond 0.4 Å (MolProbity's "bad overlap") costs 10 kcal/mol/Å² × (overlap − 0.4)². This catches flips that look good for hydrogen bonds but put an N-H into a carbon. Contacts with N/O atoms are already scored by the hydrogen-bond terms.
- **Notes:** Off by default. In well-refined structures overlaps beyond 0.4 Å are rare, so results usually do not change.
- **Example:**
  ```bash
  $rapa -pID 1bcd_noH.pdb --clash
  ```

##### `--max_outputs` (Optional)
- **Type:** Integer
- **Default:** `0` (no limit)
- **Description:** Writes at most this many output PDB files. Degenerate states are explored lowest-energy first, so the first N combinations are kept. If the cap is reached, a warning is written to the `.info` file.

##### `--output_dir` (Optional)
- **Type:** String
- **Default:** `[out_name]_outputs` in the current directory
- **Description:** Folder for all output files.

##### `--pymol` (Optional)
- **Description:** Writes `inspect.pml`, a PyMOL script that loads every output PDB and colors the investigated residues by how their state was decided: red = degenerate (differs between outputs), slate = fixed (`--fix`), grey = metal-bound (His HID/HIE/HIM, CYM, and ASP/GLU kept deprotonated), yellow = low confidence (next best state within 1 kcal/mol, or a tie), magenta = flipped, orange = protonation changed, green lines = investigated but unchanged. Residues outside the `--around` region are not highlighted. Each residue is labelled with its state(s) and energy gap (e.g. `HID +0.5 | HID flip -0.5` for a degenerate residue), each category is a named selection (`rapa_low_confidence`, ...), each non-trivial residue has a scene, and `--ligand` residues are shown in cyan. Run it with `pymol inspect.pml`.

##### Chain termini (automatic)
A free N-terminus (the first residue of a chain, unless capped, e.g. by ACE) is scored as an NH3+ donor (NH2+ for an N-terminal Pro): the group rotates freely, so when it donates to an acceptor one N-H is placed on its tetrahedral cone as close to that acceptor as possible. The C-terminal OXT is an acceptor with two in-plane lone pairs, like the backbone carbonyl O. The termini found are listed in the `.info` file. Note that the hydrogen-bond potential was fitted to neutral hydrogen bonds, so very short charged contacts (salt bridges around 2.5 Å) land on its repulsive wall.

##### Metal sites (automatic)
Residues that coordinate a metal ion are fixed instead of assigned: His → HID or HIE, with the hydrogen on the ring N that does not bind the metal (HIM, with no ring hydrogen, only when both ring N bind metals), Cys → CYM, and Asp/Glu are kept deprotonated (never ASH/GLH); an Asp/Glu whose pair partner is metal-bound is kept deprotonated too. Recognized metal residue names: ZN, MG, CA, MN, FE (FE2, FE3), CU (CU1, CU2), CO, NI, CD, NA, K. A residue counts as coordinating when its His ring N, Cys SG or carboxylate O is within a per-metal cutoff: the typical distance in protein structures plus ~0.4 Å, ~0.6 Å for His N (e.g. Zn: N 2.6, S 2.8, O 2.5 Å; Ca: O 2.8 Å; Ca, Na and K only bind O). The cutoffs are in `metal_sites` in `src/rapa/global_constants.py`. Each metal-bound residue is listed under "Metal sites" in the `.info` file.

##### Listing Available Options  
Use the `-h` flag to view all available command-line options:  
```bash  
$rapa -h  
```

### Using RAPA from Python
After installing (or with `src` on the Python path), call `rapa.run`. Its arguments mirror the command-line options; progress output is off unless `verbose=True`. Invalid input raises `rapa.RapaInputError` instead of exiting, and an internal error (a bug in RAPA) raises `rapa.RapaInternalError`; both derive from `rapa.RapaError`.
```python
import rapa

result = rapa.run('examples/1xl2_noH.pdb', ligands=['189'], around=8,
                  fix=['A:25:ASP'], max_outputs=4, output_dir='1xl2_run', pymol=True)

result.output_files          # paths of the output PDBs
result.changes               # rows for residues whose state differs from the input
result.residues              # one row per residue per output (columns as in _summary.csv)
result.residues_in(result.output_files[0])
result.degenerate_residues   # [(chain, resnum, resname), ...] that were branched on
result.outputs_truncated     # True if max_outputs stopped further branching
result.info_file, result.summary_csv, result.summary_json, result.pymol_script
```
Other arguments: `waters`, `clash`, `out_prefix`, `single_output`, `keep_asp_glu`, `log`, `debug`, `keep_hlp`, `hlp_known`, `verbose`. Several runs can be made in one Python process. Runs are not thread-safe (RAPA keeps per-run settings at module level).

---
# 4. Files and Folders Generated by RAPA  
All output files will be in the `[input_pdb_prefix or specified_output_prefix]_outputs` folder (or `--output_dir`)
The following files can be found in that folder:

### 4.1 [input_pdb_prefix or specified_output_prefix].info
Information files with:  
- **Basic information:**  
  - PDB file name, ID, number of models, and chains.  
- **Residue and atom details:**
  - All unknown residues investigated by RAPA
  - Residues with degenerate states after calculation (if any)
  - Lists ASP/GLU residues investigated by RAPA.  
  - Displays unresolved ASP/GLU residues with their residue numbers, atom IDs, and distance details.  
      - If more than 2 ASP/GLU residues are within hydrogen bonding distance, RAPA does **not** resolve them. Manual intervention is required.  
- **Run summary:**  
  - Execution time.  
  - Number of output PDB files produced.  
  - File path of generated outputs.  

- **Changes relative to the input:** every residue whose state differs from the input PDB (renamed and/or side chain flipped), with how it was decided and its energy margin. With several outputs, changes common to all outputs are listed first, then those specific to each output. Residues outside the `--around` region that were only given a default (an unspecified HIS becomes HIE) are counted in one line instead of listed; they remain in the summary files with `source = outside_region`.

### 4.1.1 [prefix]_summary.csv and [prefix]_summary.json
One row per HIS/ASN/GLN/ASP/GLU-type residue (plus any other residue RAPA changed, e.g. CYS→CYM) per output PDB, for use in scripts and spreadsheets. The JSON file has the same rows grouped by output file, plus the run settings.

| Column | Meaning |
|---|---|
| `output_file`, `chain`, `resnum`, `icode` | which output and residue |
| `input_name`, `output_name` | residue name in the input and in this output |
| `flipped` | side chain rotated 180° relative to the input |
| `changed` | name changed or side chain flipped |
| `source` | how the state was decided: `neutralized` (changed by `--neutralize`), `assigned` (lowest energy), `degenerate_branch` (one of several states within the cutoff), `no_polar_neighbors`, `no_known_neighbors`, `metal`, `fixed` (`--fix`), `outside_region` (`--around`), `pair_partner_fixed`, `default` (not investigated) |
| `energy` | H-bond energy (kcal/mol) of the chosen state |
| `gap_to_next_best` | energy of the best alternative minus the chosen one; larger = more confident, 0 = tie settled by RAPA's default rules, negative = not the lowest-energy state (degenerate branch or HIP). HIP/HIPR are not counted as alternatives because RAPA chooses HIP with its own rule (both nitrogens favorable) |
| `confidence` | Boltzmann weight of the chosen state among the candidate states, exp(−E/kT)/Σexp(−E<sub>i</sub>/kT) with kT = 3.0 kcal/mol, fitted on the neutron benchmark so that it reads as the probability that the chosen state is right (on held-out structures, residues at confidence p are right about p of the time; calibration error 0.05): 1.0 = alternatives far higher in energy, 0.5 = even tie between two states. HIP/HIPR only take part when HIP is chosen. Empty where no energies were compared |
| `state_energies` | energies of all candidate states (e.g. `HID:-2.05;HIE:3.68;...`) |

### 4.2 [input_pdb_prefix or specified_output_prefix]_#.pdb   
Final PDB files with states that RAPA picked based on the calculation.
### 4.3 [input_pdb_prefix or specified_output_prefix].log (Generated if `-l` flag is on)
Log file contains additional details of the calculation (more detailed than .info file). The messages printed out are saved here.
- looping and function call information
  -  Record when the recursive function is making a new function call
  -  Record how many iterations the loop has gone through
  -  Number of unknown states after each iteration
- Energy information
  - Details of energy during the evaluation of degenerate states

### 4.4 [input_pdb_prefix]_HLPsp2.pdb  (Generated if `--keep_hkp` flag is on)
pdb file with sp2 hydrogen and lone pair coordinates computed and added.  


---
# 5. Example Runs  
Example PDB files are available in the `examples` folder.
- `1bcd_noH.pdb`, `1xl2_noH.pdb`: proteins prepared for RAPA (reference outputs in `solutions_to_compare`).
- `1stp_btnH.pdb`: streptavidin with biotin, hydrogens added to biotin. Biotin's ureido O accepts an H-bond from Asn23, so this shows `--ligand` at work:
  ```bash
  $rapa -pID examples/1stp_btnH.pdb --ligand BTN --pymol
  ```
  With the ligand, Asn23's crystal orientation scores about 4 kcal/mol lower and its flipped orientation about 7 kcal/mol higher than without it (see `state_energies` in the summary files).

### Tests
```bash
$pip install ".[test]"
$pytest                     # about 15 seconds
```
- `tests/test_reference_outputs.py` runs the 1bcd and 1xl2 examples and checks that the output PDBs (atoms, residue names, coordinates within 0.01 Å) and every residue's state, flip, decision source and energies (within 0.02 kcal/mol) match `examples/solutions_to_compare/`.
- `tests/test_ligand_1stp.py` checks ligand typing, the Asn23 energies above, `--around`, and the change report.

Both also run without pytest, e.g. `python tests/test_reference_outputs.py`. GitHub Actions runs them on Python 3.10-3.13 for every push and pull request (`.github/workflows/tests.yml`).

If a change to RAPA's results is intended, regenerate the reference outputs and review the differences before committing:
```bash
$python tests/regenerate_reference_outputs.py
$git diff --stat examples/solutions_to_compare
```

---
# 6. Copyright and license
Code released under the [MIT License](https://github.com/Ventus-Therapeutics/rapa/blob/main/LICENSE)


MIT License
 

Copyright (c) 2025 Ventus Therapeutics U.S., Inc.

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

 

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

 

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.


# 7. Authors:
This code is developed and released by Ventus Therapeutics U.S., Inc.
In conjunction with Tom Kurtzman's group at CUNY.
