"""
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


"""
import numpy as np
from collections import namedtuple

# the variable here will be set by main then shared by every file (because python only load it once)

##### set up by parse_argument
log_file = False
debug = False
out_folder = ''
out_info_file = ''
MAX_ITER = 512 # maximum loop for recursive, just as insurance
# kcal/mol: temperature of the Boltzmann weights reported as per-residue confidence. Fitted on the tune half of the
# neutron benchmark (benchmark/fit_kT.py: 2.9 default, 3.2 with --waters); RAPA's energy gaps are about five times
# too sharp for room temperature (0.593), which made confidence over-confident (holdout ECE 0.155 -> 0.048).
confidence_kT = 3.0
ECutOff = 1.0 ##Degenerate cases # this will be set when user specified "--single_pdb_out"
max_outputs = 0 # cap on number of output PDBs (0 = no cap), set by --max_outputs
outputs_truncated = False # set to True when the --max_outputs cap stops further branching
ligand_hbond_H_dist = 1.15 # max ligand heavy atom-H distance (Angstrom) to count the H as bonded
water_OH_dist = 0.96 # O-H bond length (Angstrom) of the pseudo hydrogen used when a water donates
water_resnames = ('HOH', 'WAT', 'H2O', 'DOD', 'TIP', 'SOL') # residue names treated as water by --waters
# A water has two hydrogens and two lone pairs: it donates to at most water_max_hbonds acceptors and accepts from at
# most water_max_hbonds donors. A contact counts only if fewer than that many other settled partners of the same kind
# (known residues, backbone, ligands; not other waters) are closer to the water. None: no limit (every contact scored).
water_max_hbonds = 2
# Which residues' states waters (--waters) take part in scoring: 'his' (default) or 'all'. In the neutron benchmark
# waters improve His orientations (55% -> 71%) but make Asn/Gln decisions worse when they score them (89% -> 85% where
# decided): a rotatable water satisfies either amide orientation, so its idealized contacts decide the flip by noise.
waters_for = 'his'

# --neutralize: target protein net charge (None = off), minimum distance from the --ligand residues (A) and minimum
# relative solvent exposure of the residues whose states may be changed (see neutralize.py)
neutralize_target = None
neutralize_distance = 10.0
neutralize_exposure = 0.3

# Refinement: after all residues are assigned (one at a time, in order), re-score every Asn/Gln/His that was assigned
# by energy with all its neighbours now settled, and switch it to a better state (amide flip; His tautomer and ring
# flip) if that is lower by more than refine_margin kcal/mol. Repeated up to refine_passes times. 0 = off.
# Tune half of the neutron benchmark: margin 1.0 fixed 8 residues and broke none; a 0.25 margin broke some.
refine_passes = 3
refine_margin = 1.0

# steric clash term (--clash): polar hydrogens placed for a candidate state vs carbon/sulfur atoms of other residues
clash_check = False # set by --clash

# Like-like (donor-donor, acceptor-acceptor) pairs that are in range but would not interact at their geometry (the
# attractive curve is flat zero there). 'angle' (default): 2.5 kcal/mol * cos(theta) * cos(gamma), i.e. a full
# penalty when the hydrogens/lone pairs face each other and little when they point away. 'flat': a fixed 2.5 kcal/mol
# whatever the directions (RAPA's original rule); 'none': 0; 'distance': 2.5 at <= like_like_full_dist, fading
# linearly to 0 at hbond_d. Chosen with the neutron benchmark (benchmark/RESULTS.md): 'angle' keeps the accuracy of
# 'flat' and gives better-calibrated confidence.
like_like_mode = 'angle'
like_like_full_dist = 2.7
vdw_radii = {'H': 1.1, 'C': 1.7, 'S': 1.8} # Angstrom (Bondi; H as used by MolProbity)
clash_elements = ('C', 'S') # N/O contacts are already scored by the hydrogen-bond terms
clash_allowance = 0.4 # Angstrom of van der Waals overlap tolerated (MolProbity's "bad overlap" threshold)
clash_k = 10.0 # kcal/mol/Angstrom^2: penalty = clash_k * (overlap - clash_allowance)^2

##### global constants

xc_orig=0
yc_orig=0
zc_orig=0

#rotation for LYS and SER/THR while searching for side chain hydrogen
optRotAngle_LYS = 130
optRotAngle = 360
sp3Angle = 109.5
sp2Angle = 120.0
sp2Angle_rad = 120.0/180.0*np.pi
rad_to_deg = 180.0/np.pi

#search radius
deltaD = 3.4 ##Acceptable distance range!
hbond_d = 3.4 # hydrogen bond range
r_power = 6 # use r^6 to mimic the repulsive wall when close
repulsive_k = 9*(2.9**6) # use coloumn potential the constant is being set so that the energy at 2.9 ang is 9

withinResClashDist = 0.98
btwResClashDist = 1.3



# Metal sites. Coordination cutoffs (Angstrom) per metal residue name, by coordinating atom: His ring N, Cys SG and
# Asp/Glu carboxylate O. A residue with such an atom within the cutoff is treated as metal-bound: HIS->HIM, CYS->CYM,
# ASP/GLU kept deprotonated. Cutoffs are the typical metal-ligand distance in protein structures (Harding, Acta Cryst
# D 2006) plus ~0.4 A (His N: ~0.6 A, as room-temperature and neutron structures run longer, e.g. Zn-NE2 2.42 A for
# His94 in carbonic anhydrase 4Y0J); None = that metal is not treated as binding this atom type.
# Alternative residue names map to the same entry (FE2 -> FE, CU1 -> CU, ...).
metal_sites = {
    'ZN': {'N': 2.6, 'S': 2.8, 'O': 2.5},
    'MG': {'N': 2.6, 'S': None, 'O': 2.5},
    'CA': {'N': None, 'S': None, 'O': 2.8},
    'MN': {'N': 2.8, 'S': 2.8, 'O': 2.6},
    'FE': {'N': 2.7, 'S': 2.7, 'O': 2.5},
    'CU': {'N': 2.6, 'S': 2.6, 'O': 2.4},
    'CO': {'N': 2.7, 'S': 2.7, 'O': 2.5},
    'NI': {'N': 2.7, 'S': 2.6, 'O': 2.5},
    'CD': {'N': 2.9, 'S': 2.9, 'O': 2.7},
    'NA': {'N': None, 'S': None, 'O': 2.8},
    'K':  {'N': None, 'S': None, 'O': 3.2},
}
metal_aliases = {'FE2': 'FE', 'FE3': 'FE', 'CU1': 'CU', 'CU2': 'CU', 'CO3': 'CO', 'MN3': 'MN', 'NI2': 'NI'}
metal_min_dist = 1.5 # closer than this is treated as a modelling error, not coordination

#max num of ASP/GLUS
numASPsGLUs =2

#behaviors of donor/acceptor/both/TBD
behavior = namedtuple('behavior',[ 'abbrev', 'IDval'])
donor = behavior('do', 1)
acceptor = behavior('ac', -1)
doesNothing = behavior('XX', 0)
metal = behavior('m', 3)
behavior_dict = {'do':1, 'ac': -1, 'XX': 0, 'TBD':2, 'bo':2, 'm':3}
TBD = behavior('TBD',5)
both = behavior('bo', 2)

#residue of concern/ and residue with OH groups
res_of_concern = np.array(['GLN', 'ASN', 'HIS'])
res_with_OH = np.array(['SER', 'THR', 'TYR'])
# Note:Counting Proline's N as part of backbone but while assigning behavior-call it neutral
atoms_backbone = np.array([ 'N','CA', 'C', 'O'])###O of water will also be considered if ONLY VALID AA is used


#List of valid residue names
validResnames =['ALA', 'ARG', 'ASH', 'ASN', 'ASP', 'CYM', 'CYS','CYX','GLH','GLN', 'GLU', 'GLY',
                    'HID','HIE', 'HIP','HIZ','HIM', 'HIS', 'ILE','LEU', 'LYN','LYS', 'MET', 'PHE','PRO','SER','THR','TRP',
                    'TYR','VAL', 'SEP', 'PTR', 'TPO']

# Atoms RAPA needs to place hydrogens/lone pairs and to score a residue: the backbone plus the polar side-chain atoms
# and their anchors. A residue missing any of them is left as it is (not assigned, not used as a hydrogen-bond
# partner) and reported. Nonpolar side-chain atoms that RAPA does not use are not required.
backbone_required = ('N', 'CA', 'C', 'O')
sidechain_required = {
    'ARG': ('CD', 'NE', 'CZ', 'NH1', 'NH2'), 'ASN': ('CB', 'CG', 'OD1', 'ND2'), 'ASP': ('CB', 'CG', 'OD1', 'OD2'),
    'CYS': ('CB', 'SG'), 'GLN': ('CB', 'CG', 'CD', 'OE1', 'NE2'), 'GLU': ('CB', 'CG', 'CD', 'OE1', 'OE2'),
    'HIS': ('CB', 'CG', 'ND1', 'CD2', 'CE1', 'NE2'), 'LYS': ('CD', 'CE', 'NZ'), 'SER': ('CB', 'OG'),
    'THR': ('CB', 'OG1', 'CG2'), 'TYR': ('CE1', 'CE2', 'CZ', 'OH'), 'TRP': ('CD1', 'NE1', 'CE2'),
}
sidechain_family = {'ASH': 'ASP', 'GLH': 'GLU', 'HID': 'HIS', 'HIE': 'HIS', 'HIP': 'HIS', 'HIM': 'HIS', 'HIZ': 'HIS',
                    'CYX': 'CYS', 'CYM': 'CYS', 'LYN': 'LYS'}

#type of HIS/ASN/GLN/ASH/GLH
HIStypes= ['HIP','HIE', 'HID','HIPR', 'HIER', 'HIDR']
HIStypesNoHIP= ['HIE', 'HID', 'HIER', 'HIDR']
ASNtypes = ['ASN', 'ASNR']
GLNtypes = ['GLN', 'GLNR']
ASHtypes = ['ASH_OD1A','ASH_OD2A', 'ASH_OD1B','ASH_OD2B']
GLHtypes = ['GLH_OE1A','GLH_OE2A', 'GLH_OE1B','GLH_OE2B']

##Active atom side chain
HISactiveAtoms = ['ND1', 'NE2']
GLNactiveAtoms = ['OE1','NE2']
ASNactiveAtoms = ['OD1','ND2']
ASHactiveAtoms = ['OD1','OD2']
GLHactiveAtoms = ['OE1','OE2']

#atoms above the active atoms
abvAA_HIS = ['CE1']
abvAA_ASN = ['CG']
abvAA_GLN = ['CD']
abvAA_ASH = ['CG']
abvAA_GLH = ['CD']

#side chain hydrogen atoms attached to HIP/HIE/HID/ASN/GLN/ASH/GLH
HIShAttached = ['HE2']
HIPhAttached = ['HD1','HE2']
HIEhAttached = ['HE2']
HIDhAttached = ['HD1']

ASNhAttached = ['HD21','HD22']
GLNhAttached = ['HE21','HE22']
ASHhAttached = ['HD2']
GLHhAttached = ['HE2']

##creating a dictionary for each residue of concern.
unResDict = {'HIS':[HIStypesNoHIP, HISactiveAtoms, HIShAttached, abvAA_HIS],
             'GLN':[GLNtypes, GLNactiveAtoms, GLNhAttached, abvAA_GLN],
             'ASN':[ASNtypes,ASNactiveAtoms, ASNhAttached, abvAA_ASN],
             'ASH':[ASHtypes,ASHactiveAtoms, ASHhAttached, abvAA_ASH],
             'ASP':[ASHtypes,ASHactiveAtoms, ASHhAttached, abvAA_ASH],
             'GLH':[GLHtypes,GLHactiveAtoms, GLHhAttached, abvAA_GLH],
             'GLU':[GLHtypes,GLHactiveAtoms, GLHhAttached, abvAA_GLH]
}

#Lone pair for back-bone:
LPBB = [['LP1', 'LP2']]
# lone pairs of the C-terminal OXT (placed like the backbone carbonyl O's)
LPOXT = ['LPX1', 'LPX2']
# bond length (Angstrom) of the pseudo hydrogen of a free N-terminal NH3+
nterm_NH_dist = 1.01

#heavys associated with computing side chain lone pairs location of ASP, GLU,ASN, GLN, HIE, HID, SER, THR, TYR, ASH, GLH
hvysForLPsASP = [['OD2', 'OD1','CG'], ['OD1' ,'OD2', 'CG']]
LPSCnamesASP = [['LP3', 'LP4'], ['LP5', 'LP6']]

hvysForLPsGLU = [['OE2', 'OE1','CD'], ['OE1' ,'OE2', 'CG']]
LPSCnamesGLU = [['LP3', 'LP4'], ['LP5', 'LP6']]

hvysForLPsASN = [['ND2', 'OD1','CG']]
LPSCnamesASN = [['LP3', 'LP4']]

hvysForLPsGLN = [['NE2', 'OE1','CD']]
LPSCnamesGLN = [['LP3', 'LP4']]

hvysForLPsHIE = [['CG', 'ND1','CE1']]
LPSCnamesHIE = [['LP3']]

hvysForLPsHID = [['CE1', 'NE2','CD2']]
LPSCnamesHID = [['LP3']]

hvysForLPsHIM = [['CG', 'ND1','CE1'], ['CE1', 'NE2','CD2']]
LPsCnamesHIM = [['LP3'],['LP4']]

LPSCnamesSER  = [['LP3']]
LPSCnamesTHR  = [['LP3']]
LPSCnamesTYR  = [['LP3']]

LPSCnamesASH =[['LP3','LP4'],['LP5']]

LPSCnamesGLH =[['LP3','LP4'],['LP5']]
