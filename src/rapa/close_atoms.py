"""
This module contains computations related to close atoms in a given residue.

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



import os, sys
import weakref
import Bio.PDB
from Bio.PDB import calc_angle, Vector
import numpy as np
import copy
from . import setup_protein as stp
from . import rapa_residue_atom as rra
from . import global_constants as gc
from . import ligand as lig
def hbond_energy(r, theta, gamma, attractive=True,
                 D1=5.3690476811615016,D2=27.58319209788471,D3=39.701896317848934,D4=4.854675162065331e-10,D5=0.09999999999999998,
                 r1=-0.07438325810984132,r2=1.400238259764079,r3=0.4857252493470585,r4=-0.8284743134969731,
                 C1=-5.608522269624793,C2=27.0906634067007,C3=40.17918959663446,C4=4.707296378543495e-10,C5=5.355210499992828):

    # Computes the relative energy difference [kcal/mol] for a hydrogen bond
    # Data was fit to a rigid body scan of methanol (donor) and water acceptor
    # Energies calculated at the RHF/6-31G(d,p) level of theory
    # Created by Nathan S. Abraham (nabraham@ventustx.com)

    def fit_1(t, g, f1, f2, f3, f4, f5):
        return f1*np.exp(-(t**2/(2*f2**2) + g**2/(2*f3**2) + f4*t*g)) + f5

    def fit_2(t, g, f1, f2, f3, f4):
        #return (f2 + f1*np.cos(np.radians(t)))**4 + f4*(1 - f3*np.cos(np.radians(t)))*np.cos(np.radians(g))
        return (f2 + f1*np.cos(np.radians(t)))**4 + (f4 + f3*np.cos(np.radians(g)))**4

    def morse(R, t, g):
        U_inf = 5.215735911529536
        D = fit_1(t, g, D1, D2, D3, D4, D5)
        A = 1.45
        rm = fit_2(t, g, r1, r2, r3, r4)
        C = fit_1(t, g, C1, C2, C3, C4, C5)
        return D*(1 - np.exp(-A*(R - rm)))**2 + C - U_inf

    def morse_corrected(R, t, g):
        U = morse(R, t, g)
        if U < 0:
            # If the energy is less than 0 than return it
            return U
        elif morse(R, 0.0, 0.0) < 0:
            # If the idealized case @ r is less than 0, set it to zero
            stp = np.arange(2.9,4.0,0.01)
            a_u = morse(stp, theta, gamma)
            min_p = np.where(a_u == min(a_u))[0]
            if np.all(a_u >= 0.0) or stp[min_p] < R:
                return 0.0
            else:
                return U
        else:
            # Return the energy going up the repulsive wall
            return U

    # Calculating the attractive energy at these parameters
    u = morse_corrected(r, theta, gamma)

    # If gamma or theta is greater than ABS(90) set the energy to 0
    if -90.0 < gamma < 90.0 and -90.0 < theta < 90.0:
        # Returning energy for attractive forces
        if attractive:
            return u
        else:
            #### Temporary adhoc for repulsive energy
            #### This needs further tuning
            ################ This whole block is for repulsive not just line 121

            #### The version that would give you two states for Nate's system 6ES0a:#######
            # you gotta return here not line 121 
            #return (9*(2.9**6))/(r**6)
            #######################################################

            # Calculating the repulsive energy
            # Calculating the derivative of the morse potential
            step_size = 0.001
            off_set = 2.5
            derivative = (morse_corrected(r+step_size, theta, gamma) - morse_corrected(r-step_size, theta, gamma)) / (2*step_size)
            if derivative < 0.0:
                # If the morse potential is going up the repulsive wall
                steps = np.arange(2.9,4.0,0.01)
                alt_u = -1*morse(steps, theta, gamma)
                max_u = max(alt_u)
                if max_u < u:
                    # Assuring the attractive energy is never greater than the repulsive
                    #return u
                    return u+off_set
                else:
                    return max_u+off_set
            elif derivative == 0.0:
                # The attractive curve is flat zero here: the pair is in range but would not interact at this
                # geometry. How much a like-like pair costs then is gc.like_like_mode (see global_constants);
                # the default 'angle' scales the offset by how much the hydrogens/lone pairs face each other.
                if gc.like_like_mode == 'angle':
                    return off_set * float(np.cos(np.radians(theta)) * np.cos(np.radians(gamma)))
                if gc.like_like_mode == 'none':
                    return 0.0
                if gc.like_like_mode == 'distance':
                    span = gc.hbond_d - gc.like_like_full_dist
                    return off_set * float(np.clip((gc.hbond_d - r) / span, 0.0, 1.0))
                return off_set
            else:
                # Return the inverse energy for repulsive interactions
                return (-1*u)+off_set
                #return ((-1*u)+90.5)
                #return 90.5
                #return (9*(2.9**6))/(r**6)
    else:
        return 0.0


def get_close_atom_distance_info(atomCurr, close_atoms, include_self=True):

    """
        objective: To provide a list and information regarding close atoms,
                   close atom parent, close atom behavior and distance
                   from current atom
        I/P:
             atomCurr: Current Atom,
             close_atoms: the list of close atoms you want information about
             include_self: whether to include the atoms in the same residue as atomCurr
        O/P: Distance information in ascending order
    """

    distInfo = []
    if not include_self:
        target_resid = atomCurr.get_parent().id[1]

    for atomClose in close_atoms:
       aClose = rra.rapa_atom(atomClose)
       dist = atomClose-atomCurr
       resid = atomClose.get_parent().id[1]
       if not include_self and resid == target_resid:
           continue
       distInfo.append([atomClose, atomClose.get_parent().id[1],atomClose.get_parent().resname, aClose.get_behavior().abbrev, dist])

    
    #sorting the array according to distance: smallest to largest
    distInfo.sort(key = lambda i: i[-1])
   
    return distInfo

def get_all_close_atom_info_for_one_atom(target_atom, givenList, dist_cutoff=gc.deltaD, include_self=True):

    """
        I/P: 
            -aCurr: current atom
            -searchListName: search list 
            -givenList
            include_self: whether to include the atoms in the same residue as target_atom
        O/P: A close atom matrix has first row as an active atom and its related info in the columns
        All atoms within the DeltaD radius is listed in the next few rows, with the closest
        atom being on row 1. The atoms are listed in closest to farthest order.        
    """
    
    if(not givenList): 
        sys.exit("No search list provided for getting close atoms")

    ns = Bio.PDB.NeighborSearch(givenList)
    close_atoms = ns.search(target_atom.coord, dist_cutoff) ##distance cut off is defined by gc.deltaD
    
    if include_self:
        if(target_atom not in close_atoms):
            close_atoms.append(target_atom)

    if np.shape(close_atoms)[0] > 0:
        distInfo = get_close_atom_distance_info(target_atom, close_atoms, include_self=include_self)
    else:
        return []

    return distInfo


def get_list_of_close_atoms_for_list_of_atoms(listOfInputAtoms,  aaType, include_self=True):
    
    """
    Objective: To get close atoms for a list of atoms.

    Input: -listOfInputAtoms: list of input atoms you want close atoms for
           -aatype: type of active atoms for list of close atoms, includes:
                    -DONOR: only donor atoms
                    -ACCEPTOR: only acceptor atoms
                    -DONOR_ACCEPTOR_BOTH: only donor/
                    -DONOR_ACCEPTOR_BOTH_TBD: Donor,acceptor, both and to be determined
                    #NOTE: the atoms may not necessarily be correctly placed-for example
                           ASN may not be set, yet it has donors and acceptors.
            include_self: whether to include the atoms in the same residue as target_atom
    Output:-LOCA: List of Close Atoms
           -dim: Number of Close Atoms including its own atom and all the info provided with it..i.e:
            [atom, atom.parent.id, atom.parent.resname, distance from original atom]

    """

    #create list of close atoms and dimensions
    LOCA = []
    dim = []

    #iterate over all atoms in the list of input atoms
    for at in listOfInputAtoms:
        struct = at.parent.parent.parent.parent
        customList = stp.get_donor_acceptor_list(struct, aaType)

        #Get all the close atoms with the given custom list           
        allCloseAtoms = get_all_close_atom_info_for_one_atom(at, customList, include_self=include_self)
        
        LOCA.append(allCloseAtoms)
        dim.append(np.shape(allCloseAtoms)[0])
        

    return LOCA, dim


def get_hydrogen_connected_to_donor_backbone(atomDonor):


    """
    objective: get the hydrogen connected to donor atom for the backbone atom. 
               Atom donor in this case is the backbone Nitrogen
               atom3: is the hydrogen connected to the donor atom

    Input: -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(N)
    """


    res = atomDonor.parent
    atom3 = [res['H']]
   
    return atom3




def get_hydrogen_connected_to_donor_ARG(atomDonor):

    """
    objective: get the atom3(hydrogen connected to donor atom) for Arginine 
               Atom donor in this case can be: NE/NH1/NH2
               atom3: is the hydrogen connected to the donor atom: HE/HH11,HH12/HH21,HH22
                
    Input:   -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HE/HH11,HH12/HH21,HH22)
    """


    res = atomDonor.parent
    
    
    if(atomDonor.name == 'NE'):
        atom3 = [res['HE']]

    if(atomDonor.name == 'NH1'):
        atom3_1 = res['HH11']
        atom3_2 = res['HH12']
        atom3 = [atom3_1, atom3_2]

    if(atomDonor.name == 'NH2'):
        atom3_1 = res['HH21']
        atom3_2 = res['HH22']
        atom3 = [atom3_1, atom3_2]

    return atom3



def get_hydrogen_connected_to_donor_ASH(atomDonor):

    """
    objective: get the atom3(hydrogen connected to donor atom) for ASH
               Atom donor in this case can be: OD2
               atom3: is the hydrogen connected to the donor atom: HD2
                 
    Input: -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HD2)

    """

    res = atomDonor.parent
    atom3 = [res['HD2']]
    return atom3




def get_hydrogen_connected_to_donor_GLH(atomDonor):

    """
    objective: get the atom3 (atom connected to donor atom) for GLH
               Atom donor in this case can be: OE2
               atom3: is the hydrogen connected to the donor atom: HE2
                
    Input: -atomDonor: the donor atom of concern           
    Output: -atom3: is the hydrogen connected to the donor atom(HE2)
    """

    res = atomDonor.parent
    atom3 = [res['HE2']]

    return atom3




def get_hydrogen_connected_to_donor_ASN(atomDonor):

    """
    objective: get the atom3( hydrogen connected to donor atom) for ASN
               Atom donor in this case can be: ND2
               atom3: is the hydrogen connected to the donor atom: HD21, HD22
    
    Input: -atomDonor: the donor atom of concern
    Output:-atom3: is the hydrogen connected to the donor atom(HD21, HD22)
    """
    res = atomDonor.parent

    atom3_1 = res['HD21']
    atom3_2 = res['HD22']

    atom3 = [atom3_1, atom3_2]

    return atom3


     
def get_hydrogen_connected_to_donor_GLN(atomDonor):

    """
    objective: get the atom3(hydrogen atom connected to donor atom) for GLN
               Atom donor in this case can be: NE2
               atom3: is the hydrogen connected to the donor atom: HE21, HE22
                 
    Input: -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HE21, HE22)
    """

    res = atomDonor.parent

    atom3_1 = res['HE21']
    atom3_2 = res['HE22']

    atom3 = [atom3_1, atom3_2]

    return atom3

     

def get_hydrogen_connected_to_donor_TYR(atomDonor):

    """
    objective: get the atom3(hydrogen atom connected to donor atom)for TYR
               Atom donor in this case can be: OH
               atom3: is the hydrogen connected to the donor atom: HH
                
    Input: -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HH)
    """
    res = atomDonor.parent
    atom3 = [res['HH']]

    return atom3



def get_hydrogen_connected_to_donor_TRP(atomDonor):

    """
    objective: get the atom3 (hydrogen atom connected to donor atom) for TRP
               Atom donor in this case can be: NE1
               atom3: is the hydrogen connected to the donor atom: HE1

    Input: -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HE1)
    """

    res = atomDonor.parent
    atom3 = [res['HE1']]

    return atom3


def get_hydrogen_connected_to_donor_HID(atomDonor):

    """
    objective: get the atom3(hydrogen connected to donor atom) for HID
               Atom donor in this case can be: ND1
               atom3: is the hydrogen connected to the donor atom: HD1
                    
    Input:   -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HD1)
    """

    res = atomDonor.parent
    atom3 = [res['HD1']]
    return atom3


def get_hydrogen_connected_to_donor_HIE(atomDonor):
    """
    objective: get the atom3(hydrogen atom connected to donor atom) for HIE
               Atom donor in this case can be: NE2
               atom3: is the hydrogen connected to the donor atom: HE2

    Input: -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HE2)
    """
    res = atomDonor.parent
    atom3 = [res['HE2']]
    return atom3


def get_hydrogen_connected_to_donor_HIP(atomDonor):

    """
    objective: get the atom3(hydrogen connected to the donor atom) for HIP

               Atom donor in this case can be: ND1/ NE2
               atom3: is the hydrogen connected to the donor atom: HE1/HE2
               Taking advantage of HID and HIP functions set up
                
    Input:   -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HE1/HE2)
    """

    if(atomDonor.name == 'ND1'):
        atom3 = get_hydrogen_connected_to_donor_HID(atomDonor)
    
    if(atomDonor.name == 'NE2'):
        atom3 = get_hydrogen_connected_to_donor_HIE(atomDonor)
         
    return atom3


############################################SP3###################################################################3
def get_hydrogen_connected_to_donor_LYS(atomDonor):

    """
    objective: get the atom3(hydrogen atom connected to donor atom)for LYS
               Atom donor in this case is: NZ
               atom3: is the hydrogen connected to the donor atom: HZ1,HZ2,HZ3
                    
    Input:   -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HZ1, HZ2, HZ3)
    """

    res = atomDonor.parent
    atom3_1 = res['HZ1'] 
    atom3_2 = res['HZ2'] 
    atom3_3 = res['HZ3'] 

    atom3 = [atom3_1, atom3_2, atom3_3]
 
    return atom3


def get_hydrogen_connected_to_donor_SER(atomDonor):

    """
    objective: get the atom3(hydrogen atom connected to donor)for SER
               Atom donor in this case is: OG
               atom3: is the hydrogen connected to the donor atom: HG
                
    Input: -atomDonor: the donor atom of concern
    Output: -atom3: is the hydrogen connected to the donor atom(HG)
    """

    res = atomDonor.parent
    atom3 = [res['HG']]

    return atom3

     
def get_hydrogen_connected_to_donor_THR(atomDonor):

    """
    objective: get the atom3(hydrogen atom connected to donor atom) for THR
               Atom donor in this case is: OG1
               atom3: is the hydrogen connected to the donor atom: HG1
    
    Input:   -atomDonor: the donor atom of concern
    Output:  -atom3: is the hydrogen connected to the donor atom(HG1)
    """

    res = atomDonor.parent
    atom3 = [res['HG1']]

    return atom3



def get_r_theta(atom1, atom2, atom3, hydNotAtom=0):

    """
    objective: To get r and theta(bond angle) 
                
    Input:  atom1, atom2 and atom3 all are atom type
            -hydNotAtom: is a flag that allows hydrogen to be treated as coords(list:[x,y,z]) and not atom
            NOTE: -r is distance between atom 1 and atom2
                  -theta: is bond angle between atom1-atom2-atom3

    Output: -r: radial distance,
            -theta: bond angle in degrees

    """
    atom1_vec = atom1.get_vector()
    atom2_vec = atom2.get_vector()
    if(hydNotAtom ==1):
        atom3_vec = Vector(atom3)
    else:
        atom3_vec = atom3[0].get_vector()

    #get radial distance
    r = atom1-atom2
    #compute bond angle in degrees
    theta = np.rad2deg(calc_angle( atom1_vec, atom2_vec, atom3_vec) )

    return r, theta



def get_gamma(donorAt_vec, acceptorAt_vec, lp_vec):
    
    """
    objective: to compute angle related to the lone pair: angle between
               acceptor-donor vector and lone pair-acceptor vector
    input: donorAt_vec: donor atom coord as a vector
           acceptorAt_vec: acceptor atom coord as a vector
           lp_vec: LP atom coord as vector
    output: gamma:angle between acceptor-donor vector, lone pair and
            acceptor vector in degrees
    """
    
    acceptorDonor_vec = donorAt_vec - acceptorAt_vec
    acceptorLP_vec = lp_vec - acceptorAt_vec
    cosGamma = np.dot(acceptorLP_vec, acceptorDonor_vec)/(np.linalg.norm(acceptorLP_vec)*np.linalg.norm( acceptorDonor_vec)) 
    # clamp: a lone pair pointing exactly at the donor can give |cos| slightly above 1 from rounding, i.e. NaN
    gamma = np.rad2deg(np.arccos(np.clip(cosGamma, -1.0, 1.0)))
    return gamma


def check_energy_range(energy, stateSet = False, log_file=0):

    """
    objective: to keep energy value in check
    Input: -energy : value of the energy computed
           -stateSet: is a flag where one is setting a state with the 
                      given input energy value.
    Output:Exit if the energy value is above and state is being set.
           Else just give a warning in log file.
    """    

    if(abs(energy)>10):
        if(log_file):stp.append_to_log(f"Energy value found: {energy} is out of range. But the state is not yet set!\n")
        if(stateSet ==True ):
            if(log_file):stp.append_to_log(f"Energy value: {energy} is out of range. Human intervention IS required. Exiting code \n")
            os._exit(0)


def get_hydrogen_connected_to_donor(atomDonor, log_file=0):

    """
    objective: To get connected(/bonded) atoms of a donor. 
               Specifically- the hydrogen atom, and the other connected atom 
    Input:-atomDonor: The donor atom
    Output: -atom3:the connected hydrogen
    """
    if lig.is_water_atom(atomDonor):
        return []  # water hydrogens are not modelled; see ligand.pseudo_hydrogen_toward
    if lig.is_ligand_atom(atomDonor):
        return lig.get_ligand_hydrogens_bonded_to(atomDonor)
    ##check for the backbone nitrogen as a donor-else look into side chain atoms
    if(atomDonor.name == 'N'):
       atom3 = get_hydrogen_connected_to_donor_backbone(atomDonor)
       return atom3
    else: 
        get_connectedAtmsForDonor = {'ARG': get_hydrogen_connected_to_donor_ARG,
                                     'ASN':get_hydrogen_connected_to_donor_ASN, 'ASNR':get_hydrogen_connected_to_donor_ASN,
                                    'GLN': get_hydrogen_connected_to_donor_GLN, 'GLNR': get_hydrogen_connected_to_donor_GLN,
                                    'TYR': get_hydrogen_connected_to_donor_TYR, 'TRP': get_hydrogen_connected_to_donor_TRP, 
                                    'HID': get_hydrogen_connected_to_donor_HID, 'HIDR': get_hydrogen_connected_to_donor_HID,
                                    'HIE': get_hydrogen_connected_to_donor_HIE, 'HIER': get_hydrogen_connected_to_donor_HIE,
                                    'HIP': get_hydrogen_connected_to_donor_HIP, 'HIPR': get_hydrogen_connected_to_donor_HIP,
                                    'LYS': get_hydrogen_connected_to_donor_LYS, 'SER': get_hydrogen_connected_to_donor_SER,
                                    'LYN': get_hydrogen_connected_to_donor_LYS,
                                    'THR':get_hydrogen_connected_to_donor_THR, 'ASH':get_hydrogen_connected_to_donor_ASH,
                                    'GLH':get_hydrogen_connected_to_donor_GLH}


        try:
          atom3 =  get_connectedAtmsForDonor[atomDonor.parent.resname](atomDonor)
        except KeyError:
          if(log_file):stp.append_to_log(f"No ATOM3 for: {atomDonor.parent.resname} and {atomDonor.parent.id[1]} reason: either insufficent atoms or not found in dict \n")
          atom3 =[]
    return atom3


def get_info_for_acceptorAt_donorAt(inputAt):

    """
        objective: To get list of all close atoms(that are known) and close
                   atoms(including unknowns) for a given acceptor or donor atom.
        input:
            -inputAt: the acceptor or donor atom for which we want lists of known or unknown atoms
        
        output:
            -allCloseAtoms: all close atoms that have known behaviors(donor/acceptor/or can act as both)
            -closeAtmsTBD: all close atoms that have known and unknown behaviors
    """
    struct = inputAt.parent.parent.parent.parent
    ##Only known atoms are picked up here
    customList = stp.get_known_donor_acceptor_list_for_one_atom(struct, inputAt, aaType = 'DONOR_ACCEPTOR_BOTH')
    allCloseAtoms = get_all_close_atom_info_for_one_atom(inputAt, customList)
    ##Only unknown list are picked up here
    closeAtmsTBDList= stp.get_unknown_donor_acceptor_list_for_one_atom(struct, inputAt, aaType = 'DONOR_ACCEPTOR_BOTH_TBD')

    #close atoms that are not fixed yet
    if(closeAtmsTBDList):
        closeAtmsTBD = get_all_close_atom_info_for_one_atom(inputAt, closeAtmsTBDList)
    else:
        closeAtmsTBD = "NONE"

    return [allCloseAtoms, closeAtmsTBD]


def compute_energy_as_acceptor(acceptorAt, lp_vec, donorAt, attractive = 1, atype = 'SP3',
                               pre_cal_acceptor_info=None):
 
    """
    objective: To compute energy for an acceptor atom
    input:  -acceptorAt: current acceptor atom
            -lp_vec: lone pair vector associated with current atom
            -donorAt: donor atom associated with acceptor Atom
            -attractive: is it donor-acceptor(=1) or (acceptor-acceptor=0) or (donor-donor=0)
            -atype: is the acceptor atom:SP3/SP2

    output: - enValAcc: each energy value computed for the given acceptor(multiple lone pairs/ multiple hydrogens)
            -enSumAcc: sum of all energies associated with the acceptor atom
    """
    


    param = []
    enValAcc = []
    enSumAcc = 0

    if pre_cal_acceptor_info is None:
        [allCloseAtoms, closeAtmsTBD] = get_info_for_acceptorAt_donorAt(acceptorAt)
    else: 
        [allCloseAtoms, closeAtmsTBD] = pre_cal_acceptor_info

    donorAt_vec = donorAt.get_vector() ##Atom2
    atom1 = acceptorAt
    atom2 = donorAt
    

    gamma = get_gamma(donorAt_vec, acceptorAt.get_vector(), lp_vec)

##############################COMPUTE ENERGY################################################################
    if(attractive==1 and lig.is_water_atom(atom2)):
        # water donating to this acceptor: assume one of its hydrogens points straight at the acceptor, if the water
        # has a hydrogen to spare (gc.water_max_hbonds)
        atom3Coord = lig.pseudo_hydrogen_toward(atom2, atom1)
        r, theta = get_r_theta(atom1, atom2, atom3Coord, hydNotAtom = 1)
        # never repulsive: a water too close to sit on the potential's attractive side is most likely misplaced or
        # partially occupied, and should not count against a state
        energy = gc.water_weight * min(hbond_energy(r, theta, gamma, attractive), 0.0) \
            if water_has_capacity(atom2, atom1, 'donate') else 0.0
        check_energy_range(energy)
        enValAcc.append([energy])
        enSumAcc = enSumAcc+energy
    elif(attractive==1 and atom2.id == 'N' and getattr(atom2.get_parent(), 'is_n_terminus', False)):
        # free N-terminal NH3+ donating to this acceptor: the group rotates freely, so one N-H is placed on the
        # tetrahedral cone around the CA-N axis, as close to the acceptor as the cone allows
        atom3Coord = calc_lone_pair_toward_donor(atom2.coord, atom2.get_parent()['CA'].coord, atom1.coord,
                                                 r=gc.nterm_NH_dist)['LP']
        r, theta = get_r_theta(atom1, atom2, atom3Coord, hydNotAtom = 1)
        energy = hbond_energy(r, theta, gamma, attractive)
        check_energy_range(energy)
        enValAcc.append([energy])
        enSumAcc = enSumAcc+energy
    elif(attractive==1):
        hPresent =0
        ##check if the backbone nitrogen has hydrogen present-as often it doesn't (due to being the first atom of the chain, etc)
        if(atom2.id == 'N' and not lig.is_ligand_atom(atom2)):
           hPresent =-1
           for at in atom2.parent.child_list:
                if(at.id == 'H'):
                    hPresent =1
                    break

        if(hPresent == -1): 
            if gc.log_file: print(f"Donor atom:{atom2} belongs to res {atom2.parent} of chain:"
            f" {atom2.parent.parent} has no hydrogen present \n")

        else:
            atom3 = get_hydrogen_connected_to_donor(atom2)
            #for various hydrogen atoms bonded to donor (theta will change)
            try: atom3
            except NameError:
                if gc.log_file: print("Insufficient atoms/pseudo LPs or info not found in any funcs \n")

            for at in range(np.shape(atom3)[0]):

                r, theta = get_r_theta(atom1, atom2, [atom3[at]])
                energy = hbond_energy(r, theta, gamma, attractive)
                check_energy_range(energy)

                param.append([ acceptorAt, acceptorAt.parent, atom1.parent, atom2.parent, atom1, atom1.coord, atom2, atom2.coord, atom3[at], atom3[at].coord,lp_vec,lp_vec, r,theta, gamma, energy, attractive, atype, allCloseAtoms, closeAtmsTBD, acceptorAt.parent.isRotamer])

                enValAcc.append([energy])
                enSumAcc = enSumAcc+energy                    
    elif lig.is_water_atom(donorAt):
        # a water can always turn a hydrogen, not a lone pair, toward this acceptor: no repulsion
        pass
    elif lig.is_ligand_atom(donorAt):
        # ligand acceptors have no lone-pair atoms: assume one points straight at this acceptor
        atom3Coord = lig.pseudo_lonepair_toward(donorAt, acceptorAt)
        r, theta = get_r_theta(atom1, atom2, atom3Coord, hydNotAtom = 1)
        energy = hbond_energy(r, theta, gamma, attractive)
        check_energy_range(energy)
        enValAcc.append([energy])
        enSumAcc = enSumAcc+energy
    else:
        
        myPsAcceptor = rra.rapa_atom(donorAt)
        LPNames = copy.deepcopy(myPsAcceptor.get_lonepair_names())
        #Get various LPs of the acceptor-Gamma will change
        #check if LPNames associated with pseudo acceptor are actually present in the child list of pseduo acceptor's parent
   
        psAcceptorParentChildNames = []

        for at in donorAt.parent.child_list:
            psAcceptorParentChildNames.append(at.name)
        
        
        LPNamesIter = copy.deepcopy(LPNames)
        for lp in LPNamesIter:
            if(lp not in psAcceptorParentChildNames):
                LPNames.remove(lp)
    
        if(not LPNames):
            if gc.log_file: print(f"##################################In compute_energy_as_acceptor, "
            f"No Lone Pairs found for acceptor atom:{acceptorAt} of {acceptorAt.parent} and psAcceptor atom: {myPsAcceptor} of {myPsAcceptor.parent}, as attractive:{attractive} #################################")
            param.append([ acceptorAt, acceptorAt.parent, atom1.parent, atom2.parent, atom1, atom1.coord, atom2, atom2.coord, 'LPNames[k]', 'atom3Coord', 'lp_vec', 'lp_vec',  'r', 'theta', 'gamma', 'energy', attractive, atype, allCloseAtoms,closeAtmsTBD, acceptorAt.parent.isRotamer]) 
            
        else:
            for k in range(len(LPNames)):
                atom3Coord = donorAt.parent[LPNames[k]].coord
                #Atom3 is "donor"
                r, theta = get_r_theta(atom1, atom2, atom3Coord,  hydNotAtom = 1)
                energy = hbond_energy(r, theta, gamma, attractive)
                check_energy_range(energy)
                param.append([ acceptorAt, acceptorAt.parent, atom1.parent, atom2.parent, atom1, atom1.coord, atom2, atom2.coord, LPNames[k], atom3Coord, lp_vec, lp_vec,  r, theta, gamma, energy, attractive, atype, allCloseAtoms,closeAtmsTBD, acceptorAt.parent.isRotamer]) #removing phi

                enValAcc.append([energy])
                enSumAcc = enSumAcc+energy    


    return enValAcc, enSumAcc


def compute_energy_as_donor(acceptorAt, hh_coord, donorAt, attractive = 1, atype = 'SP3', hName = 'H',  pre_cal_donor_info=None):
   
    """
    objective: To compute energy for a donor atom
    input:  -acceptorAt: current acceptor atom
            -hh_Coord: associated hydrogen coordinate
            -donorAt: current donor atom:
            -attractive: is it donor-acceptor(=1) or (acceptor-acceptor=0) or (donor-donor=0)
            -atype: is the acceptor atom:SP3/SP2
            -hName: name of the hydrogen coord. If atom is not fixed use default hydrogen: 'H'
            -pre_cal_donor_info: pre-compute information regarding the donor atom

    output: - enValAcc: each energy value computed for the given acceptor(multiple lone pairs/ multiple hydrogen)
            -enSumAcc: sum of all energies associated with the acceptor atom
    """
   

    param = []
    enValDon = []


    if pre_cal_donor_info is None:
        [allCloseAtoms, closeAtmsTBD] = get_info_for_acceptorAt_donorAt(donorAt)

    else: 
        [allCloseAtoms, closeAtmsTBD] = pre_cal_donor_info

    myAcceptorAt = rra.rapa_atom(acceptorAt)

    acceptorAt_vec = acceptorAt.get_vector()##Atom1
    atom1 = acceptorAt
    atom2 = donorAt
    atom3 = hh_coord
    #now only need gamma-can be multiple depending on surrounding lone pairs! 
    r, theta = get_r_theta(atom1, atom2, atom3, hydNotAtom=1)
    enSumDon = 0

    ## Compute Gamma and then energy###
    if(attractive ==1 and lig.is_fixed_partner_atom(acceptorAt)):
        # ligand and water acceptors have no lone-pair atoms: assume one points straight at the donor
        energy = hbond_energy(r, theta, 0.0, attractive=True)
        if lig.is_water_atom(acceptorAt):
            # never repulsive (see compute_energy_as_acceptor), and only if the water has a lone pair to spare
            energy = gc.water_weight * min(energy, 0.0) if water_has_capacity(acceptorAt, donorAt, 'accept') else 0.0
        check_energy_range(energy)
        enValDon.append([energy])
        enSumDon = enSumDon + energy
    elif(attractive ==1):
        LPNames = copy.deepcopy(myAcceptorAt.get_lonepair_names())
        #Get various LPs of the acceptor-Gamma will change. Create list of names of atoms in acceptorAt:
        acceptorParentChildNames = []

        #Get various LPs of the acceptor-Gamma will change. Check if LPNames associated with acceptor are actually present in the child list of acceptor's parent
        for at in acceptorAt.parent.child_list:
            acceptorParentChildNames.append(at.name)
 
        LPNamesIter = copy.deepcopy(LPNames)

        if LPNames is None:
            # if it gets here, it might be that acceptor is a sp3 atom and hence it's lp cannot be determined since
            # it can rotate along the axis, hence the whole cone is possible positions for lone pairs
            # we will place a temporary lone pair here that will satisfy tetrahedral AND making gamma almost 0 since
            # that will have the strongest hydrogen bond

            # first find the atom that is bonded to sp3 acceptor
            bonded_atoms = find_bonded_atom(acceptorAt)
            if len(bonded_atoms) != 1:
                sys.exit('ERROR: if it gets here, it must be a sp3 acceptor that only has one neighbor, if more or '
                         'fewer than that, something is wrong. Exiting...')
            lp = calc_lone_pair_toward_donor(acceptorAt.coord, bonded_atoms[0].coord, donorAt.coord)
            gamma = get_gamma(donorAt.get_vector(), acceptorAt_vec, Vector(lp['LP'])) # this value should be close to 0
            energy = hbond_energy(r, theta, gamma, attractive=True)
            check_energy_range(energy)
            enValDon.append([energy])
            enSumDon = enSumDon + energy

            if gc.log_file: print(f"##########################In compute_energy_as_donor: No Lone Pairs "
            f"found for acceptor atom:{acceptorAt} of {acceptorAt.parent} and donor atom: {donorAt} of {donorAt.parent} as attractive:{attractive} ################################")
            param.append([donorAt, donorAt.parent, atom1.parent, atom2.parent, atom1, atom1.coord, atom2, atom2.coord, hName, atom3,'LPNames[k]','LP_coord',r,theta, 'gamma', 'energy', attractive, atype, allCloseAtoms, closeAtmsTBD, donorAt.parent.isRotamer])
        else:
            for lp in LPNamesIter:
                if (lp not in acceptorParentChildNames):
                    LPNames.remove(lp)
            for k in LPNames:
                LP_coord = acceptorAt.parent[k].coord
                LP_vec = Vector(LP_coord)
                gamma = get_gamma(donorAt.get_vector(), acceptorAt_vec, LP_vec)
                energy = hbond_energy(r, theta, gamma, attractive=True)
                check_energy_range(energy)
                enValDon.append([energy])
                enSumDon = enSumDon+energy 
                param.append([donorAt, donorAt.parent, atom1.parent, atom2.parent, atom1, atom1.coord, atom2,
                              atom2.coord, hName, atom3, k, LP_coord, r,theta, gamma, energy, attractive, atype,
                              allCloseAtoms, closeAtmsTBD, donorAt.parent.isRotamer])
    elif lig.is_water_atom(atom1):
        # a water can always turn a lone pair, not a hydrogen, toward this donor: no repulsion
        pass
    else:
        hPresent =0

        if(atom1.id == 'N' and not lig.is_ligand_atom(atom1)):
            hPresent =-1
            for at in atom1.parent.child_list:
                if(at.id == 'H'):
                    hPresent =1
                    break

        if(hPresent ==-1):            
            if gc.log_file: print(f"Pseudo Donor(or acceptor) atom:{atom1} belongs residue {atom1.parent} "
            f"of its chain: {atom1.parent.parent} has NO hydrogen present")
        else:
            ps_atom3 = get_hydrogen_connected_to_donor(atom1)

            try: ps_atom3
            except NameError:
                if gc.log_file: print("Insufficient atoms/Pseudo LPs or info not found in any funcs")
            
            #iterate over multiple hydrogen (acting as LPs for computation)
            for at in range(np.shape(ps_atom3)[0]):

                LP_coord = ps_atom3[at].coord 
                LP_vec = Vector(LP_coord)
                gamma = get_gamma(donorAt.get_vector(), acceptorAt_vec, LP_vec)
                energy = hbond_energy(r, theta, gamma, bool(attractive))
                check_energy_range(energy)
                
                
                param.append([donorAt, donorAt.parent, atom1.parent, atom2.parent, atom1, atom1.coord, atom2, atom2.coord, hName, atom3,ps_atom3[at],LP_coord,  r,theta, gamma, energy, attractive, atype, allCloseAtoms, closeAtmsTBD, donorAt.parent.isRotamer])
                           
                enValDon.append([energy])
                enSumDon = enSumDon+energy

    return enValDon, enSumDon

def find_bonded_atom(target_atom):
    """
    Given an atom in a residue, find the atoms in that residue that is bonded to it based on convalent bond radii
    """
    # Covalent radii (approximate, Å)
    COVALENT_RADII = {
        "H": 0.37,
        "C": 0.77,
        "N": 0.75,
        "O": 0.73,
        "S": 1.02,
        "P": 1.07
    }
    tol = 1e-5
    residue_atoms = target_atom.parent.child_list
    bonded_atoms = []
    ri = COVALENT_RADII.get(target_atom.element, 0.77)  # default ~C
    for j in residue_atoms:
        try:
            rj = COVALENT_RADII[j.element]
        except KeyError:
            continue # skip unknown elements (maybe LP)
        cutoff = ri + rj + tol
        d = np.linalg.norm(target_atom.coord - j.coord)
        if d < cutoff and d > tol:
            # d>tol since we want to skip the atom itself
            bonded_atoms.append(j)
    return bonded_atoms

def calc_lone_pair_toward_donor(A, X, B, r=1.0, tol=1e-8):
    """
    A is the sp3 acceptor atom
    B is the donor
    X is the only atom that is bonded to A
    The exact case: there is lp exactly pointing toward B so that
    AB dot AX = cos(109.47)
    The general case: pick the LP direction on the cone that is closest to the B-direction
    that is, to maximize Alp dot AB
    return:
    a dictionary that contains: d: the direction of Alp vector
                                LP: lone pair coordinate
                                exact: whether or not the solution is exact
    """
    # A, X, B are length-3 arrays
    A = np.asarray(A, dtype=float)
    X = np.asarray(X, dtype=float)
    B = np.asarray(B, dtype=float)
    n = X - A
    n /= np.linalg.norm(n)
    b = B - A
    b_norm = np.linalg.norm(b)
    if b_norm < 1e-12:
        raise ValueError("B coincides with A; direction undefined.")
    b_hat = b / b_norm

    cos_a = -1.0/3.0
    sin_a = 2.0*np.sqrt(2.0)/3.0

    # check exact inclusion on cone
    if abs(np.dot(b_hat, n) - cos_a) <= tol:
        d = b_hat.copy()   # exact solution: B direction lies on cone
        exact = True
    else:
        # project b_hat into plane perpendicular to n
        b_perp = b_hat - np.dot(b_hat, n) * n
        mag = np.linalg.norm(b_perp)
        if mag < 1e-12:
            # b is (anti)parallel to n: choose arbitrary perpendicular direction u
            # pick trial vector not parallel to n
            trial = np.array([1.0, 0.0, 0.0])
            if abs(np.dot(trial, n)) > 0.9:
                trial = np.array([0.0, 1.0, 0.0])
            u = trial - np.dot(trial, n)*n
            u /= np.linalg.norm(u)
            perp_dir = u
        else:
            perp_dir = b_perp / mag
        d = cos_a * n + sin_a * perp_dir
        d /= np.linalg.norm(d)   # should already be unit, but normalize for safety
        exact = False

    LP_coord = A + r * d
    return {"d": d, "LP": LP_coord, "exact": exact}



# ---------------------------------------------------------------------------------------------------------------
# Water hydrogen-bond capacity (--waters)

_water_search_cache = {}


def _polar_neighbor_search(structure):
    """NeighborSearch over the structure's N/O atoms, cached per structure object."""
    entry = _water_search_cache.get(id(structure))
    if entry is not None and entry[0]() is structure:
        return entry[1]
    atoms = [a for a in structure.get_atoms() if (a.element or '').strip().upper() in ('N', 'O')]
    ns = Bio.PDB.NeighborSearch(atoms) if atoms else None
    _water_search_cache[id(structure)] = (weakref.ref(structure), ns)
    return ns


def water_has_capacity(water, partner, role):
    """
    Whether a water can make this contact (gc.water_max_hbonds): role 'donate' (the water donates to partner, an
    acceptor) or 'accept' (it accepts from partner, a donor). False when at least gc.water_max_hbonds other settled
    partners of that kind (known residues, backbone, ligands; not waters or partner's own residue) are closer.
    """
    if gc.water_max_hbonds is None:
        return True
    structure = water.get_parent().get_parent().get_parent().get_parent()
    ns = _polar_neighbor_search(structure)
    if ns is None:
        return True
    wanted = gc.acceptor.abbrev if role == 'donate' else gc.donor.abbrev
    distance = water - partner
    closer = 0
    for atom in ns.search(water.coord, gc.hbond_d + 0.5):
        residue = atom.get_parent()
        if residue is partner.get_parent() or residue is water.get_parent() or lig.is_water_residue(residue):
            continue
        d = water - atom
        if d >= distance or d > gc.hbond_d:
            continue
        settled = (getattr(residue, 'isKnown', 1) == 1 or lig.is_fixed_partner_residue(residue)
                   or rra.rapa_atom(atom).is_backbone() == 1)
        if settled and rra.rapa_atom(atom).get_behavior().abbrev == wanted:
            closer += 1
            if closer >= gc.water_max_hbonds:
                return False
    return True


def reset_water_cache():
    _water_search_cache.clear()


# ---------------------------------------------------------------------------------------------------------------
# Steric clash term (--clash)

_clash_search_cache = {}


def reset_clash_cache():
    _clash_search_cache.clear()


def _clash_neighbor_search(structure):
    """NeighborSearch over the structure's carbon/sulfur atoms, cached per structure object."""
    entry = _clash_search_cache.get(id(structure))
    if entry is not None and entry[0]() is structure:
        return entry[1]
    atoms = [a for a in structure.get_atoms() if (a.element or '').strip().upper() in gc.clash_elements]
    ns = Bio.PDB.NeighborSearch(atoms) if atoms else None
    _clash_search_cache[id(structure)] = (weakref.ref(structure), ns)
    return ns


def clash_energy_for_hydrogen(h_coord, own_residue, structure):
    """
    Penalty (kcal/mol, >= 0) for van der Waals overlap between a polar hydrogen and carbon/sulfur atoms of other
    residues, beyond gc.clash_allowance. Returns (energy, [(atom, overlap), ...]) for the clashing contacts.
    """
    ns = _clash_neighbor_search(structure)
    if ns is None:
        return 0.0, []
    r_h = gc.vdw_radii['H']
    reach = r_h + max(gc.vdw_radii[e] for e in gc.clash_elements) - gc.clash_allowance
    energy, contacts = 0.0, []
    for atom in ns.search(np.asarray(h_coord, dtype='f'), reach):
        if atom.get_parent() is own_residue:
            continue
        overlap = r_h + gc.vdw_radii[atom.element.strip().upper()] - float(np.linalg.norm(atom.coord - h_coord))
        excess = overlap - gc.clash_allowance
        if excess > 0:
            energy += gc.clash_k * excess**2
            contacts.append((atom, overlap))
    return energy, contacts


def clash_energy_for_donor(hvyAt):
    """Clash penalty summed over the hydrogens attached to a donor atom of a candidate state."""
    residue = hvyAt.get_parent()
    structure = residue.get_parent().get_parent().get_parent()
    total, contacts = 0.0, []
    for h in get_hydrogen_connected_to_donor(hvyAt):
        energy, found = clash_energy_for_hydrogen(h.coord, residue, structure)
        total += energy
        contacts += [(h, atom, overlap) for atom, overlap in found]
    return total, contacts
