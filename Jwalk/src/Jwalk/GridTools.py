#===============================================================================
#     This file is part of Jwalk.
#     
#     Jwalk - A tool to calculate the solvent accessible surface distance (SASD) 
#     between crosslinked residues.
#     
#     Copyright 2016 Jwalk Inventor and Birkbeck College University of London.
#                          The Jwalk Inventor is: Josh Bullock
# 
# 
#     Jwalk is available under Public Licence.
#     This software is made available under GPL V3
#
#     Please cite your use of Jwalk in published work:
#     
#     J.Bullock, J. Schwab, K. Thalassinos, M. Topf (2016)
#     The importance of non-accessible crosslinks and solvent accessible surface distance
#     in modelling proteins with restraints from crosslinking mass spectrometry. 
#     Molecular and Cellular Proteomics (15) pp.2491-2500
#
#===============================================================================

from numpy import array,  zeros, real,sqrt,exp, unique, int16, iinfo
from collections import OrderedDict
import sys

class Map:
    """ 
    
    A class representing all information from a density map file. 
    NOTE: Currently it can only read the CCP4/MRC  format.
    
    """

    def __init__(self, fullMap, origin, apix, filename, header=[]):
        """
        
        Read a map and its parameters in to Map class instance.
        
        *filename*
            name of map file.
        *origin*    
            origin co-ordinates of the map (x_origin, y_origin, z_origin).
        *apix*
            grid spacing of map.
        *filename*
            filename of the Map instance
            
            NOTE: The *filename* 'build++copy' is reserved for copying of other Map class instances."""        
        self.header = header
        self.origin = origin
        self.apix = apix
        self.filename = filename
        self.fullMap = fullMap
        
    def copy(self):
        """
        
        Return:
            copy of the Map.
        
        """
        copy = Map(self.fullMap.copy(), self.origin[:], self.apix, self.filename, self.header[:])
        return copy

    def box_size(self):
        """
        
        Return:
            size of the map array, in ZYX format.
        
        """
        return self.fullMap.shape
        
    def x_size(self):
        """
        
        Return:
            x size of the map array in x direction.
        
        """
        return self.fullMap.shape[2]
    
    def y_size(self):
        """
        
        Return:
            y size of the map array in y direction.
        
        """
        return self.fullMap.shape[1]
    
    def z_size(self):
        """
        
        Return:
            z size of the map array in z direction.
        
        """
        return self.fullMap.shape[0]

def makeGrid(struct, apix, resolution = 3, filename = "None"):
    """
    
    Returns protein grid.
    
    Arguments:
    
       *struct*
           Tempy structure instance
       *apix*
           angstroms per voxel
           
    """
    # Build empty template map based on the size of the protein and the resolution.
    extr = struct.get_extreme_values()
    edge = int(2*resolution/apix)+2
    x_size = int((extr[1]-extr[0])/apix)+edge
    y_size = int((extr[3]-extr[2])/apix)+edge
    z_size = int((extr[5]-extr[4])/apix)+edge
    
    # Origin calculated such that the centre of the map is the centre of mass of the protein.
    x_origin = (extr[1]+extr[0])/2-(apix*x_size/2.0)
    y_origin = (extr[3]+extr[2])/2-(apix*y_size/2.0)
    z_origin = (extr[5]+extr[4])/2-(apix*z_size/2.0)
    
    # each voxel holds the number of atom spheres covering it (see add_spheres); two bytes are
    # far more than any count needs and keep the grid of a very large structure small
    newMap = zeros((z_size, y_size, x_size), dtype=GRID_TYPE)
    fullMap = Map(newMap, [x_origin, y_origin, z_origin], apix, filename)
    return fullMap

def mapGridPosition(densMap, atom):
    
    """
    
    Returns the index of the nearest pixel to an atom, and atom mass (4 values in list form).
    
    Arguments:
    
       *densMap*
           Map instance the atom is to be placed on.
       *atom*
           Atom instance.
           
    """
    origin = densMap.origin
    apix = densMap.apix
    box_size = densMap.box_size()
    x_pos = int(round((atom.x-origin[0])/apix,0))
    y_pos = int(round((atom.y-origin[1])/apix,0))
    z_pos = int(round((atom.z-origin[2])/apix,0))
    
    if((densMap.x_size() > x_pos >= 0) and (densMap.y_size() > y_pos >= 0) and (densMap.z_size() > z_pos >= 0)):
        return (x_pos, y_pos, z_pos, atom.mass)
    else:
        return 0

def markCAlphas(densMap, prot, aa1, aa2):
    """
    
    Returns ordered dictionaries containing {residue_number, chain, residue name : x, y, z}
    for both aa1 and aa2.
    
    Arguments:
    
       *densMap*
           Protein grid
       *prot*
           Tempy structure instance
        *aa1*
            Residue type 1
        *aa2*
            Residue type 2
           
    """
    
    aa1_CA = OrderedDict()
    aa2_CA = OrderedDict()
    
    for atom in prot.atomList:
       
            if atom.res == aa1: 
                
                if atom.atom_name == 'CA':
                    pos = mapGridPosition(densMap, atom)
                    aa1_CA[atom.res_no,atom.chain,atom.res]=[pos[0],pos[1],pos[2]]
                    
            if atom.res == aa2:
                if atom.atom_name == 'CA':
                    pos = mapGridPosition(densMap, atom)
                    aa2_CA[atom.res_no,atom.chain,atom.res]=[pos[0],pos[1],pos[2]]
        
            
    return aa1_CA, aa2_CA

def process_input_crosslinks(uv_xl):
    """Processes crosslink input .txt file and returns list of residues and crosslinked pairs"""

    aa1 = []
    aa2 = []
    crosslink_pairs = []
    #c = 0
    count = 0
    with open(uv_xl) as xl_in:
        for line in xl_in:
            count +=1
            # skip blank lines
            if len(line.strip()) == 0:
                continue
            col = line.split("|")
            try:
                chain1 = col[1].rstrip()
                chain1 = chain1.lstrip()
                chain2 = col[3].rstrip()
                chain2 = chain2.lstrip()
            except:
                print("ERROR: formatting error on line "+str(count)+" : "+line)
                exit(1)
            # if no chain is given
            if len(chain1) == 0:
                chain1 = " "
            if len(chain2) == 0:
                chain2 = " "
                
            res1 = col[0].strip()
            res2 = col[2].strip()
            aa1.append([res1,chain1])
            aa2.append([res2,chain2])

            crosslink_pairs.append([(res1,chain1),(res2,chain2)])
            '''
            if (int(col[0]),chain1,c) in xl_pair:
                c +=1
            xl_pair[int(col[0]),chain1,c] = [int(col[2]),chain2,c]
            '''
            
    return aa1, aa2 , crosslink_pairs

def mark_CAlphas_pairs(densMap, prot, uv_xl):
    
    """
    Processes input txt file. Checks each atom is in the structure and returns
    the pairs of crosslinks as well as the Calpha positions on the grid.
    
    Arguments:
        *densMap*
            grid that encompasses protein
        *prot*
            .pdb file
        *uv_xl*
             .txt input file
    
    """
    
    # process txt file
    aa1, aa2, crosslink_pairs = process_input_crosslinks(uv_xl)
    # crosslink_pairs is a list of [crosslinked aa1, aa2]
        
    aa1_CA = OrderedDict()
    aa2_CA = OrderedDict()

    # sets, so checking each atom against the residues in the list is quick
    aa1_set = set((x[0], x[1]) for x in aa1)
    aa2_set = set((x[0], x[1]) for x in aa2)
    atom_check = set()
    
    for atom in prot.atomList:    
        if (atom.res_no,atom.chain) in aa1_set:
            if atom.atom_name == "CA":
                pos = mapGridPosition(densMap, atom)
                aa1_CA[atom.res_no,atom.chain,atom.res]=[pos[0],pos[1],pos[2]]
                atom_check.add((atom.res_no,atom.chain))
        if (atom.res_no,atom.chain) in aa2_set:
            if atom.atom_name == "CA":
                pos = mapGridPosition(densMap, atom)
                aa2_CA[atom.res_no,atom.chain,atom.res]=[pos[0],pos[1],pos[2]]
                atom_check.add((atom.res_no,atom.chain))
    
    # check that all the residues listed are in the structure
    rem_x = set()
    
    for x in aa1:
        if (x[0], x[1]) not in atom_check:
            print("ERROR ! Residue",x[0],"-",x[1], "not in pdb structure - please check input files")
            rem_x.add((x[0], x[1]))
    for x in aa2:
        if (x[0], x[1]) not in atom_check:
            print("ERROR ! Residue",x[0],"-",x[1], "not in pdb structure - please check input files")
            rem_x.add((x[0], x[1]))
        
    # remove crosslinks from crosslink_pairs if one or both residues are not in structure
    crosslink_pairs_hold = []
    for x1, x2 in crosslink_pairs:
        if x1 not in rem_x and x2 not in rem_x:
            crosslink_pairs_hold.append([x1, x2])
            
    # append residue name to crosslink_pairs_final
    
    aa_d = {}
    
    for a in aa1_CA:
        aa_d[a[0],a[1]]= a
    for a in aa2_CA:
        aa_d[a[0],a[1]]= a
        
    crosslink_pairs_final = []
    for x1, x2 in crosslink_pairs_hold:
        crosslink_pairs_final.append([aa_d[x1],aa_d[x2]])
        
    return crosslink_pairs_final, aa1_CA, aa2_CA
                 
def atom_element(atom):

    """

    Returns the element symbol of an atom in upper case, from the element read with the PDB
    file. If there is none, the first letter of the atom name is used, which is what Jwalk assumed
    before elements were read (right for protein atoms, wrong for two letter elements such as CA
    for calcium or CL).

    Arguments:

       *atom*
           BioPyAtom

    """
    elem = (getattr(atom, 'elem', '') or '').strip().upper()
    if elem:
        return elem
    return atom.atom_name[:1].upper()

def generate_solvent_accessible_surface(densMap,prot,aa1_CA, aa2_CA, legacy_spheres=False):
    
    """
    
    Returns masked array which functions as solvent accessible surface
    
    Arguments:
    
       *densMap*
           Protein Grid
       *prot*
           Tempy structure instance
        *aa1_CA*
           voxel positions of each C_alpha atom of interest
        *aa2_CA*
           voxel positions of each C_alpha atom of interest
        *legacy_spheres*
           choose the sphere as the original Jwalk did (-includebugs): from the first letter of
           the atom name, C, N, O and S only, and no sphere at all for any other atom (P, Se,
           metals, ...). For protein atoms this is the same as the element rule.
           
    """
    # don't place side chain atoms of residues of interest in the surface
    atoms = [atom for atom in prot.atomList
             if not (atom.atom_name not in BACKBONE and ((atom.res_no,atom.chain,atom.res) in aa1_CA or
                                                        (atom.res_no,atom.chain,atom.res) in aa2_CA))]
    add_spheres(densMap, sphere_centres(densMap, atoms, legacy_spheres))
    return densMap

# type of the grid's sphere counts
GRID_TYPE = int16

# atoms of a residue of interest that stay in the surface
BACKBONE = ['N','CA','C','O']

# radius of each element. C, N, O and S are the values Jwalk has always used; the others (ligand
# and ion elements) are Bondi van der Waals radii. Any element not listed, such as a metal, gets
# the carbon radius, the largest of the protein atoms, so that an unknown atom is never left out
# of the surface.
SPHERE_C = 0.8
SPHERE_RADIUS = {'C': 1.73, 'N': 1.43, 'O': 1.30, 'S': 1.67,
                 'P': 1.80, 'SE': 1.90, 'F': 1.47, 'CL': 1.75, 'BR': 1.85, 'I': 1.98}

# hydrogens are not part of the surface (read_PDB_file already drops the protein ones)
HYDROGENS = {'H', 'D'}

def sphere_centres(densMap, atoms, legacy_spheres=False):

    """

    Returns {sphere radius in voxels: [grid voxel of each atom with that radius]} for the atoms
    that get a sphere in the solvent accessible surface (see generate_solvent_accessible_surface).

    """
    def voxel_radius(elem):
        return int(round((SPHERE_RADIUS.get(elem, SPHERE_RADIUS['C']) + SPHERE_C)/densMap.apix))

    centres = {}
    for atom in atoms:
        pos = mapGridPosition(densMap, atom)
        if pos:
            if legacy_spheres:
                elem = atom.atom_name[:1].upper()
                if elem in ('C', 'N', 'O', 'S'):
                    centres.setdefault(voxel_radius(elem), []).append(pos[:3])
            else:
                elem = atom_element(atom)
                if elem not in HYDROGENS:
                    centres.setdefault(voxel_radius(elem), []).append(pos[:3])
    return centres

def add_spheres(densMap, centres, sign=1):

    """

    Adds (sign 1) or removes (sign -1) the voxel sphere around each centre of sphere_centres to
    the count of spheres in each voxel of densMap. A voxel is inside the surface while its count
    is above 0, so removing the spheres of some atoms gives exactly the surface built without
    them.

    The counts are added a block of atoms at a time, to the voxels those atoms cover only, so
    no other array the size of the grid is needed.

    """
    z_size, y_size, x_size = densMap.fullMap.shape
    limit = array([x_size, y_size, z_size])
    flat = densMap.fullMap.reshape(-1) # a view: adding to it adds to the grid
    top = iinfo(densMap.fullMap.dtype).max

    for r in sorted(centres):

        offsets = array([[x,y,z] for x in range(-r,r+1) for y in range(-r,r+1) for z in range(-r,r+1)
                         if (x**2 + y**2 + z**2) <= (r**2)])

        for i in range(0, len(centres[r]), 2000):
            voxels = (array(centres[r][i:i+2000])[:,None,:] + offsets[None,:,:]).reshape(-1,3)
            voxels = voxels[((voxels >= 0) & (voxels < limit)).all(axis=1)]
            index, counts = unique((voxels[:,2]*y_size + voxels[:,1])*x_size + voxels[:,0],
                                   return_counts=True)
            if sign > 0 and len(index) and int(flat[index].max()) + int(counts.max()) > top:
                raise OverflowError("more than %d atom spheres cover one voxel" % top)
            flat[index] += (sign * counts).astype(flat.dtype)

def find_empty_space(res,sphere,densMap,CA):
    
    """
    
    Returns list of empty voxels in voxel sphere shell
    
    Arguments:
    
       *res*
           residue where search is happening around
       *sphere*
           voxel sphere shell to be expanded around CA voxel
        *densMap*
           Solvent accessible surface (masked array)
        *CA*
           Calpha voxels
           
    """ 
    
    starters = []
    (x,y,z) = CA[res]
    for (x_s,y_s,z_s) in sphere:
        if((densMap.x_size() > (x+x_s) >= 0) and (densMap.y_size() > (y+y_s) >= 0) and (densMap.z_size() > (z+z_s) >= 0)):
            if densMap.fullMap[z_s+z][y_s+y][x_s+x] <= 0:
                starters.append([x_s+x,y_s+y,z_s+z])
    return starters
    
def find_surface_voxels(aa1_CA, densMap, surface, xl_list = []):
        
    """
    
    Returns ordered dictionaries containing all possible staring voxels for each Calpha of
    interest. If Calpha is not solvent accessible then no starting voxels are returned.
    
    If xl_list flag True, then list of entries to be removed is also returned. empty list 
    otherwise.
    
    Arguments:
    
       *aa1_CA*
           Calpha voxels for amino acid type 1
       *densMap*
           Solvent accessible surface (masked array)
           
    """    
    
    # generate voxel spheres shells to progressively extend search for starting voxels
    # this is to keep starting voxels as close to CA as possible.    
    
    C = 1.68
    
    radius = 1.73 + C
    
    radius4 = int(round(radius/densMap.apix))+1 # radius rounded up = 4 with apix = 1
    radius3 = radius4 -1
    radius2 = radius3 -1
    radius1 = radius2 -1
    radius5 = radius4 + 1
    radius6 = radius5 + 1
    
    # each shell holds the voxels of a sphere that are not in a smaller one
    shells = []
    seen = set()
    
    for r in (radius1, radius2, radius3, radius4, radius5, radius6):
        shell = []
        for x in range(-r,r+1):
            for y in range(-r,r+1):
                for z in range(-r,r+1):
                    if (x**2 + y**2 + z**2) <= (r**2):
                        if (x,y,z) not in seen:
                            shell.append([x,y,z])
        seen.update(tuple(v) for v in shell)
        shells.append(shell)
    
    sphere1, sphere2, sphere3, sphere4, sphere5, sphere6 = shells
    
    # iterate through sphere shells and append starting voxels to dictionary
                    
    aa_1_start_voxels = OrderedDict()   
    buried = []
    k_count = 0
    k_buried = 0
    
    for k in aa1_CA:
        k_count +=1
        aa_1_start_voxels[k] = find_empty_space(k,sphere1,densMap,aa1_CA)
        if aa_1_start_voxels[k] == []:
            aa_1_start_voxels[k] = find_empty_space(k,sphere2,densMap,aa1_CA)
        if aa_1_start_voxels[k] == []:
            aa_1_start_voxels[k] = find_empty_space(k,sphere3,densMap,aa1_CA)
        if aa_1_start_voxels[k] == []:
            aa_1_start_voxels[k] = find_empty_space(k,sphere4,densMap,aa1_CA)   
        
        if surface == False:
            # if no voxels found after fourth shell then residue is not solvent exposed
            if aa_1_start_voxels[k] == []:    
                buried.append(k)
                del aa_1_start_voxels[k]
                k_buried +=1
        else: # residues that have been determined solvent accessible by other means.
            if aa_1_start_voxels[k] == []:
                aa_1_start_voxels[k] = find_empty_space(k,sphere5,densMap,aa1_CA)
            if aa_1_start_voxels[k] == []:
                aa_1_start_voxels[k] = find_empty_space(k,sphere6,densMap,aa1_CA)
        
    rem_x = []
    
    if len(buried) > 0 and len(xl_list) > 0:
        print("ERROR - ",k_buried," buried residue(s) in xl_list:")
        for t in buried:
            print(str(t[0])+"-"+str(t[1])+"-"+str(t[2]))
            rem_x.append([t[0],t[1]])
        #sys.exit(2)
    
    return aa_1_start_voxels, rem_x
        
def remove_duplicates(sasds,xl_list=False):
    
    """
    
    Returns sasds with duplicates removed.
    
    Arguments:
    
       *sasds*
           dictionary of sasds
           
    """ 
    
    if xl_list == True:
        return sasds
        
    keep = {}
    keep_keys = []
    keep_sasds = {}
    
    for (start, end, distance) in sasds:
        
        # check if there is a duplicate
        if (start, end) not in keep:
            keep[start, end] = distance
            
        # if there is a duplicate check which has the shortest distance and keep   
        elif (start, end) in keep:
            if (distance < keep[start, end]):
                keep[start, end] = distance
    
    # reform the dictionary key
    for (j,k) in keep:
        keep_keys.append((j,k,keep[j,k])) 
    
    # filter out original dictionary
    for k in keep_keys:
        keep_sasds[k] = sasds[k]

    return keep_sasds
    


