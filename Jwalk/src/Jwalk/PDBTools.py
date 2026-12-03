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

from numpy import ndarray, array, append, matrix
from Bio.PDB import PDBParser as PDBParserBiopy
from Bio.PDB import MMCIFParser as MMCIFParserBiopy
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
import os
import re
import string

class Vector:
    """A class representing Cartesian 3-dimensonal vectors."""
    
    def __init__(self, x,y,z):
        """x, y, z = Cartesian co-ordinates of vector."""
        self.x = x
        self.y = y
        self.z = z
        
    def copy(self):
        """
        Return:
            A copy of Vector instance
        """
        return Vector(self.x, self.y, self.z)
        
    def to_atom(self):
        """
        Create an Atom instance based on Vector instance.
        
        Return:
            Atom instance
        """
        template = 'ATOM      1  C   NOR A   1      23.161  39.732 -25.038  1.00 10.00             C'
        a = BioPyAtom([])
        a.x = self.x
        a.y = self.y
        a.z = self.z
        return a

class BioPy_Structure:
    
    
    """
    
    A class representing a bjectStructure o, as read from a PDB file using Bio.PDB in Biopython.
    
    
    """

    def __init__(self, atomList, filename='Unknown', header='', footer =''):
        """
        
        Initialise using a string of the relevant pdb file name or a numpy array of Atom objects.
        
        Arguments:
            *pdbFileOrList*
                String of pdb file name or array of Atom objects
            
        """
        self.header = header
        self.footer = footer
        self.filename = filename
        self.atomList = array(atomList)
        #Centre of mass calculations
        self.CoM = self.calculate_centre_of_mass()
        self.initCoM = self.CoM.copy()

    
    def __getitem__(self, index):
        return self.atomList[index]

    def __len__(self):
        return len(self.atomList)

    def __repr__(self):
        if not self.filename == 'Unknown':
            s =  'Filename: ' + self.filename + '\n'
        else: 
            s = ''
        s += 'No Of Atoms: ' + str(len(self))  + '\n'
        s += 'First Atom: ' + str(self.atomList[0]) + '\n'
        s += 'Last Atom: ' + str(self.atomList[-1]) + '\n'
        return s

    def write_to_PDB(self, filename):
        """
        
        Write Structure instance to PDB file.
        
        Arguments:
        
            *filename*
                output filename.
            
        """
        if filename[-4:] == '.pdb':
            g = open(filename, 'w')
        else:
            g = open(filename+'.pdb', 'w')
        header='''EXPDTA    MODEL GENERATE WITH TEMPY
REMARK    MODEL GENERATE WITH TEMPY
'''
        g.write(header)
        for x in self.atomList:
            g.write(x.write_to_PDB())
            if x.isTerm:
                line = x._writeTerm()+'\n'
                g.write(line)
        g.write(self.footer)
        g.close()

    def write_to_PDB2(self, filename,hetatom=False):
        """
        
        Write Structure instance to PDB file.
        
        Arguments:
        
            *filename*
                output filename.
            
        """
        if filename[-4:] == '.pdb':
            g = open(filename, 'w')
        else:
            g = open(filename+'.pdb', 'w')
        header='''EXPDTA    MODEL GENERATE WITH TEMPY
REMARK    MODEL GENERATE WITH TEMPY
'''
        g.write(header)
        structList=self.split_into_chains()
        hetatmlist=[]
        chainlisttot=[]
        last_prot_num=0
        for chain in range(len(structList)):
            chainlist=[]
            for x in structList[chain].atomList:
                if x.record_name=="HETATM":
                    #hetatmlist.append(x.write_to_PDB())
                    hetatmlist.append(x.copy())
                else:
                    chainlist.append(x.copy())
            chainlisttot.append(BioPy_Structure(chainlist))
        for strchain in range(len(chainlisttot)):
            if strchain==0:
                chainlisttot[strchain].renumber_atoms()
            else:
                start_num=chainlisttot[strchain-1].atomList[-1].serial
                #+2 there is ter 
                chainlisttot[strchain].renumber_atoms(start_num=start_num+2)
            for x in chainlisttot[strchain].atomList:
                g.write(x.write_to_PDB())
                last_prot_num+=1
            line = chainlisttot[strchain].atomList[-1]._writeTerm()+'\n'
            g.write(line)
            #last_prot_num+=1

        print(last_prot_num)
        if hetatom==True:
            hetstr=BioPy_Structure(hetatmlist)
            hetchain=hetstr.split_into_chains()
            for chain in range(len(hetchain)):
                if chain==0:
                #hetchain[chain].renumber_atoms()
                    print(last_prot_num)
                    hetchain[chain].renumber_atoms(start_num=last_prot_num+2)

                else:
                    start_num=hetchain[chain-1].atomList[-1].serial
                #+2 there is ter 
                    hetchain[chain].renumber_atoms(start_num=start_num+2)

                for xhet in hetchain[chain].atomList:
                    g.write(xhet.write_to_PDB())
                line = hetchain[chain].atomList[-1]._writeTerm()+'\n'
                g.write(line)
        lineend = ''
        lineend += 'ENDMDL'.ljust(6)+'\n'
        g.write(lineend)
        g.write(self.footer)
        g.close()

    def copy(self):
        """
        
        Return:
            Copy of Structure instance.
        
        """
        newAtomList = []
        for atom in self.atomList:
            newAtomList.append(atom.copy())
        return BioPy_Structure(newAtomList)

    def calculate_centre_of_mass(self):
        """
        
        Return:    
            Center of mass of structure as a Vector instance.
        
        """
        x_momentTotal = 0.0
        y_momentTotal = 0.0
        z_momentTotal = 0.0
        massTotal = 0.0
        for atom in self.atomList:
            x = atom.get_x()
            y = atom.get_y()
            z = atom.get_z()
            m = atom.get_mass()
            x_momentTotal += x*m
            y_momentTotal += y*m
            z_momentTotal += z*m
            massTotal += m
        if massTotal == 0:
            # no atoms (the caller reports this); return the origin rather than fail here
            return Vector(0.0, 0.0, 0.0)
        return Vector(x_momentTotal/massTotal, y_momentTotal/massTotal, z_momentTotal/massTotal)

    def get_extreme_values(self):
        """
        
        Return:
            A 6-tuple containing the minimum and maximum of x, y and z co-ordinates of the structure.
            Given in order (min_x, max_x, min_y, max_y, min_z, max_z).
        
        """
        min_x = self.atomList[0].get_x()
        max_x = self.atomList[0].get_x()
        min_y = self.atomList[0].get_y()
        max_y = self.atomList[0].get_y()
        min_z = self.atomList[0].get_z()
        max_z = self.atomList[0].get_z()
        for atom in self.atomList[1:]:
            if atom.get_x() < min_x:
                min_x = atom.get_x()
            if atom.get_x() > max_x:
                max_x = atom.get_x()
            if atom.get_y() < min_y:
                min_y = atom.get_y()
            if atom.get_y() > max_y:
                max_y = atom.get_y()
            if atom.get_z() < min_z:
                min_z = atom.get_z()
            if atom.get_z() > max_z:
                max_z = atom.get_z()
        return (min_x, max_x, min_y, max_y, min_z, max_z)
    
class BioPyAtom:
    """
    
    A class representing an atom, as read from a PDB file using Biopython.
    
    """

    def __init__(self, atom):
        """Atom from BioPython"""
        if atom == []:
            return

        #http://deposit.rcsb.org/adit/docs/pdb_atom_format.html
        #print "bioatom",atom#'bioatom <Atom O>'
        if atom.get_parent().get_id()[0][0] == "W" or atom.get_parent().id[0][0]=="H":
            self.record_name = "HETATM"
        else:
            self.record_name = "ATOM" # was pdbString[:6].strip() as "ATOM"
#             res.id[0] == "W" or res.id[0][0]=="H": #skip water and hetero residues
        # true for an ATOM record or a modified residue of a chain (e.g. MSE); false for a water
        # or ligand/ion. read_PDB_file() sets this correctly for HETATM/water; a plain ATOM is
        # polymer by construction. Lets code matching a site by (res_no, chain) exclude a ligand
        # or ion that happens to share the number instead of mistaking it for the site's residue.
        self.is_polymer = True
        self.serial = atom.get_serial_number()
        self.atom_name = atom.get_name()
        self.alt_loc = atom.get_altloc() #Return alternative location specifier.
        self.fullid=atom.get_full_id()
        #('3ukr_test', 0, 'G', (' ', 113, ' '), ('CA', ' '))
        self.res = atom.get_parent().get_resname()
        self.chain = atom.get_full_id()[2]
        self.res_no = str(self.fullid[3][1])
        _ins_code = self.fullid[3][2].strip()
        if _ins_code:
            self.res_no += "^" + _ins_code
        self.icode = ""
        if atom.is_disordered()==1:
            self.icode = "D"
             # 1 if the residue has disordered atoms
#            self.icode = pdbString[26].strip()#code for insertion residues
#             # Starting co-ordinates of atom.
        self.init_x = atom.get_coord()[0]
        self.init_y = atom.get_coord()[1]
        self.init_z = atom.get_coord()[2]
#             # Current co-ordinates of atom.
        self.x = float(atom.get_coord()[0])
        self.y = float(atom.get_coord()[1])
        self.z = float(atom.get_coord()[2])
#             
        self.occ = atom.get_occupancy()
        self.temp_fac = atom.get_bfactor()
        # Biopython reads the element column, or works it out from the atom name if it is blank.
        # (atom.get_element() does not exist, so the element used to be lost here.)
        self.elem = (getattr(atom, "element", None) or "").strip().upper()
        self.charge=""  
            #Mass of atom as given by atomicMasses global constant. Defaults to 1.
        self.mass = 1.0
        
#             # True if atom is the terminal of a chain. Automatically false until modified.
        self.isTerm = False
    
    def __repr__(self):
        return '('+ self.get_res() +' '+ str(self.res_no) + ' '+self.chain + ': ' + str(self.x) + ', ' + str(self.y) + ', ' + str(self.z) + ')'


    def copy(self):
        """
        
        Return:
            Copy of the Atom instance.
        """
        atom = BioPyAtom([])
        atom.record_name = self.record_name
        atom.serial = self.serial
        atom.atom_name = self.atom_name
        atom.alt_loc = self.alt_loc
        atom.res = self.res
        atom.chain = self.chain
        atom.res_no = self.res_no
        atom.icode = self.icode
        atom.is_polymer = self.is_polymer
        atom.init_x = self.init_x
        atom.init_y = self.init_y
        atom.init_z = self.init_z
        atom.x = self.x
        atom.y = self.y
        atom.z = self.z
        atom.occ =self.occ
        atom.temp_fac = self.temp_fac
        atom.elem = self.elem
        atom.charge = self.charge
        atom.mass = self.mass
        atom.isTerm = self.isTerm
        return atom

    def get_mass(self):
        """
        
        Return:
            Atom mass.
        """
        return self.mass

    def map_grid_position(self, densMap):
        """
                          
        Arguments:   
            *densMap*
                EM map object consisting the 3D grid of density values.
                
        Return:
              The co-ordinates and density value of the grid point in a density map closest to this atom.
              Return 0 if atom is outside of map.
        """
        x_origin = densMap.x_origin
        y_origin = densMap.y_origin
        z_origin = densMap.z_origin
        apix = densMap.apix
        x_size = densMap.x_size
        y_size = densMap.y_size
        z_size = densMap.z_size
        x_pos = int((self.getX()-x_origin)/apix)
        y_pos = int((self.getY()-y_origin)/apix)
        z_pos = int((self.getZ()-z_origin)/apix)
        if((x_size > x_pos >= 0) and (y_size > y_pos >= 0) and (z_size > z_pos >= 0)):
            return (x_pos, y_pos, z_pos, self.mass)
        else:
            return 0

    def get_x(self):
        """
        
        Return:
            x co-ordinate of atom.
        """
        return float(self.x)
    
    def get_y(self):
        """
        
        Return: 
            y co-ordinate of atom.
        """
        return float(self.y)
    
    def get_z(self):
        """
        
        Return:
            z co-ordinate of atom.
        """
        return float(self.z)
    
    
    
        
    def get_name(self):
        """
        atom name (ie. 'CA' or 'O')
        
        Return: 
            atom name.
        """
        return self.atom_name
    
    def get_res(self):
        """
        
        Return:
            three letter residue code corresponding to the atom (i.e 'ARG').
        """
        return self.res

    def get_res_no(self):
        """
        
        Return:
            residue number corresponding to the atom.
        """
        return self.res_no

    def get_id_no(self):
        """
        
        Return: 
            string of atom serial number.
        """
        return self.serial

    def write_to_PDB(self):
        """
        
        Writes a PDB ATOM record based in the atom attributes to a file.
        """
        line = ''
        line += self.record_name.ljust(6) 
        line += str(self.serial).rjust(5)+' '
        line += self.atom_name.center(4)
        line += self.alt_loc.ljust(1)
        line += self.res.ljust(3)+' '
        line += self.chain.ljust(1)
        # self.res_no may carry an insertion code as "<number>^<code>" (see __init__); split it
        # back into the PDB's own residue-number and insertion-code columns so a residue such as
        # "52^A" round-trips as a valid record instead of overflowing the number field
        res_no, _, ins_code = str(self.res_no).partition("^")
        line += res_no.rjust(4)
        line += (ins_code or str(self.icode)).ljust(1)+'   '
        x = '%.3f' % self.x
        y = '%.3f' % self.y
        z = '%.3f' % self.z
        line += x.rjust(8)
        line += y.rjust(8)
        line += z.rjust(8)
        occ = '%.2f'% float(self.occ)
        temp_fac = '%.2f'% float(self.temp_fac)
        line += occ.rjust(6)
        line += temp_fac.rjust(6)+'          '
        line += self.elem.strip().rjust(2)
        line += self.charge.strip().ljust(2)
        return line + '\n'

MMCIF_EXTENSIONS = ('.cif', '.mmcif')
WATER_NAMES = ('HOH', 'WAT')  # the residue names Biopython treats as water

def is_mmcif(filename):
    """True if filename is an mmCIF file, judged by its extension (.cif or .mmcif, any case)."""
    return filename.lower().endswith(MMCIF_EXTENSIONS)

def _blank(value):
    """mmCIF writes a missing value as ? or . where Biopython uses a space."""
    return " " if value in ("?", ".") else value

def polymer_residues(mmcif_dict):

    """

    Returns the set of (chain, residue number, insertion code) of every residue that belongs to a
    polymer chain, from the _pdbx_poly_seq_scheme category of an mmCIF file. The identifiers are
    the author ones (pdb_strand_id, pdb_seq_num), which are what Biopython gives the structure.

    Modified residues such as MSE, PSU or OMG are written as HETATM records but are listed here,
    so this tells a residue of a chain from a ligand or ion. Empty if the category is missing.

    Arguments:

       *mmcif_dict*
           Bio.PDB.MMCIF2Dict of the file

    """

    try:
        chains = mmcif_dict["_pdbx_poly_seq_scheme.pdb_strand_id"]
        numbers = mmcif_dict["_pdbx_poly_seq_scheme.pdb_seq_num"]
        icodes = mmcif_dict["_pdbx_poly_seq_scheme.pdb_ins_code"]
    except KeyError:
        return set()
    if isinstance(chains, str):
        chains, numbers, icodes = [chains], [numbers], [icodes]

    residues = set()
    for chain, number, icode in zip(chains, numbers, icodes):
        if number in ("?", "."):  # in the sequence but not in the model
            continue
        residues.add((chain, int(number), _blank(icode)))
    return residues

def is_hydrogen(atom, by_element):

    """

    True for a hydrogen or deuterium atom. An mmCIF file carries a reliable element symbol, so
    that is used; a PDB file is judged by the first letter of the atom name, as Jwalk always has.

    Arguments:

       *atom*
           Biopython atom
       *by_element*
           use the element if the file gave one

    """

    if by_element:
        element = (getattr(atom, "element", None) or "").strip().upper()
        if element:
            return element in ("H", "D")
    return atom.get_id()[0] == "H"

def select_first_conformation(model):

        """

        Makes the first alternate conformation in the file the one used, for every atom that has
        several (instead of Biopython's choice, the highest occupancy), and the first residue
        name for a residue modelled as two residue types (instead of the last). This is the
        conformation XLinkDB measures its Euclidean distances on: the first line of a residue.

        Arguments:

           *model*
               Biopython model (structure[0])

        """
        for chain in model:
            for res in chain.child_list:
                residues = [res]
                if res.is_disordered() == 2:  # one residue number, several residue types
                    res.disordered_select(next(iter(res.child_dict)))
                    residues = list(res.child_dict.values())
                for r in residues:
                    for atom in r.child_list:
                        if atom.is_disordered():
                            atom.disordered_select(next(iter(atom.child_dict)))

def read_PDB_file(filename,hetatm=False,water=False,first_conformation=True):

        """

        Reads a PDB or mmCIF file (told apart by extension) into a BioPy_Structure.

        Hydrogens are omitted. Every residue of the polymer chains is read, including the modified
        residues that an mmCIF file writes as HETATM (MSE, PSU, OMG, ...). Other hetero residues
        (ligands, ions) are read only with hetatm=True and water only with water=True. A PDB file
        has no record of which HETATM residues belong to a chain, so there they count as ligands.

        Of alternate conformations, the first in the file is used (select_first_conformation);
        with first_conformation=False, Biopython's choice is kept, as the original Jwalk did.

        Arguments:

           *filename*
               .pdb, .cif or .mmcif file
           *hetatm*
               include ligands and ions
           *water*
               include water
           *first_conformation*
               use the first alternate conformation (False: the highest occupancy)

        """

        mmcif = is_mmcif(filename)
        if mmcif:
            p = MMCIFParserBiopy(QUIET=True)
            structure = p.get_structure("id", filename)
            # the parser keeps the parsed file; it is read again only if that ever changes
            mmcif_dict = getattr(p, "_mmcif_dict", None)
            if mmcif_dict is None:
                mmcif_dict = MMCIF2Dict(filename)
            polymer = polymer_residues(mmcif_dict)
        else:
            p = PDBParserBiopy(QUIET=True)#permissive default True
            structure = p.get_structure("id", filename)
            polymer = set()

        atomList = []
        hetatomList=[]
        wateratomList=[]
        footer = ''
        header = ''

        if first_conformation:
            select_first_conformation(structure[0])

        residues = structure[0].get_residues()
        for res in residues:
            hetfield, number, icode = res.get_id()
            if hetfield[0]=="H" and (res.get_parent().get_id(), number, icode) in polymer:
                # a modified residue of a chain is part of the structure like any other residue
                for atom in res:
                    if not is_hydrogen(atom, mmcif):
                        atomList.append(BioPyAtom(atom))
            elif hetfield[0]=="H":
                for atom in res:
                    next_atom = BioPyAtom(atom)
                    next_atom.is_polymer = False
                    hetatomList.append(next_atom)
            elif hetfield[0]=="W":
                for atom in res:
                    next_atom = BioPyAtom(atom)
                    next_atom.is_polymer = False
                    wateratomList.append(next_atom)
            else:
                for atom in res:
                    if not is_hydrogen(atom, mmcif):
                        atomList.append(BioPyAtom(atom))
        if hetatm:
            atomList = append(atomList, hetatomList)
        if water:
            atomList = append(atomList, wateratomList)

        return BioPy_Structure(atomList, filename, header, footer)

_LYS_SITE = re.compile(r"^([^:\s]*):(-?\d+(?:\^\S+)?)$")

def parse_lys_sites(text):

    """

    Reads a list of chain:residue sites, e.g. "A:33,G:105,Si:49", separated by commas, white
    space or new lines; anything after a # on a line is a comment. The chain is the author chain
    as written (case matters); ":56" is residue 56 of a structure with no chain letters.

    Returns a list of (res_no, chain) in the order given, without repeats. Raises ValueError
    naming the entries that are not chain:residue.

    Arguments:

       *text*
           the list, as given on the command line or read from a file

    """

    sites, bad = [], []
    for line in text.splitlines():
        for word in re.split(r"[,\s]+", line.split("#")[0]):
            if not word:
                continue
            match = _LYS_SITE.match(word)
            if not match:
                bad.append(word)
                continue
            site = (match.group(2), match.group(1) or " ")
            if site not in sites:
                sites.append(site)
    if bad:
        raise ValueError("not chain:residue (e.g. A:33): " + ", ".join(bad))
    return sites

def apply_lys_sites(structure, sites):

    """

    Renames every atom of each listed residue to LYS, so that Jwalk takes the site as a lysine
    (for example a residue aligned to a crosslinked lysine of a homologous protein). The structure
    is changed in memory only. All atoms of the residue keep their names and positions; Jwalk uses
    the CA as the start point and clears the side chain from the grid as for any lysine.

    Returns (renamed, missing, no_ca):
       renamed  {(res_no, chain): original residue name} for every site found ("LYS" if it was one)
       missing  sites not in the structure
       no_ca    sites found but without a CA atom, which Jwalk needs as the start point

    Arguments:

       *structure*
           BioPy_Structure from read_PDB_file
       *sites*
           list of (res_no, chain), as from parse_lys_sites

    """

    wanted = set(sites)
    renamed, has_ca = {}, set()
    for atom in structure.atomList:
        key = (atom.res_no, atom.chain)
        if key in wanted and atom.is_polymer:
            renamed.setdefault(key, atom.res)
            if atom.atom_name == "CA":
                has_ca.add(key)
            atom.res = "LYS"
    missing = [s for s in sites if s not in renamed]
    no_ca = [s for s in sites if s in renamed and s not in has_ca]
    return renamed, missing, no_ca

def site_label(site):
    """chain:residue for messages, e.g. A:33 (":56" for no chain)."""
    return "%s:%s" % (site[1].strip(), site[0])

# a value of an mmCIF row: a word, or text in single or double quotes, where a quote ends the text
# only when white space follows it (O5' and "O5'" are both one value)
_CIF_VALUE = re.compile(r"""'(?:[^']|'(?=\S))*'(?=\s|$)|"(?:[^"]|"(?=\S))*"(?=\s|$)|\S+""")

def cif_values(line):
    """The values of one row of an mmCIF loop, quotes kept."""
    return _CIF_VALUE.findall(line)

def write_mmcif_subset(filename, outname, keep, chain_labels=None):

    """

    Copies an mmCIF file keeping only the rows of the _atom_site loop for which keep(...) is true.
    Every other line is copied unchanged.

    Returns chain_labels if the chains of the rows that are kept were renamed, and {} if not: the
    chains are renamed only if the loop has the columns needed to find them and every row splits into
    one value per column (a row that is a text field of several lines does not), so that the copy
    is never part renamed.

    Arguments:

       *filename*
           mmCIF file to read
       *outname*
           file to write
       *keep*
           function (group, chain, number, icode, residue_name) -> bool, where group is ATOM or
           HETATM, chain and number are the author chain and residue number (number as an int, or
           None if it isn't one), icode the insertion code or a space and residue_name the author
           residue name
       *chain_labels*
           {author chain: label}: the author chain of every row that is kept is replaced by its
           label (a row that is kept is written with single spaces between its values then)

    """

    with open(filename) as inf:
        lines = inf.readlines()

    out = []
    columns = []
    applied = {}
    i = 0
    n = len(lines)
    while i < n and not lines[i].startswith("_atom_site."):
        out.append(lines[i])
        i += 1
    while i < n and lines[i].startswith("_atom_site."):
        columns.append(lines[i].split()[0][len("_atom_site."):])
        out.append(lines[i])
        i += 1

    index = dict((c, k) for k, c in enumerate(columns))
    needed = ("group_PDB", "auth_asym_id", "auth_seq_id", "pdbx_PDB_ins_code", "auth_comp_id")
    if columns and all(c in index for c in needed):
        end = i
        while end < n:
            line = lines[end]
            if line.startswith("#") or line.startswith("_") or line.startswith("loop_") or not line.strip():
                break
            end += 1
        rows = [(line, cif_values(line)) for line in lines[i:end]]
        relabel = bool(chain_labels) and all(len(tokens) == len(columns) for line, tokens in rows)
        for line, tokens in rows:
            if len(tokens) == len(columns):
                try:
                    number = int(tokens[index["auth_seq_id"]])
                except ValueError:
                    number = None
                if not keep(tokens[index["group_PDB"]], tokens[index["auth_asym_id"]], number,
                            _blank(tokens[index["pdbx_PDB_ins_code"]]), tokens[index["auth_comp_id"]]):
                    continue
                if relabel:
                    chain = tokens[index["auth_asym_id"]]
                    tokens[index["auth_asym_id"]] = chain_labels.get(chain, chain)
                    line = " ".join(tokens) + "\n"
            out.append(line)
        i = end
        if relabel:
            applied = chain_labels
    out.extend(lines[i:])

    with open(outname, "w") as outf:
        outf.writelines(out)

    return applied

def surface_chain_labels(chains):

    """

    Returns {chain: label} giving every chain a label of the same length (at least two characters,
    from 0-9, A-Z and a-z). freesasa writes the chain label and the residue number of a residue
    as one word in the .rsa file of an mmCIF input (chain A0, residue 22 is A022), which names
    exactly one residue only if the labels are all of one length: A0 22 and A02 2 are both A022.

    Arguments:

       *chains*
           the author chains of the file

    """

    alphabet = string.digits + string.ascii_uppercase + string.ascii_lowercase
    unique = list(dict.fromkeys(chains))
    width = 2
    while len(alphabet) ** width < len(unique):
        width += 1

    labels = {}
    for k, chain in enumerate(unique):
        label = ""
        for _ in range(width):
            label = alphabet[k % len(alphabet)] + label
            k //= len(alphabet)
        labels[chain] = label
    return labels

def write_mmcif_for_surface(filename, outname, ligands):

    """

    Writes the copy of an mmCIF file that freesasa is given under -surface: the same atoms Jwalk
    puts in its grid. The polymer chains with their modified residues are always kept, ligands and
    ions only if ligands is true (-ligand), water never. Hydrogens are left to freesasa, which
    ignores them unless asked.

    The chains are renamed to labels of one length (surface_chain_labels), so that the word
    freesasa makes of a chain label and a residue number names one residue; the labels are
    returned as {author chain: label}. If the copy could not be renamed (see write_mmcif_subset)
    it keeps the author chains and {} is returned.

    Arguments:

       *filename*
           mmCIF file
       *outname*
           file to write
       *ligands*
           keep ligands and ions

    """

    mmcif_dict = MMCIF2Dict(filename)
    polymer = polymer_residues(mmcif_dict)
    chains = mmcif_dict.get("_atom_site.auth_asym_id", [])
    if isinstance(chains, str):
        chains = [chains]
    labels = surface_chain_labels(chains)

    def keep(group, chain, number, icode, residue_name):
        if group != "HETATM":
            return True
        if (chain, number, icode) in polymer:
            return True
        return ligands and residue_name not in WATER_NAMES

    return write_mmcif_subset(filename, outname, keep, labels)
        
def write_sasd_to_txt(sasds,pdb):
	
	"""
	
	Outputs sasds to .txt file
	
    Arguments:
    
       *sasds*
           dictionary of sasds
       *pdb*
           .pdb file sasds were calculated on
    """ 
	
	if not os.path.exists('./Jwalk_results'):
		os.makedirs('./Jwalk_results')
		
	with open('./Jwalk_results/%s_crosslink_list.txt' % os.path.splitext(os.path.basename(pdb))[0],'w') as outf:
		
		outf.write(' '.join('{0:<13}'.format(col) for col in ['Index','Model','Atom1','Atom2','SASD','Euclidean Distance']))
		outf.write('\n')
		index = 1
		
		for xl in sasds:
			(aa1,chain1,res1)=xl[0]
			(aa2,chain2,res2)=xl[1]
			atom1 = ('%s-%s-%s-CA' % (res1,aa1,chain1) )
			atom2 = ('%s-%s-%s-CA' % (res2,aa2,chain2) )
			sasd=xl[2]
			ed=xl[3]
			outf.write(' '.join('{0:<13}'.format(col) for col in [index,pdb,atom1,atom2,sasd,ed]))
			outf.write('\n')
			index +=1
        
def write_sasd_to_pdb(dens_map,sasds,pdb):
	
	"""
	
	Outputs sasds to .pdb file
	
    Arguments:
       
       *dens_map*
           Solvent accessible surface on masked array
       *sasds*
           dictionary of sasds
       *pdb*
           .pdb file sasds were calculated on
    """ 
	
	if not os.path.exists('./Jwalk_results'):
		os.makedirs('./Jwalk_results')
	
	apix = dens_map.apix
	origin = dens_map.origin
	path_coord = {}
	
	for xl in sasds:
		a = []
		for (x,y,z) in sasds[xl]:
			a.append([(x*apix)+origin[0], (y*apix)+origin[1], (z*apix)+origin[2]])
		
		path_coord[xl] = a
		
	with open('./Jwalk_results/%s_crosslinks.pdb' % os.path.splitext(os.path.basename(pdb))[0],'w') as pdb:
		
		m_count = 1
		for xl in path_coord:
			(aa1,chain1,res1)=xl[0]
			(aa2,chain2,res2)=xl[1]
			sasd=xl[2]
			count = 1
			pdb.write('MODEL %d %s%s%s-%s%s%s\n' % (m_count,res1,aa1,chain1,res2,aa2,chain2))
			m_count = m_count+1
			lines = []
			for (x,y,z) in path_coord[xl]:
				# the record BioPyAtom.write_to_PDB makes for a carbon atom of a glycine
				line = 'ATOM'.ljust(6) + str(count).rjust(5) + ' ' + 'C'.center(4) + ''.ljust(1) + 'GLY'.ljust(3) + ' ' + 'A'.ljust(1) + str(count).rjust(4) + ''.ljust(1) + '   '
				line += ('%.3f' % x).rjust(8) + ('%.3f' % y).rjust(8) + ('%.3f' % z).rjust(8)
				line += ('%.2f' % float(1)).rjust(6) + ('%.2f' % float(0)).rjust(6) + '          '
				line += 'C'.rjust(2) + ''.ljust(2) + '\n'
				lines.append(line)
				count +=1
			pdb.writelines(lines)
			pdb.write('END\n') 
        


   
