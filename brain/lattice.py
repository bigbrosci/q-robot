#!/usr/bin/env python3
'''
Latest Update: 18-01-2019
Written By Qiang 
'''

import numpy as np 
import math 
import ase 
from ase.io import read, write
from io import StringIO

try:
    from .data import atomic_mass, dict_element
except ImportError:
    from data import atomic_mass, dict_element

#### Part-0 Dictionaries already imported from data.py
dict_element_2 = {v: k for k, v in dict_element.items()}


def _atoms_from_lines(lines):
    """Build an ASE Atoms object from POSCAR/CONTCAR text lines."""
    return read(StringIO("".join(lines)), format='vasp')


def _unique_symbols_in_order(symbols):
    ordered = []
    for symbol in symbols:
        if symbol not in ordered:
            ordered.append(symbol)
    return ordered


def _coord_start_line(lines):
    is_direct, is_select = is_direct_or_not(lines)
    return 9 if is_select else 8


def get_dicts(lines):
    '''Return a dictionary from POSCAR file '''
    ele_name  = str(lines[5]).rstrip().split()
    ele_num = [int(i) for i in str(lines[6]).rstrip().split()]
    
    num_ele = 0
    dict_car1 = {}  # key: element-sequence, value: number of atoms
    dict_car2 = {}  # key: element-sequence, value: atom range
    for i, k in enumerate(ele_name):
        name = k + '-' + str(i+1)
        dict_car1.update({name:ele_num[i]})
        list_i = []
        for _ in range(ele_num[i]):
            list_i.append(num_ele)
            num_ele +=1
        dict_car2.update({name:list_i})   
    return dict_car1, dict_car2

def read_car(file_read):
    '''
    Read POSCAR to get all the lines, element list, atom number list 
    
    '''
    f = open(file_read, 'r')
    lines = f.readlines()
    f.close()
    dict_car1, dict_car2 = get_dicts(lines)
    return lines, dict_car1, dict_car2

def read_car_ase(file_read):
    '''Return a dictionary from POSCAR file using ASE'''
    dict_1 = {}
    dict_2 = {}
    model = read(file_read, format='vasp')
    ele_list = model.get_chemical_symbols()
    ele = _unique_symbols_in_order(ele_list)
    for num, i in enumerate(ele):
        key = i + '-' + str(num+1)
        num_i = ele_list.count(i)
        list_i = [atom.index for atom in model if atom.symbol == i]
        dict_1[key] = num_i 
        dict_2[key] = list_i
    return model, dict_1, dict_2    

def is_direct_or_not(lines):
    is_direct = True
    is_select = True
    if lines[7].strip()[0].upper()  == 'S': # # With Selected T T T, coordination starts from line 9
#        start_num = 9
        if lines[8].strip()[0].upper()  == 'C':
            is_direct = False
    else: 
        is_select = False
#        start_num = 8
        print('-'*40)
        print( 'Warning! There is no TTT in the file!   ')
        print('-'*40)
        if lines[7].strip()[0].upper()  == 'C':
            is_direct = False 
    return is_direct, is_select

def get_vectors(lines):
    '''
    Get the lattice vectors to convert the direct to cartesian
    '''
    vector = get_vectors_ase(_atoms_from_lines(lines))
    return vector

def get_vectors_ase(model):
    cell = np.array(model.get_cell())
    vector = np.transpose(cell)
    return vector

def get_abc(lines):
    '''
    Get the lattice information: length in x, y, and z directions, surface area and volume.
    '''
    return get_abc_ase(_atoms_from_lines(lines))

def get_abc_ase(model):
    '''
    Get the lattice information: length in x, y, and z directions, surface area and volume.
    '''
    cell = np.array(model.get_cell())
    a,b,c = model.cell.cellpar()[:3]
    A = np.linalg.norm(np.cross(cell[0], cell[1]))
    V = model.get_volume()
    return a, b, c, A, V


def get_coordinate(lines, ele_indice):
    '''
    Get the atom xyz coordinate from the POSCAR which must be in cartesian format.
    '''
    model = _atoms_from_lines(lines)
    return get_coordinate_ase(model, ele_indice)

def get_coordinate_ase(model,ele_indice):
    '''
    Get the atom xyz coordinate from the POSCAR which must be in cartesian format.
    '''
    coordinate = model.get_positions()[int(ele_indice)]
    return coordinate

def determinelayers(lines,threshold=0.5):
    model = _atoms_from_lines(lines)
    z = model.get_positions()[:, 2].tolist()
    if not z:
        return {}

    layerscount = {}
    seq = sorted(z)
    current = seq[0]
    sets = [current]
    for value in seq[1:]:
        if abs(value - current) >= threshold:
            current = value
            sets.append(current)

    for i in range(1, len(sets) + 1):
        layerscount[i] = []
        for k, z_value in enumerate(z):
            if abs(z_value - sets[i - 1]) <= threshold:
                layerscount[i].append(k)
    return layerscount

def get_angle(u,v):
    '''
    Get the angle between two vectors
    '''
    dot_cross = np.dot(u, v)
    c = dot_cross / np.linalg.norm(u) / np.linalg.norm(v)
    angle = np.arccos(np.clip(c, -1, 1))
    return angle

def get_distance(lines, a, b):
    '''
    a and b are the cartesian coordinates of atom_A and atom_B
    This functions solves the periodic probelmes by default.
    '''
    model = _atoms_from_lines(lines)
    delta_frac = np.linalg.solve(model.cell.array.T, np.asarray(a, dtype=float) - np.asarray(b, dtype=float))
    delta_frac -= np.round(delta_frac)
    delta = np.dot(delta_frac, model.cell.array)
    return np.linalg.norm(delta)


def get_distance_ase(model, a, b):
    ''' Get the distance between atom a and b using 0-based atom indices.'''
    distance = model.get_distance(int(a), int(b), mic=True)
    return distance

def get_intact_one_atom(lines, A, B):
    '''atom B is the anchoring point; A and B are 0-based indices.'''
    model = _atoms_from_lines(lines)
    coord_b = model.get_positions()[int(B)]
    delta = model.get_distance(int(B), int(A), mic=True, vector=True)
    return coord_b + delta
    
def get_intact_molecule(lines, atom_list, atom_B):
    coord_list = []
    coord_list = [get_intact_one_atom(lines, i, atom_B) for i in atom_list]
    return coord_list

def get_distance_direct(a,b):
    '''print the distance between two coordinates. Here a, and b are coordinates.'''
    vector_ab = a - b  
    distance = np.linalg.norm(vector_ab)
    return distance


def get_rotate_infor(lines, raw_infor):   
    '''Along the axis(atom_A, atom_B), rotate atoms by theta angle (in degree).
Generall Command: rotate.py atom_A atom_B atom_1 atom_2 ... Angle    
For example: To rotate the C H O atoms 15 degree along the axis formed by atoms 2 and 10.
rotate.py 2 10 C H O 15
All atom indices are 0-based.
This function is used to analyze the arguments: 2 10 C H O 15  in the command above.
And return the basic information for rotations in the next step.
'''
    point_1, point_2 = raw_infor[0:2]
    point_1 = int(point_1)
    point_2 = int(point_2)
    atom_s = raw_infor[2:-1]
    theta  = float(raw_infor[-1]) * math.pi / 180
    coord_1 = get_coordinate(lines, point_1)
    coord_2 = get_coordinate(lines, point_2)
    atom_list = get_atom_list(lines, atom_s)
            
    B = point_1   ## B atom is used as the point to fix the PBC conditions
    if point_1 in atom_list:
        atom_list.remove(point_1)     
        if point_2 in atom_list:
            atom_list.remove(point_2)
            coord_2 =  get_intact_one_atom(lines, point_2, B) 
    else: 
        if point_2 in atom_list:
            atom_list.remove(point_2)
            B = point_2
        else:
            B = atom_list[-1]
            
    if point_1 == point_2:
        axis = np.array([0, 0, 1])    
    else:
        axis  = coord_2  - coord_1 
        
    return atom_list, coord_1, coord_2, axis, theta, B
            
def rotate_one_atom(infor, coord_3):
    '''Only use this function after your solve the PBC problems '''
    atom_list, coord_1, coord_2, axis, theta, B = infor[:]
    vector_3 = coord_3 - coord_1    
    angle_213= get_angle(vector_3, axis)
    d_13 = get_distance_direct(coord_1, coord_3)
    d_12 = get_distance_direct(coord_1, coord_2)
    
# get the coordination of the perpendicular point 
    if np.array_equal(coord_1, coord_2): 
        point_perpen = coord_1
    else: 
        point_perpen = coord_1 + d_13 * math.cos(angle_213) / d_12 * axis
## shifted coordination for the atom we want to rotate 
    v = coord_3 - point_perpen
# rotation_part
    rotated_v = rotate_vector(axis, theta, v)
    #rotated_v = Quaternion(axis=axis,angle=theta).rotate(v)  if pyquaternion is installed
# shift the rotated coordinate back by the vector from  perpendicular point 
    v_rotated = rotated_v + point_perpen
    return v_rotated

def get_atoms_pbc_rot(lines, infor):
    atom_list, coord_1, coord_2, axis, theta, B = infor[:]
    lines_pbc_rot = lines[:]
    for A in atom_list:
        coord_A   = get_intact_one_atom(lines, A, B)   # solve the PBC problem
        coord_rot = list(rotate_one_atom(infor, coord_A))  # rotate atom_A 
        coord_line = A + _coord_start_line(lines)
        ft        = lines[coord_line].rstrip().split()[3:]
        line_ele  = ' '.join([str(i) for i in coord_rot]) + '  ' + '  '.join(ft) + '\n'
        lines_pbc_rot[coord_line] = line_ele
    return lines_pbc_rot 

#def get_axis(point_1, point_2):
#    coor_1 = get_coordinate('POSCAR', point_1)                 
#    coor_2 = get_coordinate('POSCAR', point_2)                 
#                                                               
#    if point_1 == point_2:                                     
#        print('\n z axis croos the atom %s will be used as default.\n' %(point_1))  
#        axis = np.array([0, 0, 1])  
#    else:                                                      
#        axis  = coor_2  - coor_1                               
#    return coor_1, coor_2, axis 

def get_ele_name(lines, atom):
    dict_car2 = get_dicts(lines)[-1]
    atom = int(atom)
    for key, values in dict_car2.items():
        if atom in values:
            ele_name = key.split('-')[0]
    return ele_name 

def get_atom_list(lines, atom_s):
    '''
    Get the atom number list such as [10, 11, 12,13]
    atom_s: the arguments from command
    atom_selected: the list format of atom_s
    '''
    dict_car1, dict_car2  = get_dicts(lines)    
    total_atoms = sum([int(i) for i in str(lines[6]).strip().split()])
    def get_atom_selected(atom_selected):
        atom_list = []
        def atom_list_append(num):
            if num not in atom_list:
                atom_list.append(num)

        for i in atom_selected:
            if i.isdigit():
                atom_list_append(int(i))
            else:
                if '-' in i:
                    infor = i.strip().split('-')
                    n_start = int(infor[0])
                    if infor[1].isdigit():
                        n_end = int(i.split('-')[1])
                    else: # for the case: 18-, from 18 to the end.
                        n_end = total_atoms - 1
                    for m in range(n_start, n_end + 1):
                        atom_list_append(m)
                else:
                    for k, v in dict_car2.items():
                        if i == k.split('-')[0]:
                            for ele in v:
                                atom_list_append(ele)
        return atom_list

    atom_selected = []
    if isinstance(atom_s, str):
        atom_selected.append(atom_s)
    else:
        atom_selected.extend(atom_s)
    
    atom_list = get_atom_selected(atom_selected)
    return atom_list

def get_selected_lines(lines, atom_list):
    '''This function returns four parts:
        1) the ele_list: ['C', 'H', 'O'];
        2) the ene_name: [10,  12,   12];
        3) the coordinates: ['x1 y1 z1 T T T\n', 'x2 y2 z2 T T T\n', ...]
        4) the ele, cordinates: [ ['C', 'x1 y1 z1 T T T\n'], ['C', 'x2 y2 z2 T T T\n'], ... ]
    '''
    atom_ele_list = []            
    dict_car1, dict_car2 = get_dicts(lines) 
    for i in atom_list:  
        ele_name = get_ele_name(lines, i)
        atom_ele_list.append(ele_name)           
    
    coord_list = get_intact_molecule(lines, atom_list, atom_list[0])
    coord_dict = dict(zip(atom_list, coord_list))
    dict_num_ele = dict(zip(atom_list, atom_ele_list)) # {34:'H'}
    
    ele_num = []
    line_atoms = []
    coord_s = []
    
    ele_list = list(set(atom_ele_list))    # remove the duplicated elements
    for ele in ele_list:
        list_ele = []
        for k, v in dict_num_ele.items():
            if v == ele:
                list_ele.append(k)
                line = '%s T T T \n ' %(' '.join([str(m) for m in  coord_dict.get(k)]))
                line_atoms.append(line)
                coord_s.append([ele, line])
        ele_num.append(len(list_ele))
    return ele_list, ele_num, line_atoms, coord_s

def delete_one_atom(lines, atom_delete):
    '''Delte only one atom from the lines:
        1) lines are the data from CONTCAR or POSCAR; 
        2) atom_delete is the atom sequence in the original file.
        3) the output is the lines that can be used to write a now POSCAR.
        ''' 
    dict_car1, dict_car2 = get_dicts(lines)
    ele_name  = lines[5].strip().split()
    lines_deleted = lines[:]

    ## Update the element and number parts in POSCAR file
    deleted_ele = 'A-1000'
    num_deleted = 1000
    for k, v in dict_car2.items():
        if atom_delete in v:
            if dict_car1.get(k) == 1 :
                deleted_ele = k
                num_deleted = int(deleted_ele.split('-')[1])
                del dict_car1[k]
                del ele_name[num_deleted-1]   ## Do not use ele_name.remove(ele) method:  C:2, O:3, H:6, O:1, if we delete the last O and use list.remove method, the second one will be deleted.  
            else: 
                dict_car1[k] = dict_car1.get(k) - 1
              
    lines_deleted[5] = ' '.join(ele_name) + '\n' 
    
    line_num = ''
    for num, ele in enumerate(ele_name):
        if num >= num_deleted-1:   
            '''
            C  H  O N P 
            10 29 1 2 8 
            dict_car1 = {'C-1':10, 'H-2':29, 'O-3':1, 'N-4':2, 'P-5':8}
            if we delete the O atom, element list will be : C H N P
            the sequence number of N in the list will be 3. 
            So the key for N atom is 'N-3' now; but in dict_car1, the key for N is still 'N-4'.
            To avoid this case: we first get the seuqence number of deleted elment O, here is 3:
            In the new element list, if the element after O, the sequence number will + 1 to get the right key in dict_car1.    
            num + 2 = num + 1 + 1, the first 1 is to convert the python default start number 0 to 1, the sencond + 1 is described above. 
            '''   
            k = ele + '-' + str(num+2)
        else:
            k = ele + '-' + str(num+1)
        line_num = line_num + '  ' + str(dict_car1.get(k))
    line_num = line_num + '\n'
    lines_deleted[6] = line_num  

    # Delete the coordinate part.
    '''If you use this function to delete namy atoms such as : 1 2 3 4 5, so delete the 5 first, then, 4, 3, 2, 1 '''
    del lines_deleted[atom_delete + _coord_start_line(lines_deleted)]
    
    return lines_deleted

def add_one_atom(lines, atom_add):
    '''lines  are lines from the file you want to copy to. 
    atom_add is a list: ['C', 'x y z T T T\n '] ''' 
    dict_car1, dict_car2 = get_dicts(lines)  
    ele_add, line_added = atom_add[:]  
    ele_name  = lines[5].strip().split() # ['C', 'H', ...]
    ele_num = [int(i) for i in lines[6].strip().split()] # [10, 12, ...]  
#    print(atom_add)
    is_in_or_not = False
    for k, v in dict_car1.items():
        if ele_add == k.split('-')[0]:
            is_in_or_not = True
        
    if  not is_in_or_not:
        lines[5] = '%s  %s\n ' %('  '.join(lines[5].strip().split()), ele_add)
        lines[6] = '%s  1\n ' %('  '.join(lines[6].strip().split()))
        lines.append(line_added)
        lines_add = lines
    else: 
        lines_add = []
        indice = ele_name.index(ele_add)  ## If there are two same elements in POSCAR like: Ti O C  H O, and we want to add another O to the POSCAR, the added atom will be after the first one.
        n_break   = sum(ele_num[0: indice+1]) + 8 + 1 
        ele_num[indice] = ele_num[indice] + 1
        lines[6] = '%s\n' %('  '.join([str(i) for i in ele_num]))
        lines_half_above  = lines[:n_break]
        lines_half_above.append(line_added)
        lines_half_below = lines[n_break:]
        lines_add.extend(lines_half_above)
        lines_add.extend(lines_half_below)
    return lines_add

def switch_atoms(lines, atom_1, atom_2):
    lines_s = lines[:]
    coord_start = _coord_start_line(lines)
    line_a1 = lines[atom_1 + coord_start]
    line_a2 = lines[atom_2 + coord_start]
    lines_s[atom_1 + coord_start] = line_a2
    lines_s[atom_2 + coord_start] = line_a1
    return lines_s

def get_vector_T(lines, A1, A2, A3, A4):
    coor_A1 = get_coordinate(lines, A1) 
    coor_A2 = get_coordinate(lines, A2) 
    coor_A3 = get_coordinate(lines, A3) 
    coor_A4 = get_coordinate(lines, A4) 
    
    vector_start = (coor_A1 +  coor_A2) / 2 
    vector_end    = (coor_A3  +  coor_A4)/2
    T = vector_end - vector_start
    return T

def move_one_atom(lines, atom, T):
    coord = get_coordinate(lines, atom)
    new_coord = coord + T
    return new_coord

def shift_atoms(lines, atom_list, T):
    coord_start = _coord_start_line(lines)
    for i in atom_list:
        print('Translate Atom %s-%s.' %(get_ele_name(lines, i), i))
        coord = list(str(k) for k in move_one_atom(lines, i, T))
        ft = lines[i + coord_start].rstrip().split()[3:]
        line_ele = coord + ft  
        lines[i + coord_start] = ' '.join(line_ele) + '\n' 
    return lines

def rotate_vector(axis, theta, v):
    """ 
    Return the rotation matrix associated with counterclockwise rotation about
    the given axis by theta radians.
    """
    axis = np.asarray(axis)
    axis = axis / math.sqrt(np.dot(axis, axis))
    a = math.cos(theta / 2.0)
    b, c, d = -axis * math.sin(theta / 2.0)
    aa, bb, cc, dd = a * a, b * b, c * c, d * d 
    bc, ad, ac, ab, bd, cd = b * c, a * d, a * c, a * b, b * d, c * d 
    eulerangles = np.array([[aa + bb - cc - dd, 2 * (bc + ad), 2 * (bd - ac)],
                     [2 * (bc - ad), aa + cc - bb - dd, 2 * (cd + ab)],
                     [2 * (bd + ac), 2 * (cd - ab), aa + dd - bb - cc]])

    new_v = np.dot(eulerangles, v)
    return new_v

def break_or_not(distance,threshold):
    distance = float(distance)
    threshold = float(threshold)
    status = None
    if distance >= threshold:
        status = 'Yes'
    else:
        status = 'No'
    return status


def get_pairs(a0, b):
    '''
a0 = [1,2,]
b = [1,2,3,4]
pairs = get_pairs(a,b)
print pairs

[[1, 1], [1, 2], [1, 3], [1, 4], [2, 2], [2, 3], [2, 4]]
    '''
    list_pair = []
    a = a0[:]
    count = len(a)
    while count > 0 :
        first = a[0]
        for j in b:
            pair = [first, j]
            pair.sort()
            if pair not in list_pair:
                list_pair.append(pair)
        del a[0]
        count = len(a)
    return  list_pair  

def bottom(file_in):
    """Move the lowest atom of a VASP structure to z = 0, in place.

    Uses ASE so files with or without selective dynamics are both handled
    (the former line-based version assumed a "Selective dynamics" line).
    """
    atoms = read(file_in, format='vasp')
    atoms.translate((0.0, 0.0, -atoms.positions[:, 2].min()))
    write(file_in, atoms, format='vasp', direct=False, vasp5=True)


def bm_fitting(file_in):
    '''a, E: lattice parameters and corresponding energies in data file:
        2.8664, -201.834
        2.8554, -2.1.812
        .....
        BM state equation: https://en.wikipedia.org/wiki/Birch%E2%80%93Murnaghan_equation_of_state
        fitting: https://docs.scipy.org/doc/numpy/reference/generated/numpy.polyfit.html
     '''       
    a, E  = np.loadtxt(file_in, usecols=(0,1), delimiter=',', unpack = True)	
    x  = (a)**(-2)
       
    c3, c2, c1, c0 = np.polyfit(x, E, 3)
    #print 'The fitted BM equation is:'
    #print ' y = %.4f * (x**3) + %.4f * (x**2) + %.4f * (x) + %.4f' %(c3,c2,c1,c0)

    # Get the results of c_1 + 2c_2x + 3c_3x^2 = 0 
    x1 = (math.sqrt(4*c2**2 - 12*c1*c3) - 2*c2)/(6*c3) 
    lp = 1/math.sqrt(x1)
    print('The final lattice parameter is: %s  ' %(lp) )


def make_molecule_whole(atoms, bond_scale=1.3):
    """Return a non-periodic copy of a gas molecule with PBC-split bonds rejoined.

    VASP wraps atoms into the cell, so a molecule near a cell face can come
    back split across the box.  IdealGasThermo then computes the moments of
    inertia (rotational entropy) of a geometry many Å wide.  Atoms are joined
    along bonds (ASE natural cutoffs x ``bond_scale``) starting from atom 0;
    atoms not reached through bonds are placed at their minimum-image
    position relative to atom 0.  Only meant for isolated molecules.
    """
    from ase.geometry import find_mic
    from ase.neighborlist import NeighborList, natural_cutoffs

    mol = atoms.copy()
    if len(mol) > 1 and mol.cell.rank == 3:
        mol.set_pbc(True)
        cutoffs = [r * bond_scale for r in natural_cutoffs(mol)]
        nl = NeighborList(cutoffs, self_interaction=False, bothways=True, skin=0.0)
        nl.update(mol)
        pos = mol.get_positions()
        cell = np.array(mol.cell)
        new = pos.copy()
        seen = {0}
        queue = [0]
        while queue:
            i = queue.pop()
            neighbors, offsets = nl.get_neighbors(i)
            for j, off in zip(neighbors, offsets):
                if j in seen:
                    continue
                new[j] = new[i] + pos[j] + off @ cell - pos[i]
                seen.add(j)
                queue.append(j)
        for j in range(len(mol)):
            if j not in seen:
                vec, _ = find_mic(pos[j] - pos[0], cell, pbc=True)
                new[j] = new[0] + vec
        mol.set_positions(new)
    mol.set_pbc(False)
    return mol
