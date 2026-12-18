#!/usr/bin/env python3
# -*- coding: utf-8 -*-
import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parent.parent
brain_root = repo_root / "brain"
for candidate in (repo_root, brain_root):
    if str(candidate) not in sys.path:
        sys.path.insert(0, str(candidate))

from actions_py.bootstrap import ensure_repo_root

ensure_repo_root()

# Author : Qiang 
# 14-01-2019
import sys 
from lattice import * 

'''
step1: use two atom to definle the axis
step2: get the list for rotated atoms.
step3: find anchor atom to make the molecule intact, in other words, solving the 
periodic boundary condition problem.
step4: rotate the atoms in the list

Along the axis(atom_A, atom_B), rotate atoms by theta angle (in degree).
Command: rotate.py atom_A atom_B atom_1 atom_2 ... Angle    
For example: to rotate the C H O atoms 15 degree along the axis formed by No.2 and No.10 atoms.
rotate.py 2 10 C H O 15 
'''
def print_rotate():
    print('''Rotate atoms about the axis through atom_A and atom_B (0-based indices).
Command: rotate.py atom_A atom_B atom_1 atom_2 ... Angle
Example: rotate.py 2 10 C H O 15    (C, H and O atoms by 15 degrees)
Use the same atom twice (rotate.py 2 2 ...) to rotate about z through it.
POSCAR must use Cartesian coordinates; output: POSCAR_rotated''')


raw_infor = sys.argv[1:]
if len(raw_infor) < 4:
    print_rotate()
    sys.exit(1)
    
lines = read_car('POSCAR')[0]
infor = get_rotate_infor(lines, raw_infor)
lines_rotated = get_atoms_pbc_rot(lines, infor)
f_out = open('POSCAR_rotated', 'w')
for i in lines_rotated: 
    f_out.writelines(i) 
f_out.close()
print('\nThe output file is named as: POSCAR_rotated\n')
