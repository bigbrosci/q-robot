#!/usr/bin/env python3
import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parent.parent
brain_root = repo_root / "brain"
for candidate in (repo_root, brain_root):
    if str(candidate) not in sys.path:
        sys.path.insert(0, str(candidate))

from actions_py.bootstrap import ensure_repo_root

ensure_repo_root()

import csv
import json

import numpy as np
from ase import Atoms
from ase.io import read
from ase.neighborlist import NeighborList, natural_cutoffs

# Analysis-only script: the former plotting / scikit-learn / xgboost imports
# were unused and made it fail wherever those packages were absent.

def get_CN_GA(path, mult=0.9):
    atoms_in = read(path + '/POSCAR')
    filtered_atoms = [atom for atom in atoms_in if atom.symbol not in ['N', 'H']]
    # Create a new Atoms object with only 'Ru'
    atoms = Atoms(filtered_atoms)
    radii = natural_cutoffs(atoms, mult=mult)
    nl = NeighborList(radii, bothways=True, self_interaction=False)
    nl.update(atoms)
    CN_matrix = nl.get_connectivity_matrix(sparse=False)
    CN = CN_matrix.sum(axis=0)

    # Request 1: Get the connections of all atoms
    connections = {}
    for i in range(len(atoms)):
        connections[i] = list(np.where(CN_matrix[i])[0])

    # Request 2: Calculate the CN of the connected atoms
    cn_of_connected_atoms = {}
    for i in range(len(atoms)):
        connected_indices = connections[i]
        cn_of_connected_atoms[i] = [CN[j] for j in connected_indices]

    def number_to_letter(num):
        if num == 0:
            return '0'
        return chr(ord('a') + num - 1)

    def get_one_site_string(site):
        cn_values = sorted(cn_of_connected_atoms[site])
        if len(cn_values) < 13:
            cn_values += [0] * (13 - len(cn_values))  # Pad with zeros to 13 entries
        return ''.join(number_to_letter(num) for num in cn_values)

    def get_one_top_site(site):
        groups = []
        groups.append(get_one_site_string(site))
        surrounding_atoms = connections[site]
        for s_atom in surrounding_atoms:
            groups.append(get_one_site_string(s_atom))
        return groups

    def get_one_bridge_site(sites) :
        groups = []
        strings = [get_one_site_string(i) for i in sites]
        sorted_strings = sorted(strings)
        bri_site = '-'.join(sorted_strings)
        groups.append(bri_site)

        # Step 1: Extend all_atoms with atoms from connections at indices specified by sites
        all_atoms = []
        all_atoms.extend(connections[i] for i in sites)
        all_atoms = [item for sublist in all_atoms for item in sublist]

        surrounding_atoms = list(set(all_atoms))
        for i in sites:
            surrounding_atoms.remove(i)

        for s_atom in surrounding_atoms:
            groups.append(get_one_site_string(s_atom))
        return groups

    def get_one_hollow_site(sites) :
        groups = []
        strings = [get_one_site_string(i) for i in sites]
        sorted_strings = sorted(strings)
        hollow_site = '-'.join(sorted_strings)
        groups.append(hollow_site)

        # Step 1: Extend all_atoms with atoms from connections at indices specified by sites
        all_atoms = []
        all_atoms.extend(connections[i] for i in sites)

        # Step 2: Flatten the list of lists into a single list
        all_atoms = [item for sublist in all_atoms for item in sublist]

        # Step 3: Remove duplicates to get surrounding_atoms
        surrounding_atoms = list(set(all_atoms))

        for i in sites:
            surrounding_atoms.remove(i)
        for s_atom in surrounding_atoms:
            groups.append(get_one_site_string(s_atom))
        return groups

    # Exposed top sites (CN <= 9)
    exposed_top_sites = [i for i, cn in enumerate(CN) if cn <= 9]

    # Filter connections to only include exposed top sites
    exposed_connections = {i: [j for j in connections[i] if j in exposed_top_sites] for i in exposed_top_sites}

    # Bridge sites (pairs of connected exposed top sites)
    bridge_sites = []
    for i in exposed_top_sites:
        for j in exposed_connections[i]:
            if i < j:  # Ensure each pair is considered only once
                bridge_sites.append([i, j])

    # Hollow sites (triplets of closely connected exposed top sites)
    hollow_sites = []
    for i in exposed_top_sites:
        for j in exposed_connections[i]:
            for k in exposed_connections[j]:
                if i < j and j < k and i in exposed_connections[k]:  # Ensure each triplet is considered only once and forms a triangle
                    hollow_sites.append([i, j, k])

    GA_dict = {}
    for site in exposed_top_sites:
        key = site + 1
        GA_dict[key] = get_one_top_site(site)

    for sites in bridge_sites:
        key = '_'.join([str(i+1) for i in sites])
        GA_dict[key] = get_one_bridge_site(sites)

    for sites in hollow_sites:
        key = '_'.join([str(i+1) for i in sites])
        GA_dict[key] = get_one_hollow_site(sites)

    groups = []
    GA_file = path + '/GA_dict.txt'
    # Writing JSON data
    with open(GA_file, 'w') as f:
        json.dump(GA_dict, f)

    ## summarize and get all the groups
    for key, value in GA_dict.items():
        for group in value:
            groups.append(group)
    groups = list(set(groups))

    ### SAVE using csv
    header = ['site'] + groups

    # Prepare data for CSV
    csv_data = [header]
    for key, value in GA_dict.items():
        GA_num = [str(value.count(group)) for group in groups]
        row = [str(key)] + GA_num
        csv_data.append(row)

    # Save to CSV
    csv_filename = path + '/GA_matrix.csv'
    with open(csv_filename, mode='w', newline='') as file:
        writer = csv.writer(file)
        writer.writerows(csv_data)

    exposed_top_sites = [i + 1 for i in exposed_top_sites]
    return exposed_top_sites

if __name__ == "__main__":
    # Usage: get_top_sites.py [CALC_DIR=.]  (reads CALC_DIR/POSCAR; N and H are ignored)
    path = sys.argv[1] if len(sys.argv) > 1 else '.'
    print(get_CN_GA(path, mult=0.9))
