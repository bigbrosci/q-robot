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

"""
Created on Sat Aug 31 08:14:11 2024
@author: lqlhz
"""

from ase.units import _hplanck, _k, _e, _c, _amu
from ase.io import read
from ase.thermochemistry import HarmonicThermo, IdealGasThermo
import numpy as np
from scipy.constants import h, c, e
from brain.lattice import make_molecule_whole
from brain.outcar import get_energy, get_vibrational_modes
import sys 

def wavenumber_to_ev(wavenumber_cm1):
    """ convert wavenumber from cm-1 to eV """
    conversion_factor = (h * c * 100) / e
    energy_ev = wavenumber_cm1 * conversion_factor
    return energy_ev

def get_energy_from_outcar(outcar_path):
    try:
        return get_energy(outcar_path)
    except ValueError:
        return None
    
def extract_wavenumbers_from_outcar(outcar_path):
    """Real wavenumbers (cm-1) from one mode block, floored at 100 cm-1.

    One complete block avoids the NWRITE=3 repeat without deleting
    degenerate modes (the former value-based deduplication did both).
    """
    wavenumbers = [mode.wavenumber_cm for mode in get_vibrational_modes(outcar_path)
                   if not mode.imaginary]
    # Low-frequency simplification policy of this script.
    return [max(nu, 100.0) for nu in wavenumbers]


### Calculate free energies of gas species"
def get_free_energies_species(species, T):  
    outcar = species+'/OUTCAR'
    outcar_freq = species+'/freq/OUTCAR'
    geom = read(species+'/CONTCAR')
    e = get_energy_from_outcar(outcar)
    wavenumbers = extract_wavenumbers_from_outcar(outcar_freq)
    modes = [wavenumber_to_ev(i) for i in wavenumbers]
    
    if species in ['NH_gas', 'CO_gas', 'H2_gas', 'N2_gas', 'O2_gas']:
        geometry = 'linear'
    elif species in ['N_gas', 'H_gas', 'O_gas']:
        geometry = 'monatomic'
    else:
        geometry = 'nonlinear'
        
    
    if species in ['H_gas', 'N_gas', 'NH_gas', 'NH-N_gas', 'NH2-NH_gas']:
        symmetrynumber = 1 
    elif species in ['H2_gas', 'N2_gas', 'NH2_gas', 'NH-NH_gas', 'NH2-N_gas', 'NH2-NH2_gas']:
        symmetrynumber = 2 
    elif species in ['NH3_gas']:        
        symmetrynumber = 3
    else: 
        symmetrynumber = 1 
        
    if species in ['N_gas']:
        spin = 1.5   # 3 unpaired electrons
    elif species in ['NH_gas']:
        spin = 1.0   
    elif species in ['NH2_gas', 'NH-N_gas', 'NH2-NH_gas']:
        spin = 0.5 
    else:
        spin = 0
        
    if 'gas' in species: ### Calculate free energies of gas species"
        thermo = IdealGasThermo(vib_energies = modes, potentialenergy = e, atoms = make_molecule_whole(geom),
                                geometry = geometry, symmetrynumber = symmetrynumber, spin = spin)
        P0 = 1e5 # [Pa]
        g0 = thermo.get_gibbs_energy(temperature = T, pressure = P0, verbose = False) # [eV]
       # S = thermo.get_entropy(temperature = T, pressure = P0, verbose = False)  # eV/K
    
    elif 'surf' in species: ### Calculate free energies of surface species"

        thermo = HarmonicThermo(vib_energies = modes, potentialenergy = e)
        g0 = thermo.get_helmholtz_energy(temperature = T, verbose = False) # [eV}
        #S = thermo.get_entropy(temperature = T, verbose = False)  
    else:
        raise ValueError(f"{species!r}: directory name must contain 'gas' or 'surf'")

    return g0

if __name__ == "__main__":
    if len(sys.argv) not in (2, 3):
        sys.exit("Usage: get_G_NxHy.py SPECIES_DIR [TEMPERATURE_K=400]")
    species = sys.argv[1].rstrip("/")
    temperature = float(sys.argv[2]) if len(sys.argv) == 3 else 400.0
    print(get_free_energies_species(species, temperature))

