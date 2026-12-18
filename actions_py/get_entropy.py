#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Gas-phase ZPE/TS and the Campbell-Sellers estimate of adsorbate entropy.

Originally written by Qiang Li (2022).

References:
  1) https://janaf.nist.gov/tables/H-083.html (database)
  2) https://wiki.fysik.dtu.dk/ase/ase/thermochemistry/thermochemistry.html
  3) Campbell & Sellers, J. Am. Chem. Soc. 2012, 134, 18109-18115:
         S_ads = 0.70 * S_gas - 3.3 R
     (R expressed per molecule, i.e. k_B, when S is in eV/K.)

Layout: ./OUTCAR (electronic energy) and ./freq/{POSCAR,OUTCAR}.
Defaults describe NH3 (nonlinear, symmetry number 3, spin 0); change them
with the options for other molecules.

Usage:
    get_entropy.py [--temperature 298.15] [--pressure 101325]
                   [--geometry nonlinear] [--symmetry 3] [--spin 0]
"""

import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parent.parent
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))

from actions_py.bootstrap import ensure_repo_root

ensure_repo_root()

import argparse

from ase.io import read
from ase.thermochemistry import IdealGasThermo
from ase.units import kB

from brain.lattice import make_molecule_whole
from brain.outcar import get_energy, get_vibrational_modes

CS_SLOPE = 0.70
CS_INTERCEPT_R = 3.3


def campbell_sellers_entropy(s_gas_ev_per_k: float) -> float:
    """Adsorbate entropy (eV/K) from the gas entropy (eV/K)."""
    return CS_SLOPE * s_gas_ev_per_k - CS_INTERCEPT_R * kB


def get_gas_ads_TS(temperature=298.15, pressure=101325.0, geometry="nonlinear",
                   symmetry=3, spin=0, calc_dir="."):
    """Return (ZPE, T*S_gas, T*S_ads) in eV for the gas in ``calc_dir``."""
    calc = Path(calc_dir)
    potentialenergy = get_energy(calc / "OUTCAR")
    model = make_molecule_whole(read(calc / "freq" / "POSCAR"))
    # ASE keeps the highest 3N-6 (3N-5) energies, discarding the
    # translations and rotations.  Imaginary modes are excluded here.
    vib_energies = [mode.energy_mev / 1000.0
                    for mode in get_vibrational_modes(calc / "freq" / "OUTCAR")
                    if not mode.imaginary]
    thermo = IdealGasThermo(vib_energies=vib_energies,
                            potentialenergy=potentialenergy,
                            atoms=model,
                            geometry=geometry,
                            symmetrynumber=symmetry, spin=spin)
    zpe = thermo.get_ZPE_correction()
    s_gas = thermo.get_entropy(temperature=temperature, pressure=pressure, verbose=False)
    return zpe, temperature * s_gas, temperature * campbell_sellers_entropy(s_gas)


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--temperature", type=float, default=298.15)
    parser.add_argument("--pressure", type=float, default=101325.0, help="Pa")
    parser.add_argument("--geometry", choices=("monatomic", "linear", "nonlinear"), default="nonlinear")
    parser.add_argument("--symmetry", type=int, default=3, help="Rotational symmetry number (default: 3, NH3)")
    parser.add_argument("--spin", type=float, default=0)
    args = parser.parse_args(argv)

    zpe, ts_gas, ts_ads = get_gas_ads_TS(args.temperature, args.pressure, args.geometry,
                                         args.symmetry, args.spin)
    print(f"T = {args.temperature} K, P = {args.pressure} Pa")
    print(f"ZPE (eV):        {zpe:.6f}")
    print(f"T*S_gas (eV):    {ts_gas:.6f}")
    print(f"T*S_ads (eV):    {ts_ads:.6f}   (Campbell-Sellers: 0.70 S_gas - 3.3 k_B)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
