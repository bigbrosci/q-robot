#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Vibrational entropy and zero-point energy from a VASP frequency OUTCAR.

Originally written by Qiang Li (ICIQ, 2018-2019).

Only vibrations are considered (harmonic oscillator); there is no electronic
contribution and translations/rotations of surface species are not treated.
Ref: Atkins' Physical Chemistry, 10th ed., vibrational contribution, p. 642.

Usage:
    entropy.py [TEMPERATURE_K] [-i OUTCAR] [--gas]

``--gas`` drops the six lowest real modes (translations and rotations of a
nonlinear molecule) before computing the vibrational entropy.
"""

import sys
from pathlib import Path

repo_root = Path(__file__).resolve().parent.parent
if str(repo_root) not in sys.path:
    sys.path.insert(0, str(repo_root))

from actions_py.bootstrap import ensure_repo_root

ensure_repo_root()

import argparse
import math

from scipy import constants as con

from brain.outcar import get_incar, get_vibrational_modes

FREQ_IBRION = {"5", "6", "7", "8"}
J_PER_MOL_TO_EV = 1.0 / (1000.0 * 96.485)  # J/mol -> eV (kJ/mol per eV = 96.485)


def mode_entropy(wavenumber_cm: float, temperature: float) -> float:
    """Molar vibrational entropy (J mol-1 K-1) of one harmonic mode."""
    x = con.h * wavenumber_cm * 100.0 * con.c / (con.k * temperature)
    return con.R * (x / math.expm1(x) - math.log(-math.expm1(-x)))


def vibrational_entropy(wavenumbers, temperature):
    """Return (S in eV/K, T*S in eV)."""
    s_ev = sum(mode_entropy(nu, temperature) for nu in wavenumbers) * J_PER_MOL_TO_EV
    return s_ev, temperature * s_ev


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("temperature", nargs="?", type=float, default=298.15, help="Temperature in K (default: 298.15)")
    parser.add_argument("-i", "--input", default="OUTCAR", help="Frequency OUTCAR (default: OUTCAR)")
    parser.add_argument("--gas", action="store_true", help="Drop the six lowest real modes (nonlinear gas molecule)")
    args = parser.parse_args(argv)

    if args.temperature <= 0:
        parser.error("temperature must be positive")
    if not Path(args.input).is_file():
        print(f"OUTCAR not found: {args.input}", file=sys.stderr)
        return 1
    if get_incar(args.input).get("IBRION") not in FREQ_IBRION:
        print("This is not a frequency calculation (IBRION not in 5-8).", file=sys.stderr)
        return 1

    real = [mode for mode in get_vibrational_modes(args.input) if not mode.imaginary]
    if not real:
        print("No real vibrational modes found.", file=sys.stderr)
        return 1
    e_zpe = sum(mode.energy_mev for mode in real) / 2000.0
    wavenumbers = sorted(mode.wavenumber_cm for mode in real)
    if args.gas:
        wavenumbers = wavenumbers[6:]
    s_ev, ts = vibrational_entropy(wavenumbers, args.temperature)
    print("Temperature (K):\t%s\tS (eV/K):\t%6.7f\tTS (eV):\t%6.4f \tE_ZPE (eV):\t%6.4f"
          % (args.temperature, s_ev, ts, e_zpe))
    return 0


if __name__ == "__main__":
    sys.exit(main())
