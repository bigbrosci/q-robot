#!/usr/bin/env python3
"""Average a VASP potential or charge density along one axis."""

import argparse
from datetime import datetime
import os
import sys

parser = argparse.ArgumentParser(description="Average a VASP potential along one axis.")
parser.add_argument("file")
parser.add_argument("axis", type=str.upper, choices=("X", "Y", "Z"))
args = parser.parse_args()
LOCPOTfile = args.file
direction = args.axis
if not os.path.isfile(LOCPOTfile):
    sys.exit(f"Input file {LOCPOTfile} was not found.")
from ase.calculators.vasp import VaspChargeDensity
import numpy as np

starttime = datetime.now()
filesuffix = "_%s" % direction

# Open geometry and density class objects
#-----------------------------------------
vasp_charge = VaspChargeDensity(filename = LOCPOTfile)
potl = vasp_charge.chg[-1]
atoms = vasp_charge.atoms[-1]
del vasp_charge

# For LOCPOT files we multiply by the volume to get back to eV
if 'LOCPOT' in LOCPOTfile:
    potl=potl*atoms.get_volume()

print("\nReading file: %s" % LOCPOTfile)
print("Performing average in %s direction" % direction)

# Read in lattice parameters and scale factor
#---------------------------------------------
cell = atoms.cell

# Find length of lattice vectors
#--------------------------------
latticelength = np.dot(cell, cell.T).diagonal()
latticelength = latticelength**0.5

# Read in potential data
#------------------------
ngridpts = np.array(potl.shape)
totgridpts = ngridpts.prod()
print( "Potential stored on a %dx%dx%d grid" % (ngridpts[0],ngridpts[1],ngridpts[2]))
print( "Total number of points is %d" % totgridpts)
print( "Reading potential data from file...")
sys.stdout.flush()
print("done.")

# Perform average
#-----------------
if direction=="X":
    idir = 0
    a = 1
    b = 2
elif direction=="Y":
    a = 0
    idir = 1
    b = 2
else:
    a = 0
    b = 1
    idir = 2
a = (idir+1)%3
b = (idir+2)%3
# At each point, sum over other two indices
average = np.zeros(ngridpts[idir],np.float64)
for ipt in range(ngridpts[idir]):
    if direction=="X":
        average[ipt] = potl[ipt,:,:].sum()
    elif direction=="Y":
        average[ipt] = potl[:,ipt,:].sum()
    else:
        average[ipt] = potl[:,:,ipt].sum()

if 'LOCPOT' in LOCPOTfile:
    # Scale by number of grid points in the plane.
    # The resulting unit will be eV.
    average /= ngridpts[a]*ngridpts[b]
else:
    # Scale by size of area element in the plane,
    # gives unit e/Ang. I.e. integrating the resulting
    # CHG_dir file should give the total charge.
    area = np.linalg.det([ (cell[a,a], cell[a,b] ),
                           (cell[b,a], cell[b,b])])
    dA = area/(ngridpts[a]*ngridpts[b])
    average *= dA

# Print out average
#-------------------
averagefile = LOCPOTfile + filesuffix
print("Writing averaged data to file %s..." % averagefile,)
sys.stdout.flush()
outputfile = open(averagefile,"w")
if 'LOCPOT' in LOCPOTfile:
    outputfile.write("#  Distance(Ang)     Potential(eV)\n")
else:
    outputfile.write("#  Distance(Ang)     Chg. density (e/Ang)\n")
xdiff = latticelength[idir]/float(ngridpts[idir])
for i in range(ngridpts[idir]):
    x = i*xdiff
    outputfile.write("%15.8g %15.8g\n" % (x,average[i]))
outputfile.close()
print( "done.")

runtime = datetime.now() - starttime
print( "\nEnd of calculation." )
print( "Program was running for %s seconds." % runtime)
