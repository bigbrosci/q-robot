#!/usr/bin/env bash 
# ZPE (eV) = sum(real-mode energies in meV) / 2000.  Only the first complete
# mode list is used: NWRITE=3 prints it twice, and the old sum double counted.
outcar="${1:-OUTCAR}"
awk '/ f  =/ { if ($1 == 1 && n > 0) exit; s += $10; n++ }
     END { if (n == 0) { print "No real modes found" > "/dev/stderr"; exit 1 }
           printf "%.3f\n", s / 2000 }' "$outcar"

