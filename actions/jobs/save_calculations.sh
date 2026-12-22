#!/usr/bin/env bash
# Save the current VASP outputs with a numeric suffix before a restart:
#   save_calculations.sh [N]
# moves CONTCAR POSCAR OUTCAR DOSCAR XDATCAR OSZICAR vasprun.xml to FILE-N
# (N defaults to the number of OUTCAR* files) and copies CONTCAR-N to POSCAR.
#
# Safety (used unattended by autocheck.sh):
#   - refuses to run if any FILE-N already exists (no silent overwrite);
#   - files that do not exist are skipped instead of aborting halfway;
#   - an empty CONTCAR-N is never copied over POSCAR: POSCAR is restored from
#     POSCAR-N instead, so a job killed before its first ionic step restarts
#     from its original geometry.
set -euo pipefail

files=(CONTCAR POSCAR OUTCAR DOSCAR XDATCAR OSZICAR vasprun.xml)

if (( $# > 1 )) || [[ $# == 1 && ! $1 =~ ^[1-9][0-9]*$ ]]; then
    echo "Usage: save_calculations.sh [positive integer]" >&2
    exit 2
elif [ $# -eq 1 ]; then
    num=$1
else
    shopt -s nullglob
    outputs=(OUTCAR*)
    num=${#outputs[@]}
fi
if [ -z "$num" ] || [ "$num" = "0" ]; then
    echo "save_calculations.sh: no OUTCAR found; nothing to save." >&2
    exit 1
fi

for f in "${files[@]}"; do
    if [[ -L "$f" || ( -e "$f" && ! -f "$f" ) ]]; then
        echo "save_calculations.sh: expected a regular file for $f." >&2
        exit 1
    fi
    if [[ -e "$f-$num" || -L "$f-$num" ]]; then
        echo "save_calculations.sh: $f-$num already exists; refusing to overwrite." >&2
        exit 1
    fi
done

if [[ ! -s POSCAR && ! -s CONTCAR ]]; then
    echo "save_calculations.sh: no nonempty restart geometry." >&2
    exit 1
fi

for f in "${files[@]}"; do
    if [[ -f "$f" ]]; then
        mv -n -- "$f" "$f-$num"
        if [[ -e "$f" ]]; then
            echo "save_calculations.sh: move refused for $f." >&2
            exit 1
        fi
    fi
done

if [ -s "CONTCAR-$num" ]; then
    cp -- "CONTCAR-$num" POSCAR
elif [ -s "POSCAR-$num" ]; then
    echo "save_calculations.sh: CONTCAR-$num is empty or missing; restoring POSCAR from POSCAR-$num." >&2
    cp -- "POSCAR-$num" POSCAR
else
    echo "save_calculations.sh: no usable CONTCAR-$num or POSCAR-$num; POSCAR not written." >&2
    exit 1
fi
