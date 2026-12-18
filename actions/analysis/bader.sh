#!/usr/bin/env bash
set -euo pipefail
if (( $# > 1 )) || [[ $# == 1 && $1 != --cleanup ]]; then
    echo "Usage: bader.sh [--cleanup]" >&2
    exit 2
fi
if [[ -e CHGCAR_sum || -L CHGCAR_sum ]]; then
    echo 'CHGCAR_sum already exists. Move it before starting a new analysis.' >&2
    exit 1
fi
for file in AECCAR0 AECCAR2 CHGCAR; do
    [[ -s "$file" ]] || { echo "Missing or empty $file" >&2; exit 1; }
done
chgsum.pl AECCAR0 AECCAR2
[[ -s CHGCAR_sum ]] || { echo "No reference charge density produced." >&2; exit 1; }
"${BADER_BIN:-bader}" CHGCAR -ref CHGCAR_sum
if [[ ${1:-} == --cleanup ]]; then
    rm -- CHGCAR_sum
fi
