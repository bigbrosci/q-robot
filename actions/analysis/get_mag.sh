#!/usr/bin/env bash
# Extract selected one-based rows from the last OUTCAR magnetization (x) block.
set -euo pipefail
if (( $# == 0 )); then
    echo 'Usage: get_mag.sh INDEX [INDEX ...] or get_mag.sh all' >&2
    exit 2
fi
structure=CONTCAR
[[ -s "$structure" ]] || structure=POSCAR
if [[ ! -s OUTCAR || ! -s "$structure" ]]; then
    echo 'Expected OUTCAR and a nonempty CONTCAR or POSCAR.' >&2
    exit 1
fi
count=$(awk 'NR == 7 {
    for (i=1; i<=NF; i++) {
        if ($i !~ /^[0-9]+$/) break
        n += $i
    }
    print n+0
    exit
}' "$structure")
if [[ ! "$count" =~ ^[1-9][0-9]*$ ]]; then
    echo 'Expected VASP atom counts on line 7.' >&2
    exit 1
fi
if [[ "$1" != all || $# != 1 ]]; then
    for index in "$@"; do
        if [[ ! "$index" =~ ^[1-9][0-9]*$ ]] || (( index > count )); then
            echo "Expected a row between 1 and $count or all." >&2
            exit 2
        fi
    done
fi
awk -v count="$count" -v targets="$*" '
    /magnetization \(x\)/ { active=1; table=0; n=0; next }
    active && /# of ion/ { table=1; next }
    active && table && $1 ~ /^[0-9]+$/ && $1 == n+1 { rows[++n]=$0; if (n == count) active=0; next }
    active && (n > 0 || (table && NF && $1 !~ /^---/)) { active=0 }
    END {
        if (n != count) {
            print "Missing or incomplete final magnetization block." > "/dev/stderr"
            exit 1
        }
        if (targets == "all") {
            for (i=1; i<=count; i++) print rows[i]
        } else {
            size=split(targets, indices, " ")
            for (i=1; i<=size; i++) print rows[indices[i]]
        }
    }
' OUTCAR
