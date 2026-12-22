#!/usr/bin/env bash
# Enter the working directory of one Slurm job in an interactive shell.
set -euo pipefail
if [[ $# != 1 || ! $1 =~ ^[0-9] ]]; then
    echo "Usage: ej.sh <job_ID>" >&2
    exit 1
fi
job_info=$(scontrol show job "$1")
work_dir=
while IFS= read -r line; do
    if [[ $line =~ ^[[:space:]]*WorkDir=(/.*)$ ]]; then
        if [[ -n "$work_dir" ]]; then
            echo "Multiple working directories. Specify one job." >&2
            exit 2
        fi
        work_dir=${BASH_REMATCH[1]}
    fi
done <<< "$job_info"
if [[ ! -d "$work_dir" ]]; then
    echo "Working directory unavailable for job $1" >&2
    exit 2
fi
cd -- "$work_dir"
exec "$SHELL"
