#!/usr/bin/env bash
# Create an archive without deleting the original or replacing another backup.
set -euo pipefail
if [[ $# != 1 || -z ${1:-} ]]; then
    echo "Usage: bk.sh PATH" >&2
    exit 2
fi
input=${1%/}
base=$(basename -- "$input")
if [[ -z "$input" || "$base" == . || "$base" == .. || ! -e "$input" ]]; then
    echo "Expected an existing named file or directory." >&2
    exit 1
fi
parent=$(dirname -- "$input")
archive="$input.tar.gz"
tmp=$(mktemp "$archive.tmp.XXXXXXXX")
trap 'rm -f -- "$tmp"' EXIT
tar -czf "$tmp" -C "$parent" -- "$base"
if [[ -e "$archive" || -L "$archive" ]] || ! ln "$tmp" "$archive"; then
    echo "Cannot create $archive without overwriting an existing backup." >&2
    exit 1
fi
printf 'Created %s (source retained)\n' "$archive"
