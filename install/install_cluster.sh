#!/usr/bin/env bash
# Standard-library cluster setup. No desktop environment or sudo required.
set -euo pipefail
root="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
archive="${QROBOT_POTCAR_ARCHIVE:-}"
if [[ $# -eq 2 && $1 == --archive ]]; then
    archive=$2
elif [[ $# -ne 0 ]]; then
    echo "Usage: bash install/install_cluster.sh [--archive /path/to/potcars.tar.gz]" >&2
    exit 2
elif [[ -z "$archive" && -f "$root/cluster/files/potcars.tar.gz" ]]; then
    archive="$root/cluster/files/potcars.tar.gz"
fi
python3 -S "$root/install/cluster_potcars.py" "$archive"
python3 -S "$root/bin/q-robot" show pp >/dev/null
mkdir -p "$HOME/.local/bin"
for name in qr q-robot pp.py; do
    target="$HOME/.local/bin/$name"
    if [[ -e "$target" || -L "$target" ]]; then
        if [[ ! "$target" -ef "$root/bin/$name" ]]; then
            echo "Kept existing $target. Use $root/bin/$name for Q-Robot." >&2
        fi
    else
        ln -s "$root/bin/$name" "$target"
    fi
done
echo 'Ensure ~/.local/bin is on PATH. Set your library with qr pp --library PATH.'
