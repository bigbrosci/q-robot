#!/usr/bin/env bash
# Shared ASE/RDKit/pymatgen environment, independent of GTK/native extensions.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BOOTSTRAP_PYTHON="${PYTHON:-python3}"
"$BOOTSTRAP_PYTHON" -c 'import sys; sys.exit("Science environment requires Python >=3.11. Set PYTHON=/path/to/python3.") if sys.version_info < (3, 11) else None'
if "$BOOTSTRAP_PYTHON" -c 'import platform, sys; sys.exit(0 if sys.platform == "darwin" and platform.machine() == "x86_64" else 1)'; then
    # PyPI has no RDKit or pymatgen-core wheels for Intel Macs any more (2026-12-16); conda-forge has them.
    if bash "$ROOT/install/install-science-conda.sh" --find >/dev/null 2>&1; then
        echo 'Intel Mac Python: PyPI has no RDKit/pymatgen for it; using a conda environment instead.'
        exec bash "$ROOT/install/install-science-conda.sh"
    fi
    echo 'Intel Mac Python: PyPI has no RDKit or pymatgen wheels for this platform.' >&2
    echo 'Install Miniforge (https://github.com/conda-forge/miniforge), then run: bash install/install-science-conda.sh' >&2
    exit 5
fi
"$BOOTSTRAP_PYTHON" -m venv "$ROOT/.venv-science"
"$ROOT/.venv-science/bin/python" -m pip install -r "$ROOT/install/science-requirements.txt"
"$ROOT/.venv-science/bin/python" -m pip check
"$ROOT/.venv-science/bin/python" "$ROOT/install/check-science.py"
printf '\nScience environment ready: %s\n' "$ROOT/.venv-science/bin/python"
printf 'Restart p4vasp to use it. Legacy environments are preserved.\n'
