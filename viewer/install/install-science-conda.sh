#!/usr/bin/env bash
# Science environment (ASE, RDKit, pymatgen) as a conda environment, for systems with
# Anaconda / Miniconda / Miniforge (user request 2026-12-15). The GTK interface keeps its
# own Python; p4vasp finds this environment through the .science-python file.
#   bash install/install-science-conda.sh            # environment "p4vasp"
#   P4VASP_CONDA_ENV=name bash install/install-science-conda.sh
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
ENV_NAME="${P4VASP_CONDA_ENV:-p4vasp}"

find_conda() {
    local candidate
    for candidate in "${CONDA_EXE:-}" "$(command -v conda 2>/dev/null || true)" \
        "$HOME/anaconda3/bin/conda" "$HOME/miniconda3/bin/conda" "$HOME/miniforge3/bin/conda" \
        "$HOME/mambaforge/bin/conda" "/opt/anaconda3/bin/conda" "/opt/miniconda3/bin/conda" \
        "/opt/conda/bin/conda" "/opt/homebrew/anaconda3/bin/conda" "/usr/local/anaconda3/bin/conda"; do
        if [[ -n "$candidate" && -x "$candidate" ]]; then printf '%s\n' "$candidate"; return 0; fi
    done
    return 1
}

if [[ "${1:-}" == --find ]]; then find_conda; exit $?; fi
CONDA="$(find_conda)" || { echo 'conda was not found (Anaconda, Miniconda or Miniforge).' >&2; exit 3; }
echo "Using conda: $CONDA"
# The environment's Python, read from `conda env list --json` (its folder ends in /ENV_NAME);
# `conda run` is only a fallback: some conda versions print nothing from it (1.16.3 fix).
env_python() {
    local prefix candidate
    while IFS= read -r prefix; do
        [[ "${prefix##*/}" == "$ENV_NAME" ]] || continue
        for candidate in "$prefix/bin/python" "$prefix/python.exe"; do
            if [[ -x "$candidate" ]]; then printf '%s\n' "$candidate"; return 0; fi
        done
    done < <("$CONDA" env list --json 2>/dev/null | grep -o '"[^"]*"' | tr -d '"' | grep '/')
    candidate="$("$CONDA" run -n "$ENV_NAME" python -c 'import sys; print(sys.executable)' 2>/dev/null | tail -n 1 || true)"
    if [[ -n "$candidate" && -x "$candidate" ]]; then printf '%s\n' "$candidate"; return 0; fi
    return 1
}

PYTHON_PATH="$(env_python || true)"
if [[ -z "$PYTHON_PATH" || ! -x "$PYTHON_PATH" ]]; then
    echo "Creating conda environment '$ENV_NAME' (Python 3.12 from conda-forge)..."
    # conda-forge only: the Anaconda "defaults" channel can stop for a terms-of-service prompt.
    "$CONDA" create -y -n "$ENV_NAME" --override-channels -c conda-forge python=3.12 pip
    PYTHON_PATH="$(env_python || true)"
    if [[ -z "$PYTHON_PATH" ]]; then
        echo "The conda environment '$ENV_NAME' was created, but its Python was not found." >&2
        echo "Check with: $CONDA env list" >&2
        exit 4
    fi
else
    echo "Using the existing conda environment '$ENV_NAME': $PYTHON_PATH"
fi
"$PYTHON_PATH" -c 'import sys; sys.exit("Python >=3.11 is required in the conda environment.") if sys.version_info < (3, 11) else None'
if "$PYTHON_PATH" -c 'import platform, sys; sys.exit(0 if sys.platform == "darwin" and platform.machine() == "x86_64" else 1)'; then
    # Intel Mac (or Intel Python under Rosetta): PyPI has no RDKit or pymatgen-core wheels for it
    # any more (2026-12-16), but conda-forge still builds osx-64. ASE is pure Python, from pip.
    echo 'Intel Mac Python: installing RDKit and pymatgen from conda-forge (PyPI has no wheels for this platform).'
    "$CONDA" install -y -n "$ENV_NAME" --override-channels -c conda-forge rdkit "pymatgen=2026.10.24"
    "$PYTHON_PATH" -m pip install "$(grep -E '^ase==' "$ROOT/install/science-requirements.txt")"
else
    # The same pinned versions as .venv-science (install/science-requirements.txt).
    "$PYTHON_PATH" -m pip install -r "$ROOT/install/science-requirements.txt"
fi
"$PYTHON_PATH" -m pip check
"$PYTHON_PATH" "$ROOT/install/check-science.py"
printf '%s\n' "$PYTHON_PATH" > "$ROOT/.science-python"
printf '\nScience environment ready: conda environment %s (%s)\n' "$ENV_NAME" "$PYTHON_PATH"
printf 'p4vasp uses it through %s. Restart p4vasp to use it.\n' "$ROOT/.science-python"
