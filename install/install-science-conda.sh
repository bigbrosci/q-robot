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
env_python() { "$CONDA" run -n "$ENV_NAME" python -c 'import sys; print(sys.executable)' 2>/dev/null | tail -n 1; }

PYTHON_PATH="$(env_python || true)"
if [[ -z "$PYTHON_PATH" || ! -x "$PYTHON_PATH" ]]; then
    echo "Creating conda environment '$ENV_NAME' (Python 3.12 from conda-forge)..."
    # conda-forge only: the Anaconda "defaults" channel can stop for a terms-of-service prompt.
    "$CONDA" create -y -n "$ENV_NAME" --override-channels -c conda-forge python=3.12 pip
    PYTHON_PATH="$(env_python)"
else
    echo "Using the existing conda environment '$ENV_NAME': $PYTHON_PATH"
fi
"$PYTHON_PATH" -c 'import sys; sys.exit("Python >=3.11 is required in the conda environment.") if sys.version_info < (3, 11) else None'
# The same pinned versions as .venv-science (install/science-requirements.txt).
"$PYTHON_PATH" -m pip install -r "$ROOT/install/science-requirements.txt"
"$PYTHON_PATH" -m pip check
"$PYTHON_PATH" "$ROOT/install/check-science.py"
printf '%s\n' "$PYTHON_PATH" > "$ROOT/.science-python"
printf '\nScience environment ready: conda environment %s (%s)\n' "$ENV_NAME" "$PYTHON_PATH"
printf 'p4vasp uses it through %s. Restart p4vasp to use it.\n' "$ROOT/.science-python"
