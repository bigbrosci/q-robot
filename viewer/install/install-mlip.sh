#!/usr/bin/env bash
# Optional machine-learned force fields for `p4v relax`, one environment per back end:
#   bash install/install-mlip.sh mace       -> .venv-mace      (MACE foundation models, MIT licence)
#   bash install/install-mlip.sh fairchem   -> .venv-fairchem  (Meta FAIR Chemistry UMA; gated weights)
# MACE and fairchem pin different e3nn/torch versions, so they cannot share one environment.
# Add --cpu to install the CPU-only PyTorch build (much smaller download; no NVIDIA GPU use).
# Several GB on disk with the default (CUDA) PyTorch. Legacy and science environments are untouched.
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
BACKEND="${1:-}"
CPU="${2:-}"
case "$BACKEND" in
  mace) PACKAGES=(mace-torch ase) ;;
  fairchem) PACKAGES=(fairchem-core ase) ;;
  *) echo "Usage: bash install/install-mlip.sh mace|fairchem [--cpu]" >&2; exit 2 ;;
esac
if [[ -n "$CPU" && "$CPU" != "--cpu" ]]; then
  echo "Unknown option: $CPU (only --cpu)" >&2; exit 2
fi
BOOTSTRAP_PYTHON="${PYTHON:-python3}"
"$BOOTSTRAP_PYTHON" -c 'import sys; sys.exit("MLIP environments require Python >=3.10. Set PYTHON=/path/to/python3.") if sys.version_info < (3, 10) else None'
"$BOOTSTRAP_PYTHON" -c 'import ensurepip' 2>/dev/null || {
  echo "$BOOTSTRAP_PYTHON cannot create virtual environments (no ensurepip)." >&2
  echo "Install python3-venv (sudo apt install python3-venv) or use another Python, e.g. PYTHON=~/anaconda3/bin/python3" >&2
  exit 1
}
# If pip finds no PyTorch wheel for this Python, rerun with an older one: PYTHON=python3.12 bash install/install-mlip.sh ...
VENV="$ROOT/.venv-$BACKEND"
"$BOOTSTRAP_PYTHON" -m venv "$VENV"
"$VENV/bin/python" -m pip install --upgrade pip
EXTRA=()
if [[ "$CPU" == "--cpu" && "$(uname -s)" == Darwin ]]; then
  echo "macOS PyTorch wheels are already CPU/Apple-GPU builds; ignoring --cpu." >&2
  CPU=""
fi
if [[ "$CPU" == "--cpu" ]]; then
  # One resolve with the CPU index: back ends pin exact torch versions (fairchem: torch==X), and a
  # separate CPU torch install would be replaced by the CUDA build. X+cpu satisfies ==X and sorts higher.
  EXTRA=(--extra-index-url https://download.pytorch.org/whl/cpu)
fi
"$VENV/bin/python" -m pip install "${EXTRA[@]}" torch "${PACKAGES[@]}"
if [[ "$CPU" == "--cpu" ]]; then
  "$VENV/bin/python" -c 'import sys, torch; sys.exit(0 if "+cpu" in torch.__version__ else "Expected a CPU torch build, got "+torch.__version__)'
fi
"$VENV/bin/python" -m pip check || echo "Warning: pip check reported conflicts (see above)." >&2
"$VENV/bin/python" -I "$ROOT/bin/mlip_relax.py" --help > /dev/null
printf '\n%s environment ready: %s\n' "$BACKEND" "$VENV/bin/python"
if [[ "$BACKEND" == fairchem ]]; then
  printf 'UMA weights are gated: accept the licence at https://huggingface.co/facebook/UMA,\n'
  printf 'then log in once: %s/bin/hf auth login\n' "$VENV"
fi
printf 'Try: p4v relax POSCAR --model %s\n' "$([[ $BACKEND == mace ]] && echo mace-mp-medium || echo 'uma-s-1p1 --task oc20')"
