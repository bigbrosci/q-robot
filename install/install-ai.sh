#!/usr/bin/env bash
# Cloud AI assistant (Claude) for a Linux/macOS checkout: install the official anthropic SDK
# for the Python that runs p4vasp.
#   bash install/install-ai.sh        -> .ai-packages/pyX.Y (found by p4vasp at start)
# pip --target works with Homebrew or system Python that refuse a plain pip install (PEP 668).
# The local assistant (Ollama) and AI pre-relax need nothing from this script
# (force fields: bash install/install-mlip.sh mace|fairchem).
set -euo pipefail
ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"

# Same Python as bin/p4v.sh; set PYTHON=... if you start p4vasp with another one.
if [[ -z "${PYTHON:-}" ]]; then
    if [[ -x "$ROOT/.venv-macos/bin/python3" ]]; then
        PYTHON="$ROOT/.venv-macos/bin/python3"
    elif [[ -x /usr/bin/python3 ]]; then
        PYTHON=/usr/bin/python3
    else
        PYTHON=python3
    fi
fi
TAG="$("$PYTHON" -c 'import sys; print("py%d.%d" % sys.version_info[:2])')"
DEST="$ROOT/.ai-packages/$TAG"
printf 'Python: %s (%s)\nInstalling into: %s\n' "$PYTHON" "$TAG" "$DEST"
"$PYTHON" -m pip install --upgrade --target "$DEST" -r "$ROOT/install/ai-requirements.txt"
P4VASP_HOME="$ROOT" PYTHONPATH="$ROOT/lib" "$PYTHON" -c '
from p4vasp.ai import sdk
sdk.use_installed()
import anthropic
print("anthropic %s: OK" % anthropic.__version__)'
cat <<'MSG'

Cloud assistant ready. Restart p4vasp, then in the AI assistant choose "Cloud: Claude".
Sign in once with `ant auth login` (recommended) or set ANTHROPIC_API_KEY,
or put the key in ~/.p4vasp/anthropic_api_key (chmod 600). p4vasp never shows the key.
MSG
