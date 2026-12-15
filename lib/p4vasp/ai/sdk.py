"""Find the cloud provider's ``anthropic`` package (optional dependency).

`bash install/install-ai.sh` installs it with ``pip install --target`` into
``<checkout>/.ai-packages/pyX.Y``.  That works with the Homebrew or system Python that
p4vasp runs on, which refuse a plain ``pip install`` (PEP 668).  The folder is per Python
version because pydantic-core and jiter are compiled for one version.  A copy installed in
the running Python itself (venv, conda, pip) is used first.  No GTK; importing this module
imports nothing heavy.
"""
import importlib.util
import sys
from pathlib import Path

INSTALL_COMMAND = 'bash install/install-ai.sh'


def package_dir(home=None):
    if home is None:
        import p4vasp
        home = p4vasp.p4vasp_home
    return Path(home)/'.ai-packages'/('py%d.%d' % sys.version_info[:2])


def use_installed(home=None):
    """Put the install-ai.sh folder on sys.path when the package is not importable otherwise."""
    if importlib.util.find_spec('anthropic') is not None:
        return False
    folder = package_dir(home)
    if not (folder/'anthropic').is_dir() or str(folder) in sys.path:
        return False
    # In front: the folder holds only anthropic and its newer dependencies (pydantic,
    # httpx, typing_extensions ...), which an older system copy must not shadow.
    sys.path.insert(0, str(folder))
    importlib.invalidate_caches()
    return True


def worker_command():
    """Windows package: the bundled model worker carries anthropic (see ai/worker_client.py)."""
    if not getattr(sys, 'frozen', False):
        return None
    from p4vasp.model_worker import bundled_worker
    worker = bundled_worker()
    return [str(worker), '--anthropic'] if worker is not None else None


def missing():
    """True when the cloud assistant has no anthropic: not importable and no model worker."""
    use_installed()
    return importlib.util.find_spec('anthropic') is None and worker_command() is None


MISSING = 'The cloud assistant needs the anthropic package. Install it with: %s'
NOT_PACKAGED = 'This package does not include the cloud assistant yet; use Local: Ollama.'  # model-worker folder missing


def missing_message(translate=str):
    """What the GUI shows when the package is missing; the GUI passes its tr()."""
    if getattr(sys, 'frozen', False):
        return translate(NOT_PACKAGED)
    return translate(MISSING) % INSTALL_COMMAND
