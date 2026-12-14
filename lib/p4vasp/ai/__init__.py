"""AI assistant interface for p4vasp: V2 (GTK4, user request 2026-12-13) and 1.x (GTK3, since 1.3.0).

Provider-neutral: a cloud provider (Claude through the official ``anthropic`` SDK) and a
local provider (Ollama, standard library HTTP only) share one tool registry and one
confirmation rule.  The GUI only talks to :class:`Assistant`.

Layers:
  settings.py   what the user chose (provider, model, local URL); off by default
  tools.py      functions the model may call; read-only ones run directly, ones that
                change files need the user's confirmation first
  providers.py  one class per backend, each running its own tool-call loop
  assistant.py  the object the GUI holds: ask(text) -> Reply

Nothing here imports GTK, so it can be tested and used headless.
"""
from p4vasp.ai.assistant import Assistant, Reply  # noqa: F401
from p4vasp.ai.settings import AISettings  # noqa: F401
