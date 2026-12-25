"""Explicit command inventory. Never import individual scripts during discovery."""

from .registry import ACTION_REGISTRY, BASE_DIR, CONFIRM

ROOT = BASE_DIR.parent


def catalog():
    """Return JSON-ready records without loading any scientific dependencies."""
    commands = {}
    for name, record in ACTION_REGISTRY.items():
        info = dict(record)
        info.update(name=name, script=str(record["script"].relative_to(ROOT)),
                    requires_confirm=name in CONFIRM)
        prefix = f"python {name}.py"
        usage = record["usage"]
        args = (usage[len(prefix):] if usage.startswith(prefix) else usage).strip()
        prefix = "qr " + ("--confirm " if name in CONFIRM else "")
        info["usage"] = (prefix + name + " " + args).rstrip()
        commands[name] = info
    return dict(sorted(commands.items()))
