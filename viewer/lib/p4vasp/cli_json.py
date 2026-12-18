"""The --json envelope shared by p4v commands (schema p4vasp-cli/1).

One JSON object on stdout:
  {"schema": "p4vasp-cli/1", "command": ..., "ok": true|false, "result": {...} | null,
   "files": [absolute paths written], "warnings": [...], "error": "..." (only when ok is false)}
Numbers stay numbers (units in key names), missing values are null. bin/vasp_tools.py keeps a
copy of this envelope because it runs isolated (python -I). Standard library only.
"""
import json
import math
from pathlib import Path

SCHEMA = 'p4vasp-cli/1'


def clean(value):
    if isinstance(value, float): return value if math.isfinite(value) else None
    if isinstance(value, dict): return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [clean(v) for v in value]
    if isinstance(value, Path): return str(value)
    if hasattr(value, 'item') and not isinstance(value, (str, bytes)): return clean(value.item())
    return value


def envelope(command, result=None, error=None, files=(), warnings=()):
    data = dict(schema=SCHEMA, command=command, ok=error is None, result=result,
                files=[str(Path(f).resolve()) for f in files], warnings=list(warnings))
    if error is not None: data['error'] = str(error)
    return json.dumps(clean(data), ensure_ascii=False, allow_nan=False)


def emit(command, result=None, error=None, files=(), warnings=()):
    print(envelope(command, result, error, files, warnings))
