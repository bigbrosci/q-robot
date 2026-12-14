"""Functions the AI model may call, shared by every provider.

Each tool has a JSON schema (strict: no extra keys).  ``changes_files`` tools never run
without the user's confirmation; the GUI supplies ``confirm(tool, arguments) -> bool``.
Paths are confined to the calculation folder the assistant was opened on, and POTCAR is
never read (licensed pseudopotentials stay on the machine).
"""
from dataclasses import dataclass
import json
from pathlib import Path
from typing import Callable

READABLE = ('INCAR', 'KPOINTS', 'POSCAR', 'CONTCAR', 'OUTCAR', 'OSZICAR', 'vasprun.xml')
MAX_CHARS = 20000


class ToolError(Exception):
    """Reported back to the model as an error result, never raised to the GUI."""


@dataclass
class Tool:
    name: str
    description: str
    input_schema: dict
    run: Callable
    changes_files: bool = False


def _schema(properties, required):
    return {'type': 'object', 'properties': properties, 'required': list(required),
            'additionalProperties': False}


class ToolBox:
    """The tools for one calculation folder."""

    def __init__(self, folder):
        self.folder = Path(folder).resolve()
        self.tools = {tool.name: tool for tool in (
            Tool('list_calculation_files',
                 'List the VASP files in the open calculation folder (names and sizes).',
                 _schema({}, ()), self.list_files),
            Tool('read_vasp_file',
                 'Read a VASP text file from the calculation folder. Long files return their '
                 'last part. POTCAR cannot be read.',
                 _schema({'name': {'type': 'string', 'enum': list(READABLE)}}, ('name',)),
                 self.read_file),
            Tool('set_incar_tag',
                 'Set one INCAR tag to a value, or remove it with an empty value. The user '
                 'is asked to confirm before INCAR changes.',
                 _schema({'tag': {'type': 'string'}, 'value': {'type': 'string'},
                          'reason': {'type': 'string'}}, ('tag', 'value', 'reason')),
                 self.set_incar_tag, changes_files=True),
        )}

    def definitions(self):
        return list(self.tools.values())

    def call(self, name, arguments, confirm):
        """Run a tool; returns (text, is_error).  Unknown tools and bad input are errors."""
        tool = self.tools.get(name)
        if tool is None:
            return 'Unknown tool: %s' % name, True
        if not isinstance(arguments, dict):
            return 'Arguments must be a JSON object.', True
        extra = set(arguments)-set(tool.input_schema['properties'])
        missing = set(tool.input_schema['required'])-set(arguments)
        if extra or missing:
            return 'Invalid arguments (missing %s, unexpected %s).' % (sorted(missing), sorted(extra)), True
        if tool.changes_files and not confirm(tool, arguments):
            return 'The user declined this change. Do not retry it unless they ask.', False
        try:
            return tool.run(**arguments), False
        except ToolError as error:
            return str(error), True

    # Tool implementations ---------------------------------------------------------
    def _path(self, name):
        if name not in READABLE and name != 'INCAR':
            raise ToolError('Not an allowed file: %s' % name)
        path = (self.folder/name).resolve()
        if path.parent != self.folder:
            raise ToolError('Outside the calculation folder.')
        return path

    def list_files(self):
        rows = [{'name': p.name, 'bytes': p.stat().st_size}
                for p in sorted(self.folder.iterdir()) if p.is_file() and p.name in READABLE]
        return json.dumps({'folder': self.folder.name, 'files': rows})

    def read_file(self, name):
        path = self._path(name)
        if not path.is_file():
            raise ToolError('%s does not exist in this folder.' % name)
        text = path.read_text(encoding='utf-8', errors='replace')
        if len(text) > MAX_CHARS:
            text = '[first %d characters omitted]\n' % (len(text)-MAX_CHARS) + text[-MAX_CHARS:]
        return text

    def set_incar_tag(self, tag, value, reason):
        tag = tag.strip().upper()
        if not tag.isidentifier():
            raise ToolError('Not a valid INCAR tag: %r' % tag)
        path = self._path('INCAR')
        lines = path.read_text(encoding='utf-8').splitlines() if path.is_file() else []
        if path.is_file():  # one backup per change, next to INCAR
            path.with_name('INCAR.before-ai').write_text('\n'.join(lines)+'\n', encoding='utf-8')
        kept = [line for line in lines if line.split('=', 1)[0].strip().upper() != tag]
        if value.strip():
            kept.append('%s = %s' % (tag, value.strip()))
        path.write_text('\n'.join(kept)+'\n', encoding='utf-8')
        return 'INCAR updated: %s' % (('%s = %s' % (tag, value.strip())) if value.strip() else tag+' removed')
