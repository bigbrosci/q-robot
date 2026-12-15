"""Functions the AI model may call, shared by every provider.

Three kinds: the calculation files (list, read, change INCAR), p4vasp's command-line
functions (ai/cli_tools.py: energies, structures, supercell, bulk, POTCAR, PNG, force-field
pre-relax), VASP inputs from a structure (ai/input_tools.py: analyze, presets, INCAR + KPOINTS
+ POTCAR) and, when the GUI passes an interface adapter, every function of the window
(ai/interface.py: find, open, read the window state).

Each tool has a JSON schema (strict: no extra keys).  ``changes_files`` tools never run
without the user's confirmation; the GUI supplies ``confirm(tool, arguments) -> bool``.
Paths are confined to the calculation folder the assistant was opened on, and POTCAR is
never read (licensed pseudopotentials stay on the machine).
"""
from dataclasses import dataclass
import json
import os
from pathlib import Path
from typing import Callable

AI_FOLDER = 'p4vasp_ai'  # new files from the assistant go here (user request 2026-12-15)
# Path arguments of the tools that are not command-line tools: (inputs, outputs).
OWN_PATHS = {'analyze_structure': (('input',), ()), 'write_vasp_inputs': (('structure',), ('directory',))}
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
    preview: Callable = None     # preview(arguments) -> text for the confirmation card


def _schema(properties, required):
    return {'type': 'object', 'properties': properties, 'required': list(required),
            'additionalProperties': False}


class ToolBox:
    """The tools for one calculation folder (and the window, when ``interface`` is given)."""

    def __init__(self, folder, interface=None):
        self.folder = Path(folder).resolve()
        self.interface = interface
        self.written = []   # one list of new or changed files (relative paths) per file-changing tool run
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
        from p4vasp.ai import cli_tools
        for name, (description, properties, required, changes, *_rest) in cli_tools.SPECS.items():
            self.tools[name] = Tool(name, description, _schema(properties, required),
                                    lambda name=name, **arguments: self.run_cli(name, arguments), changes)
        from p4vasp.ai import input_tools
        for tool in (
            Tool('analyze_structure',
                 'Analyze a POSCAR before writing inputs: composition, cell, bulk/slab/wire/molecule '
                 '(vacuum axes), fixed atoms, magnetic and DFT+U candidates, suggested k-point grid and '
                 'INCAR presets. Read only.',
                 _schema({'input': {'type': 'string', 'description': 'default POSCAR'}}, ()),
                 lambda input='POSCAR': self._input(input_tools.analyze_structure, self.folder, input)),
            Tool('list_incar_presets',
                 'The INCAR generator presets (functional, corrections, model, system, tasks) and their tags. Read only.',
                 _schema({}, ()), lambda: input_tools.list_incar_presets()),
            Tool('write_vasp_inputs',
                 'Generate VASP inputs for a structure in one step: INCAR from presets plus custom tags, '
                 'Gamma-centred KPOINTS, and POTCAR from the local library. Call analyze_structure first. '
                 'The user sees the files before they are written; nothing is overwritten.',
                 _schema(input_tools.PROPERTIES, ('presets',)),
                 lambda **a: self._input(input_tools.write_vasp_inputs, self.folder, **a), True,
                 lambda a: self._input(input_tools.preview, self.folder, a)),
        ):
            self.tools[tool.name] = tool
        if interface is not None:
            for tool in (
                Tool('find_interface_functions',
                     'Search the functions of the p4vasp window (menus, pages, buttons) by words in '
                     'their name, e.g. "dos", "surface", "export image". An empty query lists the groups.',
                     _schema({'query': {'type': 'string'}}, ('query',)), self.find_functions),
                Tool('open_interface_function',
                     'Open a function of the p4vasp window by its id from find_interface_functions, as '
                     'if the user clicked it (opens the page or runs the button). Writes nothing to disk; '
                     'dialogs it opens still wait for the user.',
                     _schema({'id': {'type': 'string'}}, ('id',)), self.open_function),
                Tool('get_window_state',
                     'What the p4vasp window shows now: open structure, number of atoms, frame, '
                     'selected atoms, current page.',
                     _schema({}, ()), self.window_state),
            ):
                self.tools[tool.name] = tool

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
        arguments, new_folder = self.organize(name, arguments)
        if tool.changes_files:
            try:  # a request that would fail (bad path, file exists) is refused before the card
                self.describe(name, arguments) if tool.preview is not None else self.check_cli(name, arguments)
            except ToolError as error:
                return str(error), True
            if not confirm(tool, arguments):
                return 'The user declined this change. Do not retry it unless they ask.', False
            if new_folder:
                (self.folder/AI_FOLDER).mkdir(exist_ok=True)
            before = self.snapshot()
        try:
            output = tool.run(**arguments)
        except ToolError as error:
            return str(error), True
        if tool.changes_files:
            paths = self.changed_since(before)
            if paths:  # the model is told, and the window shows them (Reply.written)
                self.written.append(paths)
                output = self.with_written(output, paths)
        return output, False

    def organize(self, name, arguments):
        """New files go into the p4vasp_ai subfolder: a bare output name (no folder) is moved there, and
        write_vasp_inputs without a folder writes to p4vasp_ai/<structure>_inputs ('.' keeps the calculation folder).  A bare input name that is
        not in the calculation folder but in p4vasp_ai is read from there.  Returns (arguments, uses_folder)."""
        from p4vasp.ai import cli_tools
        if name in cli_tools.SPECS:
            inputs, outputs = cli_tools.SPECS[name][4], cli_tools.SPECS[name][5]
        else:
            inputs, outputs = OWN_PATHS.get(name, ((), ()))
        if not inputs and not outputs:
            return arguments, False
        arguments, uses = dict(arguments), False

        def bare(value):
            return isinstance(value, str) and value.strip() not in ('', '.') and not any(c in value for c in '/\\')

        def found(value):
            if bare(value) and not (self.folder/value).exists() and (self.folder/AI_FOLDER/value).exists():
                return AI_FOLDER+'/'+value
            return value
        for key in inputs:
            value = arguments.get(key)
            arguments[key] = [found(v) for v in value] if isinstance(value, list) else found(value)
            if value is None:
                del arguments[key]
        if name == 'write_vasp_inputs' and not str(arguments.get('directory', '')).strip():
            stem = Path(arguments.get('structure') or 'POSCAR').name.replace('.', '_')
            target, n = '%s/%s_inputs' % (AI_FOLDER, stem), 1
            while (self.folder/target).exists():
                n += 1
                target = '%s/%s_inputs_%d' % (AI_FOLDER, stem, n)
            arguments['directory'] = target
            return arguments, True
        for key in outputs:
            if bare(arguments.get(key)):
                arguments[key] = AI_FOLDER+'/'+arguments[key].strip()
                uses = True
        return arguments, uses

    def with_written(self, output, paths):
        """Add the folder and the written files to a tool result (a key in a JSON result, else a line)."""
        try:
            result = json.loads(output)
        except (TypeError, ValueError):
            result = None
        if isinstance(result, dict):
            result.update(folder=str(self.folder), files_written=paths)
            return json.dumps(result, ensure_ascii=False)
        return '%s\nFiles written in %s: %s' % (output, self.folder, ', '.join(paths))

    def snapshot(self, depth=3):
        """{relative path: (mtime, size)} of the files in the folder and its subfolders (three levels)."""
        found = {}

        def walk(path, level):
            try:
                entries = list(os.scandir(path))
            except OSError:
                return
            for entry in entries:
                try:
                    if entry.is_file():
                        info = entry.stat()
                        found[os.path.relpath(entry.path, self.folder).replace(os.sep, '/')] = (info.st_mtime_ns, info.st_size)
                    elif entry.is_dir() and level < depth and not entry.name.startswith('.'):
                        walk(entry.path, level+1)
                except OSError:
                    pass
        walk(self.folder, 1)
        return found

    def changed_since(self, before):
        return sorted(path for path, stamp in self.snapshot().items() if before.get(path) != stamp)

    def describe(self, name, arguments):
        """One line for the confirmation card: the command a file-changing tool will run."""
        from p4vasp.ai import cli_tools
        tool = self.tools.get(name)
        if tool is not None and tool.preview is not None:
            return tool.preview(arguments)
        if name in cli_tools.SPECS:
            return cli_tools.command_line(name, arguments)
        return '%s %s' % (name, json.dumps(arguments, ensure_ascii=False))

    # Tool implementations ---------------------------------------------------------
    def check_cli(self, name, arguments):
        from p4vasp.ai import cli_tools
        if name in cli_tools.SPECS:
            try:
                cli_tools.check_paths(name, self.folder, arguments)
            except cli_tools.CliError as error:
                raise ToolError(str(error)) from None

    def run_cli(self, name, arguments):
        from p4vasp.ai import cli_tools
        try:
            return cli_tools.run(name, self.folder, arguments)
        except cli_tools.CliError as error:
            raise ToolError(str(error)) from None

    def _input(self, function, *args, **kwargs):
        from p4vasp.ai.input_tools import InputError
        try:
            return function(*args, **kwargs)
        except InputError as error:
            raise ToolError(str(error)) from None

    def find_functions(self, query):
        from p4vasp.ai.interface import find
        return json.dumps(find(self.interface.commands(), query), ensure_ascii=False)

    def open_function(self, id):
        ids = {command['id'] for command in self.interface.commands()}
        if id not in ids:
            raise ToolError('No function with id %r; use find_interface_functions first.' % id)
        try:
            return self.interface.run(id) or 'Opened.'
        except Exception as error:
            raise ToolError('Could not open it: %s' % error) from None

    def window_state(self):
        try:
            return json.dumps(self.interface.state(), ensure_ascii=False, default=str)
        except Exception as error:
            raise ToolError('Could not read the window: %s' % error) from None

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
