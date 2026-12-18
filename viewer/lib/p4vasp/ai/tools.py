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
import time
import os
from pathlib import Path
from typing import Callable

from p4vasp.ai.layout import AI_FOLDER  # new files from the assistant go here (user request 2026-12-15)
# Path arguments of the tools that are not command-line tools: (inputs, outputs).
OWN_PATHS = {'analyze_structure': (('input',), ()), 'write_vasp_inputs': (('structure',), ('directory',))}
READABLE = ('INCAR', 'KPOINTS', 'POSCAR', 'CONTCAR', 'OUTCAR', 'OSZICAR', 'vasprun.xml')
MAX_CHARS = 20000
PROGRAM_NOTE = ('This is the p4vasp program folder: its program files are hidden and only the p4vasp_ai '
                'subfolder is shown. Building and writing still work here: new files go into p4vasp_ai, so do '
                'what the user asked. Only to look at an existing VASP run, ask the user to open one of its files '
                'with File > Open; the assistant then works in that run\'s folder.')
REPEAT_SECONDS = 600  # a repeated read-only call within this time gets the earlier result back
MAX_ENTRIES = 200   # files and subfolders listed at most
MAX_MATCHES = 40    # search results shown at most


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
        self.program = _is_program_folder(self.folder)  # 1.18.0: the p4vasp checkout itself
        self.recent = {}    # (tool, arguments) -> result of read-only calls since the last file change
        self.made = {}      # bare output name the model gave -> where the file went (1.18.3)
        self.written = []   # one list of new or changed files (relative paths) per file-changing tool run
        self.tools = {tool.name: tool for tool in (
            Tool('list_calculation_files',
                 'List the files and subfolders of the calculation folder (or one of its subfolders): '
                 'names, sizes, and which subfolders hold a VASP run (OUTCAR/OSZICAR). Call this first '
                 'to see what there is, including job output logs (vasp.out, slurm-*.out).',
                 _schema({'directory': {'type': 'string', 'description': 'subfolder; default the calculation folder'}}, ()),
                 self.list_files),
            Tool('read_vasp_file',
                 'Read a text file of the calculation folder or its subfolders (INCAR, POSCAR, CONTCAR, '
                 'KPOINTS, OSZICAR, OUTCAR, vasprun.xml, job logs, e.g. "01/OUTCAR"). Long files return '
                 'their last part (part "tail", default) or first part ("head"); to find something in a '
                 'long file use search_vasp_file. POTCAR and binary files cannot be read.',
                 _schema({'name': {'type': 'string', 'description': 'file name or path relative to the folder'},
                          'part': {'type': 'string', 'enum': ['tail', 'head']}}, ('name',)),
                 self.read_file),
            Tool('search_vasp_file',
                 'Find lines in a text file (OUTCAR, OSZICAR, vasprun.xml, a job log) that contain the text, '
                 'with line numbers and optionally the lines after each match, e.g. "TOTAL-FORCE" with 40 '
                 'lines after, "magnetization", "E-fermi", "WARNING", "free  energy   TOTEN". Case-insensitive. Read only.',
                 _schema({'name': {'type': 'string', 'description': 'file name or path relative to the folder'},
                          'text': {'type': 'string', 'description': 'text to find (plain text, not a regular expression)'},
                          'after': {'type': 'integer', 'description': 'lines to show after each match, 0-60 (default 0)'},
                          'last': {'type': 'boolean', 'description': 'true: return the last matches instead of the first'}},
                         ('name', 'text')),
                 self.search_file),
            Tool('check_calculation',
                 'Check a VASP run folder in one step: finished or stopped, ionic steps and NSW, electronic '
                 'steps per ionic step and steps that hit NELM, last energies and energy change, largest force '
                 'against EDIFFG, VASP error messages in OUTCAR and the job logs with a hint for each, and one '
                 'line per image for an NEB folder. Use it first for "did it finish", "is it converged" or '
                 '"why did it fail". Read only.',
                 _schema({'directory': {'type': 'string', 'description': 'run folder; default the calculation folder'}}, ()),
                 self.check_calculation),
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
        arguments, new_folders = self.organize(name, arguments)
        key = (name, json.dumps(arguments, sort_keys=True, default=str))
        if name == 'open_interface_function':
            self.recent.clear()  # the window changed
        elif not tool.changes_files and time.monotonic()-self.recent.get(key, (-1e9, ''))[0] < REPEAT_SECONDS:
            # 1.18.0: the same call again and again used up all the tool rounds
            return ('Same call as a moment ago, and nothing has changed since: use that earlier result; do not '
                    'call it again.\n' + self.recent[key][1]), False
        if tool.changes_files:
            try:  # a request that would fail (bad path, file exists) is refused before the card
                self.describe(name, arguments) if tool.preview is not None else self.check_cli(name, arguments)
            except ToolError as error:
                return str(error), True
            if not confirm(tool, arguments):
                return 'The user declined this change. Do not retry it unless they ask.', False
            for new in new_folders:  # only once the user has confirmed
                (self.folder/new).mkdir(parents=True, exist_ok=True)
            before = self.snapshot()
        try:
            output = tool.run(**arguments)
        except ToolError as error:
            return str(error), True
        if tool.changes_files:
            self.recent.clear()
            paths = self.changed_since(before)
            if paths:  # the model is told, and the window shows them (Reply.written)
                self.written.append(paths)
                output = self.with_written(output, paths)
        elif name != 'open_interface_function':
            self.recent[key] = (time.monotonic(), output)
        return output, False

    def organize(self, name, arguments):
        """Where new files go (1.18.3, ai/layout.py): one folder per system in p4vasp_ai.  A new structure
        becomes p4vasp_ai/<system>/POSCAR, write_vasp_inputs without a folder writes beside a structure
        that is already in its own system folder (else a new one; '.' keeps the calculation folder),
        pictures and POTCAR go beside the structure they read, and other bare output names go into
        p4vasp_ai.  A bare input name is also looked up in p4vasp_ai and among the files this assistant
        made (the model often reuses the name it gave).  Returns (arguments, folders to create)."""
        from p4vasp.ai import cli_tools, layout
        if name in cli_tools.SPECS:
            inputs, outputs = cli_tools.SPECS[name][4], cli_tools.SPECS[name][5]
        else:
            inputs, outputs = OWN_PATHS.get(name, ((), ()))
        if not inputs and not outputs:
            return arguments, []
        arguments, folders = dict(arguments), []

        def found(value):
            if layout.is_bare(value) and not (self.folder/value).exists():
                if value in self.made and (self.folder/self.made[value]).exists():
                    return self.made[value]
                if (self.folder/AI_FOLDER/value).exists():
                    return AI_FOLDER+'/'+value
            return value
        for key in inputs:
            value = arguments.get(key)
            arguments[key] = [found(v) for v in value] if isinstance(value, list) else found(value)
            if value is None:
                del arguments[key]
        if name == 'write_vasp_inputs' and not str(arguments.get('directory', '')).strip():
            arguments['directory'] = layout.inputs_directory(self.folder, arguments.get('structure') or 'POSCAR')
            return arguments, [AI_FOLDER]
        source = next((arguments.get(k) for k in inputs if isinstance(arguments.get(k), str)), None)
        for key in outputs:
            given = layout.bare_or_ai_root(arguments.get(key))
            if given is None:
                continue
            if name in layout.STRUCTURE_TOOLS:
                target = layout.structure_output(name, arguments, self.folder, given, source)
            elif name in layout.BESIDE_TOOLS:
                read = arguments.get(layout.BESIDE_TOOLS[name][0]) or ('POSCAR' if name == 'write_potcar' else None)
                base = layout.system_folder_of(self.folder, read)
                target = '%s/%s' % (base or AI_FOLDER, given)
            else:
                target = AI_FOLDER+'/'+given
            arguments[key] = target
            self.made[given] = target
            folders.append(target.rsplit('/', 1)[0])  # a new folder output (extract_inputs) is made by the tool
        return arguments, folders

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

    def _inside(self, name, folder=False):
        """A file (or folder) of the calculation folder or its subfolders; never POTCAR."""
        name = str(name or '.').strip() or '.'
        path = (self.folder/name).resolve()
        if path != self.folder and self.folder not in path.parents:
            raise ToolError('Outside the calculation folder.')
        if self.program and path != self.folder and (self.folder/AI_FOLDER) not in (path, *path.parents):
            raise ToolError(PROGRAM_NOTE)
        if path.name.upper().startswith('POTCAR'):
            raise ToolError('POTCAR is never read (licensed pseudopotentials stay on this computer).')
        if folder:
            if not path.is_dir():
                raise ToolError('%s is not a folder.' % name)
        elif not path.is_file():
            raise ToolError('%s does not exist in this folder.' % name)
        return path

    def _text_file(self, name):
        path = self._inside(name)
        with path.open('rb') as handle:
            if b'\0' in handle.read(8192):
                raise ToolError('%s is a binary file; it cannot be read as text.' % name)
        return path

    def list_files(self, directory='.'):
        base = self._inside(directory, folder=True)
        files, folders, potcar = [], [], False
        for p in sorted(base.iterdir()):
            if p.name.startswith('.') or (self.program and base == self.folder and p.name != AI_FOLDER):
                continue
            try:
                if p.is_file():
                    if p.name.upper().startswith('POTCAR'):
                        potcar = True
                        continue
                    files.append({'name': p.name, 'bytes': p.stat().st_size})
                elif p.is_dir():
                    run = any((p/f).is_file() for f in ('OUTCAR', 'OSZICAR'))
                    folders.append({'name': p.name, 'vasp_run': run})
            except OSError:
                pass
        result = {'folder': os.path.relpath(base, self.folder).replace(os.sep, '/'),
                  'files': files[:MAX_ENTRIES], 'subfolders': folders[:MAX_ENTRIES]}
        if potcar:
            result['POTCAR'] = 'present (never read)'
        if self.program:
            result['note'] = PROGRAM_NOTE
        if len(files) > MAX_ENTRIES or len(folders) > MAX_ENTRIES:
            result['note'] = 'only the first %d files and subfolders are listed' % MAX_ENTRIES
        return json.dumps(result, ensure_ascii=False)

    def read_file(self, name, part='tail'):
        path = self._text_file(name)
        size = path.stat().st_size
        with path.open('rb') as handle:
            if size <= MAX_CHARS:
                return handle.read().decode('utf-8', errors='replace')
            if part == 'head':
                text = handle.read(MAX_CHARS).decode('utf-8', errors='replace')
                return text + '\n[file continues: %d more bytes; use part "tail" or search_vasp_file]' % (size-MAX_CHARS)
            handle.seek(size-MAX_CHARS)
            text = handle.read().decode('utf-8', errors='replace')
        return '[first %d bytes omitted; use part "head" or search_vasp_file]\n' % (size-MAX_CHARS) + text

    def search_file(self, name, text, after=0, last=False):
        path = self._text_file(name)
        needle = str(text).lower()
        if not needle.strip():
            raise ToolError('Give the text to find.')
        after = max(0, min(int(after or 0), 60))
        matches, total, tail = [], 0, 0
        with path.open(encoding='utf-8', errors='replace') as handle:
            for number, line in enumerate(handle, 1):
                if tail:  # lines after the previous match
                    matches[-1].append('%d: %s' % (number, line.rstrip()))
                    tail -= 1
                    continue
                if needle in line.lower():
                    total += 1
                    if last or len(matches) < MAX_MATCHES:
                        matches.append(['%d: %s' % (number, line.rstrip())])
                        tail = after
                        if len(matches) > MAX_MATCHES:
                            matches.pop(0)
        lines = [row for match in matches for row in match]
        out = '\n'.join(lines)
        if len(out) > MAX_CHARS:
            out = (out[-MAX_CHARS:] if last else out[:MAX_CHARS]) + '\n[cut to %d characters]' % MAX_CHARS
        shown = len(matches)
        head = '%d matching lines in %s' % (total, name)
        if total > shown:
            head += '; showing the %s %d' % ('last' if last else 'first', shown)
        return head + ('\n' + out if out else '')

    def check_calculation(self, directory='.'):
        from p4vasp.ai import run_check
        self._inside(directory, folder=True)
        try:
            return json.dumps(run_check.check(self.folder, directory), ensure_ascii=False)
        except (ValueError, OSError) as error:
            raise ToolError(str(error)) from None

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


def _is_program_folder(folder):
    """True for the p4vasp checkout (or package) folder itself."""
    try:
        import p4vasp
        return folder == Path(p4vasp.p4vasp_home).resolve()
    except Exception:
        return False
