"""Checks of a packaged (frozen) V2 build, run by install/windows/update_build.py.

    p4v.exe --check-runtime OUT    no window: native extension, files, image export
    p4vasp.exe --check-gui OUT     the V2 window opens a structure and draws it
    p4v.exe --check-models OUT     the bundled science worker (ASE, RDKit, p4v tools)

OUT must be a new or empty folder; each check writes OUT/report.json with
``ok`` and ``frozen`` and exits 0 when everything passed. Only synthetic data.
"""
import json
import os
from pathlib import Path
import sys
import traceback

WATER = ('Packaged synthetic water\n1\n6 0 0\n0 6 0\n0 0 6\nO H\n1 2\nSelective dynamics\nCartesian\n'
         '0 0 0 F F F\n1.2 0 0 T T T\n0 1.2 0 T T T\n')


def _output(args, option):
    if len(args) != 1:
        raise SystemExit('Usage: %s OUTPUT_DIR (new or empty directory)' % option)
    out = Path(args[0]).resolve()
    if out.exists() and any(out.iterdir()):
        raise SystemExit('%s needs a new or empty output directory' % option)
    out.mkdir(parents=True, exist_ok=True)
    return out


def _finish(out, report, error=None):
    report['ok'] = error is None
    if error is not None:
        report['error'] = error
    (out/'report.json').write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding='utf-8')
    print(json.dumps(report, ensure_ascii=True), flush=True)
    os._exit(0 if error is None else 1)


def runtime(args):
    out = _output(args, '--check-runtime')
    report = {'frozen': bool(getattr(sys, 'frozen', False)), 'python': sys.version,
              'executable': sys.executable, 'checks': []}
    try:
        import _cp4vasp  # noqa: F401
        import cp4vasp  # noqa: F401
        import cairo  # noqa: F401
        import numpy  # noqa: F401
        from p4vasp import p4vasp_home
        from p4vasp.Structure import Structure
        from io import StringIO
        home = Path(p4vasp_home)
        catalogs = sorted(p.stem for p in (home/'data/i18n').glob('*.json'))
        assert len(catalogs) >= 10, catalogs
        for name in ('data/resources/general.json', 'data/resources/websites.json', 'data/acknowledgments.json'):
            assert (home/name).is_file(), name
        report['checks'].append('native extension, Cairo, NumPy; data files and %d language catalogs' % len(catalogs))
        structure = Structure()
        structure.read(StringIO(WATER))
        structure.write(str(out/'POSCAR'))
        restored = Structure()
        restored.read(str(out/'POSCAR'))
        assert len(restored) == 3 and list(restored.selective[0]) == [False]*3
        report['checks'].append('POSCAR read and write with selective dynamics (native Structure)')
        from p4vasp.chat_context import format_context
        text = format_context(restored, 'Packaged synthetic water', include_poscar=True, incar='ISPIN = 2')
        assert 'F F F' in text and 'ISPIN = 2' in text
        report['checks'].append('AI structure summary text')
        from p4vasp.render_cli import main as render
        status = render([str(out/'POSCAR'), '-o', str(out/'export.png'), '--size', '400x300', '--force'])
        assert not status and (out/'export.png').stat().st_size > 1000, status
        report['checks'].append('p4v image export (studio renderer) to PNG')
        _finish(out, report)
    except BaseException:
        _finish(out, report, traceback.format_exc())


def gui(args):
    out = _output(args, '--check-gui')
    (out/'POSCAR').write_text(WATER, encoding='utf-8')
    report = {'frozen': bool(getattr(sys, 'frozen', False)), 'checks': []}
    errors = []
    original = sys.excepthook

    def capture(*exception):
        errors.append(''.join(traceback.format_exception(*exception)))
        original(*exception)
    sys.excepthook = capture
    try:
        from p4vasp.gtk4 import GLib, Gtk, version_problem, versions
        from p4vasp.gtk4.app import P4vaspApp
    except BaseException:
        _finish(out, report, traceback.format_exc())
    app = P4vaspApp([str(out/'POSCAR')])

    def done():
        try:
            assert not errors, '\n'.join(errors)
            gtk, adw = versions()
            report['gtk'], report['libadwaita'] = '%d.%d.%d' % gtk, '%d.%d.%d' % adw
            assert not version_problem(), version_problem()
            window = app.window
            assert window is not None and window.get_mapped(), 'main window not shown'
            view = window.current_view()
            assert view is not None and view.data['symbols'] == ['O', 'H', 'H'], 'structure tab missing'
            report['renderer'] = view.renderer
            report['checks'].append('main window, structure tab, %s view' % view.renderer)
            width, height = window.get_width(), window.get_height()
            assert width > 300 and height > 200
            node = None
            paintable = Gtk.WidgetPaintable.new(window)
            snapshot = Gtk.Snapshot()
            paintable.snapshot(snapshot, width, height)
            node = snapshot.to_node()
            assert node is not None, 'nothing drawn'
            window.get_native().get_renderer().render_texture(node, None).save_to_png(str(out/'main.png'))
            report.update(width=width, height=height)
            report['checks'].append('window drawn to main.png')
            _finish(out, report)
        except BaseException:
            _finish(out, report, traceback.format_exc())
        return GLib.SOURCE_REMOVE
    app.connect('activate', lambda a: GLib.timeout_add_seconds(5, done))
    app.run([sys.argv[0]])
    _finish(out, report, 'the application quit before the check finished')


def models(args):
    out = _output(args, '--check-models')
    report = {'frozen': bool(getattr(sys, 'frozen', False)), 'checks': []}
    try:
        import subprocess
        import threading
        from p4vasp.model_worker import bundled_worker, launch_options
        worker = bundled_worker()
        if getattr(sys, 'frozen', False):
            assert worker is not None, 'bundled model worker missing'
        if worker is not None:
            command = [str(worker), '--versions']
            versions = subprocess.run(command, capture_output=True, text=True, timeout=30, check=True,
                                      **launch_options(command))
            report['versions'] = json.loads(versions.stdout)
            report['checks'].append('bundled worker version query (isolated environment)')
            tools = out/'vasp-tools'
            tools.mkdir()
            (tools/'POSCAR').write_text('probe\n1.0\n3 0 0\n0 3 0\n0 0 3\nH\n2\nDirect\n0 0 0\n0.5 0.5 0.5\n', encoding='utf-8')
            command = [str(worker), '--vasp-tools', 'supercell', 'POSCAR', '2', '1', '1', '--json']
            run = subprocess.run(command, capture_output=True, text=True, timeout=60, cwd=tools, **launch_options(command))
            result = json.loads(run.stdout)
            assert run.returncode == 0 and result['ok'] and result['result']['natoms'] == 4, run.stdout+run.stderr
            report['checks'].append('p4v tools through the worker (supercell --json)')
        from p4vasp.SystemPM import getSystem
        xyz = out/'import.xyz'
        xyz.write_text('2\nimport probe\nH -1 0 0\nH 1 0 0\n', encoding='utf-8')
        imported = getSystem(xyz)
        assert len(imported.INITIAL_STRUCTURE) == 2 and imported.ASE_IMPORT_INFO['boxed']
        report['checks'].append('XYZ import through ASE, boxed with vacuum')

        def wait(task):
            finished = threading.Event()
            box = {}

            def callback(result, error):
                box.update(result=result, error=error)
                finished.set()
            task.callback = callback
            task.start()
            assert finished.wait(120), 'worker timed out'
            return box['result'], box['error']
        from p4vasp.ase_bulk import BulkTask
        result, error = wait(BulkTask(dict(name='Cu', crystal='fcc', mode='cubic', repeat=['2', '2', '2'], a='3.615'), None))
        assert error is None and result['atoms'] == 32, error
        (out/'Cu_bulk.vasp').write_text(result['poscar'], encoding='utf-8')
        report['checks'].append('ASE bulk: fcc Cu, cubic cell 2x2x2 = 32 atoms')
        from p4vasp.smiles_builder import SmilesTask
        result, error = wait(SmilesTask('CCO', None))
        assert error is None and result is not None, error
        report['checks'].append('RDKit: ethanol from SMILES')
        _finish(out, report)
    except BaseException:
        _finish(out, report, traceback.format_exc())


COMMANDS = {'--check-runtime': runtime, '--check-gui': gui, '--check-models': models}
