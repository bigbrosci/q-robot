from pathlib import Path
import sys

root = Path(SPECPATH).parents[1]
# V2 pages are imported when first shown; list them so none is left out.
hidden = ['p4vasp.gtk4.' + p.stem for p in sorted((root / 'lib/p4vasp/gtk4').glob('*.py')) if p.stem != '__init__']
hidden += ['p4vasp.release_check', 'numpy', 'cairo', 'OpenGL.GL',
           'gi.repository.Adw', 'gi.repository.PangoCairo', 'gi.repository.GdkPixbuf',
           'p4vasp.render_studio', 'p4vasp.render_recipe']
a = Analysis(
    [str(root / 'p4v.py')], pathex=[str(root / 'lib')],
    binaries=[], datas=[(str(root / 'data'), 'data'), (str(root / 'figures'), 'figures'), (str(root / 'LICENSE'), '.'),
                       (str(root / 'lib/p4vasp/ase_bulk.py'), 'p4vasp'),
                       (str(root / 'lib/p4vasp/bulk_geometry.py'), 'p4vasp'),
                       (str(root / 'lib/p4vasp/surface_geometry.py'), 'p4vasp'),
                       (str(root / 'lib/p4vasp/dos_metrics.py'), 'p4vasp'),
                       (str(Path(sys.prefix)/'share/licenses'), 'dependency-licenses')],
    hiddenimports=hidden, hookspath=[],
    runtime_hooks=[str(root / 'install/windows/runtime_hook.py')],
    hooksconfig={'gi': {'versions': {'Gtk': '4.0', 'Gdk': '4.0', 'Adw': '1'},
                        'icons': ['Adwaita', 'hicolor'], 'themes': ['Adwaita'],
                        'languages': ['en', 'zh_CN', 'zh_TW', 'es', 'fr', 'de', 'pt', 'ru', 'ja', 'hi', 'ar']}},
    excludes=['tkinter', 'matplotlib', 'scipy'], noarchive=False,
)
pyz = PYZ(a.pure)
gui = EXE(pyz, a.scripts, [], exclude_binaries=True, name='p4vasp',
          debug=False, strip=False, upx=False, console=False)
console = EXE(pyz, a.scripts, [], exclude_binaries=True, name='p4v',
              debug=False, strip=False, upx=False, console=True)
coll = COLLECT(gui, console, a.binaries, a.datas, strip=False, upx=False, name='p4vasp')
