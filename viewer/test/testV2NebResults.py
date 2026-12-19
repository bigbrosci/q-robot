"""Exercise the read-only NEB panel with synthetic VASP energy records."""
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4_or_skip('NEB results')
from p4vasp.gtk4.app import P4vaspApp
from p4vasp.gtk4 import documents


def wait_until(done):
    for _ in range(160):
        pump(.05)
        if done():
            return
    raise AssertionError('timed out')


with tempfile.TemporaryDirectory() as tmp:
    root = Path(tmp)
    documents.recent_file = lambda: root/'recent.json'
    for i, value in enumerate([-10., -9.7, -9.1, -9.6, -10.2]):
        image = root/f'{i:02d}'
        image.mkdir()
        (image/'OUTCAR').write_text(f'energy(sigma->0) = {value}\n')
    poscar = root/'00/POSCAR'
    poscar.write_text('Cu\n1\n4 0 0\n0 4 0\n0 0 4\nCu\n1\nDirect\n0 0 0\n')
    window = start_app(P4vaspApp()).window
    window.set_default_size(1280, 850)
    window.open_file(str(poscar))
    wait_until(lambda: window.current_view() is not None)
    panel = window.analysis_panel
    keys = list(panel.rows)
    assert keys[keys.index('convergence') + 1] == 'neb_results'
    window.select_section('analysis')
    panel.rows['neb_results'].emit('activated')
    page = panel.neb_results
    wait_until(lambda: page.get_mapped() and page.loading is None)
    assert page.data and '0.9000' in page.summary.get_text(), page.source.get_text()
    assert '1.1000' in page.summary.get_text()
    page.plot_button.emit('clicked'); pump(.5)
    assert window.plot_tab(page.document, page.key)
    if len(sys.argv) > 1:
        screenshot(window, Path(sys.argv[1])/'v2-neb-results.png')
    (root/'02/OUTCAR').unlink()
    page.reload.emit('clicked')
    wait_until(lambda: page.loading is None)
    assert '02/OUTCAR' in page.source.get_text(), page.source.get_text()
    assert not page.plot_button.get_sensitive() and not page.table.get_text()
print('V2 NEB results: OK')
