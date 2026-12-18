"""V2 (GTK4) phase 2, 分析 group, batch 3: vibrational modes, animation, displacement, thermochemistry.

Synthetic CO frequency OUTCAR (vibration_fixtures). By default a stand-in
worker answers for the 1.x ASE worker (`p4vasp.vibrations`) with the same
JSON shapes, so the page logic runs without ASE; with P4VASP_TEST_REAL_ASE=1
the real worker reads the OUTCAR and computes harmonic thermochemistry
(P4VASP_SCIENCE_PYTHON with ASE). Checks: OUTCAR beside the structure, mode
list (imaginary marked), animation tab (one period, loops, belongs to the
calculation, refilled for another mode, nothing to save), displaced structure
in a new tab (imaginary only, same as 1.x displaced_structure), harmonic and
ideal-gas requests (proposed modes, wrong count refused), result rows in eV
and kJ/mol, energy of another OUTCAR, save JSON + script without overwriting,
cancel, missing-ASE hint, folder without OUTCAR. Under Broadway or Xvfb only.
Optional argv[1]: screenshot folder.
"""
import json
import math
import os
from pathlib import Path
import sys
import tempfile

from gtk4_harness import gtk4_or_skip, pump, screenshot, start_app

gtk4 = gtk4_or_skip('V2 analysis: vibrations')
from vibration_fixtures import write_calculation  # noqa: E402
from p4vasp import vibrations  # noqa: E402
from p4vasp.gtk4 import documents  # noqa: E402
from p4vasp.gtk4 import vibration_page  # noqa: E402
from p4vasp.gtk4.app import P4vaspApp  # noqa: E402

SHOTS = Path(sys.argv[1]) if len(sys.argv) > 1 else None
REAL = os.environ.get('P4VASP_TEST_REAL_ASE') == '1'
documents.recent_file = lambda: Path(tempfile.mkdtemp(prefix='p4v-v2-recent-'))/'v2_recent.json'
work = Path(tempfile.mkdtemp(prefix='p4v-v2-vib-')).resolve()
outcar = write_calculation(work/'co')
(work/'other').mkdir()
(work/'other'/'OUTCAR').write_text('energy file\n')
(work/'plain').mkdir()
(work/'plain'/'POSCAR').write_text((work/'co'/'POSCAR').read_text())

POSCAR = 'CO\n1.0\n10 0 0\n0 11 0\n0 0 12\nC O\n1 1\nCartesian\n4 5 6\n5.2 5 6\n'
DATA = dict(electronic_energy_eV=-14.5, electronic_energy_source=dict(value_eV=-14.5, ionic_step=1,
            quantity='energy(sigma->0)', reader='p4vasp OUTCAR', path=str(outcar)),
            path=str(outcar), symbols=['C', 'O'], positions=[[4, 5, 6], [5.2, 5, 6]],
            cell=[[10, 0, 0], [0, 11, 0], [0, 0, 12]], masses=[12., 16.], poscar=POSCAR, mass_source='OUTCAR POMASS',
            modes=[dict(index=i, cm1=100.*i, imaginary=i == 1, vectors=[[.4*i, 0, 0], [-.2*i, 0, 0]],
                        max_displacement=.4*i) for i in range(1, 7)],
            radii=[.76, .66], colors=[[.5, .5, .5], [1, 0, 0]], vector_convention='physical OUTCAR vectors',
            constraints_source='POSCAR', warnings=[])
fake = work/'fake_worker.py'
fake.write_text('''import json, sys, time
request = json.load(sys.stdin)
data = json.loads(%r)
if request['action'] == 'read':
    print(json.dumps(dict(ok=True, result=data)))
elif request['action'] == 'energy':
    if 'other' not in request['path']:
        print(json.dumps(dict(ok=False, error='No ionic-step energy found in the selected OUTCAR.'))); sys.exit(1)
    print(json.dumps(dict(ok=True, result=dict(value_eV=-20.25, ionic_step='last', quantity='energy(sigma->0)',
                                                reader='p4vasp OUTCAR', path=request['path']))))
else:
    if request['temperature'] == '1234':
        time.sleep(30)
    if request['temperature'] == '999':
        print(json.dumps(dict(ok=False, error='ASE vibration environment is unavailable. Run bash install/install-science.sh in the p4vasp checkout.'))); sys.exit(1)
    settings = {k: v for k, v in request.items() if k != 'data'}
    print(json.dumps(dict(ok=True, result=dict(ase_version='3.x-test', kind='G' if request['model'] == 'gas' else 'F',
        temperature_K=float(request['temperature']), pressure_Pa=float(request['pressure']) if request['model'] == 'gas' else None,
        ZPE_eV=0.1, U_eV=-14.3, H_eV=-14.27 if request['model'] == 'gas' else None, S_eV_per_K=0.0002, TS_eV=0.0596,
        free_energy_eV=-14.36, correction_eV=0.14, electronic_energy_eV=float(request['energy']) if request['energy'] else None,
        electronic_energy_source=request.get('energy_source'), selected_modes=[data['modes'][i]['index'] for i in request['selected']],
        excluded_modes=[], effective_cm1=[], excluded_imaginary_modes=[1], frequency_policy={}, warnings=['All 1 imaginary modes excluded.'],
        request_settings=settings))))
''' % json.dumps(DATA))
if not REAL:
    vibrations.worker_command = lambda: [sys.executable, '-I', str(fake)]


def shot(window, name):
    if SHOTS:
        SHOTS.mkdir(parents=True, exist_ok=True)
        pump(.4)
        screenshot(window, SHOTS/name)


def wait(condition, seconds=20):
    for _ in range(int(seconds/.05)):
        pump(.05)
        if condition():
            return True
    return False


# ---- without GTK ----------------------------------------------------------------
frames = vibration_page.mode_structures(DATA, 1, 2.0, count=4)
assert len(frames) == 4 and abs(frames[1][0][0]-(4+2*.8)) < 1e-9 and abs(frames[3][1][0]-(5.2+2*.4)) < 1e-9
assert abs(frames[2][0][0]-4) < 1e-9
rows = vibration_page.result_rows(dict(request_settings=dict(model='harmonic'), kind='F', electronic_energy_eV=None,
                                       ZPE_eV=0.1, U_eV=0.2, H_eV=None, S_eV_per_K=0.001, TS_eV=0.3,
                                       correction_eV=-0.2, free_energy_eV=-0.1))
assert rows[1][2] == '0.100000 eV' and rows[1][3] == '%.6f kJ/mol' % (0.1*vibration_page.EV_TO_KJ_MOL)
assert rows[3][2] == '—' and rows[7][2] == '—' and rows[4][2].endswith('eV/K')
print('PASS animation frames (amplitude × sin) and result rows')

app = start_app(P4vaspApp())
window = app.window
panel = window.analysis_panel
window.open_file(str(work/'co'/'POSCAR'))
assert wait(lambda: window.loading == 0 and window.current_view() is not None)
structure = window.current_view()
window.select_section('analysis'); pump(.3)
assert panel.rows['vibrations'].get_activatable() and panel.rows['vibrations'].get_subtitle() == '有 OUTCAR'
[c for c in window.search.search('热化学') if c.label == '振动模式与热化学'][0].run(); pump(.2)
page = panel.vibration_page
assert panel.stack.get_visible_child() is page
assert wait(lambda: page.data is not None), page.source.get_text()
assert page.path == str(outcar) and len(page.checks) == 6
assert '6 个模式（1 个虚频）' in page.mode_note.get_text(), page.mode_note.get_text()
assert page.modes.get_row_at_index(0).has_css_class('error') and '虚频' in page.modes.get_row_at_index(0).get_subtitle()
energy = page.data['electronic_energy_eV']
assert page.energy.get_text() == ('' if energy is None else repr(energy))
assert not page.displace_button.get_sensitive() and not page.checks[0].get_visible()
print('PASS OUTCAR beside the structure: modes, imaginary marked, energy of the first ionic step')

# animation: one period in a structure tab of the calculation
tabs = window.tabs.get_n_pages()
page.modes.get_row_at_index(2).emit('activated'); pump(.3)
view = page.animation
assert view is not None and window.current_view() is view and window.tabs.get_n_pages() == tabs+1
assert view.document['analysis_source'] is structure.document and not view.document['modified']
assert window.analysis_document() is structure.document and panel.stack.get_visible_child() is page
assert len(view.document['system'].STRUCTURE_SEQUENCE_L) == vibration_page.FRAMES
assert page.play_button.get_active() and page.timer is not None
seen = set()
for _ in range(60):
    pump(.02)
    seen.add(view.frame[1])
assert len(seen) > 5, seen
shot(window, 'v2-vibration-animation.png')
page.modes.get_row_at_index(4).emit('activated'); pump(.2)
assert page.animation is view and window.tabs.get_n_pages() == tabs+1 and '模式 5' in view.document['frames'][2][1]
page.play_button.set_active(False); pump(.1)
assert page.timer is None
window.select_section('struct'); pump(.1)
window.toggle_play(); pump(.5); window.stop_play()   # 显示 can step the animation frames too
window.select_section('analysis')
print('PASS animation tab: one period, loops, follows the chosen mode, pauses, belongs to the calculation')

# displaced structure: imaginary modes only
assert not page.displace_button.get_sensitive()
page.modes.get_row_at_index(0).emit('activated'); pump(.2)
page.play_button.set_active(False)
assert page.displace_button.get_sensitive()
page.scale.set_value(-0.5)
displaced = page.open_displaced(); pump(.2)
expected = vibrations.displaced_structure(page.data, 0, -0.5)
assert displaced.document['title'] == 'POSCAR_mode001_s-0.5' and displaced.document['modified']
assert abs(displaced.document['structure'][0][0]-expected[0][0]) < 1e-9
assert window.analysis_document() is structure.document
window.tabs.set_selected_page(window.tabs.get_page(view)); pump(.2)
print('PASS displaced structure: new unsaved tab, same coordinates as 1.x')

# thermochemistry: harmonic in the background
page.compute(); assert page.task is not None and not page.compute_button.get_sensitive()
assert wait(lambda: page.task is None and page.thermo is not None, 120), page.status.get_text()
result = page.thermo
real_modes = [2, 3, 4, 5, 6]
assert result['selected_modes'] == real_modes and result['kind'] == 'F'
labels = [page.results.get_row_at_index(i).get_title() for i in range(8)]
assert labels[0] == '电子能 E' and labels[6] == '校正 ΔF' and labels[7] == '亥姆霍兹自由能 F', labels
if not REAL:
    assert result['request_settings']['energy_source']['reader'] == 'p4vasp OUTCAR'
shot(window, 'v2-vibration-thermo.png')
assert page.save(str(work/'thermo.json')) and (work/'thermo.py').is_file()
assert not page.save(str(work/'thermo.json')) and '没有覆盖' in window.status.get_text()
print('PASS harmonic thermochemistry: real modes only, rows, saved JSON + replay script, never overwritten')

if not REAL:
    # ideal gas: geometry proposes the highest real modes; a wrong count is refused
    page.model.set_selected(1); pump(.2)
    assert page.thermo is None and page.checks[1].get_visible() and page.gas_rows[0].get_visible()
    # CO with one imaginary mode: nonlinear 3N-6-1 → 0 modes; linear 3N-5-1 → 0 as well (1.x gas_mode_count)
    assert page.needed_modes() == 0 and not any(c.get_active() for c in page.checks)
    page.checks[5].set_active(True)
    assert page.compute() is None and '正好勾选 0 个' in page.status.get_text()
    page.data['modes'][0]['imaginary'] = False          # pretend all modes are real: linear needs 3N-5 = 1
    page.geometry.set_selected(1); pump(.1)
    assert page.needed_modes() == 1 and [c.get_active() for c in page.checks] == [False]*5+[True]
    assert '已勾选 1 个模式，线性分子需要 1 个' in page.status.get_text(), page.status.get_text()
    page.spin.set_text('0.3')
    assert page.compute() is None and '自旋 S' in page.status.get_text()
    page.spin.set_text('1')
    page.compute()
    assert wait(lambda: page.task is None and page.thermo is not None)
    settings = page.thermo['request_settings']
    assert page.thermo['kind'] == 'G' and settings['geometry'] == 'linear' and settings['confirm_exclusions']
    assert page.thermo['selected_modes'] == [6] and settings['spin'] == '1' and settings['pressure'] == '101325'
    assert page.results.get_row_at_index(7).get_title() == '吉布斯自由能 G'
    page.data['modes'][0]['imaginary'] = True
    page.model.set_selected(0); pump(.1)
    print('PASS ideal gas: geometry proposes the highest real modes, count and spin checked, G rows')

    # energy of another OUTCAR (last ionic step), errors, cancel, missing ASE
    page.read_energy(str(work/'other'/'OUTCAR'))
    assert wait(lambda: page.task is None) and page.energy.get_text() == '-20.25', page.status.get_text()
    page.read_energy(str(outcar))
    assert wait(lambda: page.task is None) and page.status.has_css_class('error') and page.energy.get_text() == '-20.25'
    page.temperature.set_text('-5')
    assert page.compute() is None and '正数' in page.status.get_text()
    page.temperature.set_text('1234')
    page.compute(); pump(.2)
    page.cancel()
    assert page.task is None and page.status.get_text() == '已取消。' and page.compute_button.get_sensitive()
    page.temperature.set_text('999')
    page.compute()
    assert wait(lambda: page.task is None) and page.hint.get_visible()
    page.temperature.set_text('298.15')
    print('PASS energy from another OUTCAR, input errors, cancel, install hint when ASE is missing')

# closing the animation tab stops the animation; another folder has no OUTCAR
page.modes.get_row_at_index(3).emit('activated'); pump(.2)
window.tabs.close_page(window.tabs.get_page(page.animation)); pump(.3)
assert wait(lambda: page.timer is None) and not page.play_button.get_active()
window.open_file(str(work/'plain'/'POSCAR'))
assert wait(lambda: window.loading == 0 and window.analysis_document() is not structure.document)
assert wait(lambda: '读不到数据' in page.source.get_text()) and 'OUTCAR' in page.source.get_text()
assert page.data is None and not page.compute_button.get_sensitive()
print('V2 analysis batch 3 (vibrations, animation, displacement, thermochemistry): OK')
