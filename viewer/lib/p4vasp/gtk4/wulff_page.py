"""Desktop Wulff panel. Only the isolated worker imports ASE."""
import json
from pathlib import Path
import sys

from p4vasp.ase_bulk import BulkTask
from p4vasp.gtk4 import Gtk
from p4vasp.gtk4.crystal_pages import WorkerPage, dropdown
from p4vasp.gtk4.model_panel import caption
from p4vasp.i18n import tr
from p4vasp.model_worker import scientific_python

ROOT = Path(__file__).resolve().parents[4]


def command():
    return [scientific_python('ase') or sys.executable, str(ROOT/'brain/wulff.py')]


class WulffPage(WorkerPage):
    title = tr('Wulff Construction')

    def __init__(self, window):
        super().__init__(window)
        catalog = ROOT/'viewer/data/wulff.json'
        if not catalog.is_file() or not (ROOT/'brain/wulff.py').is_file():
            self.box.append(caption(tr('Wulff Construction requires the full Q-Robot checkout.')))
            return
        self.data = json.loads(catalog.read_text(encoding='utf8'))
        self.symbols = list(self.data['metals'])
        self.element = dropdown(self.symbols, self.symbols.index('Pt'))
        self.mode = dropdown([tr('Atom count'), tr('Diameter (nm)')])
        self.target = self.entry('300')
        self.vacuum = self.entry('8')
        group = self.boxed()
        self.row(group, tr('Element'), self.element)
        self.row(group, tr('Match by'), self.mode)
        self.row(group, tr('Target'), self.target)
        self.row(group, tr('Vacuum per side (Å)'), self.vacuum)
        self.detail = caption('')
        self.box.append(self.detail)
        self.box.append(Gtk.LinkButton(uri=self.data['source'], label=tr('Surface energies · Tran et al.')))
        self.box.append(caption(tr('Closest complete cluster. Diameter spans the outermost atom centers. '
                                   'Ideal clean facets only. Relax the cluster before comparing energies.')))
        bar = Gtk.Box(spacing=6)
        self.build_button = Gtk.Button(label=tr('Build cluster'), hexpand=True)
        self.build_button.add_css_class('suggested-action')
        self.cancel_button = Gtk.Button(label=tr('Cancel'))
        bar.append(self.build_button)
        bar.append(self.cancel_button)
        self.box.append(bar)
        self.result_section(tr('Save POSCAR and wulff.json'))
        self.build_button.connect('clicked', lambda *_: self.build())
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        self.element.connect('notify::selected', self.changed)
        self.mode.connect('notify::selected', self.changed)
        for field in (self.target, self.vacuum):
            field.connect('changed', self.changed)
        self.changed()
        self.set_busy(False)

    def changed(self, widget=None, *args):
        self.clear_result('')
        if widget is self.mode:
            self.target.set_text('2.0' if self.mode.get_selected() else '300')
        self.symbol = self.symbols[self.element.get_selected()]
        record = self.data['metals'][self.symbol]
        energies = record['surface_J_m2']
        values = [f'({h}) {g:.3f}' for h, g in energies.items()]
        rows = ['    '.join(values[i:i+2]) for i in range(0, len(values), 2)]
        self.detail.set_text(f"{self.symbol} · {record['lattice'].upper()} · a = {record['lattice_A']:.2f} Å"
                             f"\n{len(values)} facet families · γ (J/m²)\n" + '\n'.join(rows))

    def set_busy(self, busy):
        for widget in (self.element, self.mode, self.target, self.vacuum, self.build_button):
            widget.set_sensitive(not busy)
        self.cancel_button.set_sensitive(busy)
        for widget in (self.open_button, self.save_button):
            widget.set_sensitive(not busy and self.result is not None)

    def build(self):
        if self.task:
            return
        try:
            request = dict(element=self.symbol, vacuum=float(self.vacuum.get_text()))
            if self.mode.get_selected():
                request['diameter'] = float(self.target.get_text())
            else:
                request['atoms'] = int(self.target.get_text())
        except ValueError:
            self.set_status(tr('Check the target and vacuum. Atom count must be an integer.'), error=True)
            return
        task = BulkTask(request, self.callback(self.built), command_factory=command, label=self.title)
        return self.run(task, tr('Comparing Wulff shells…'))

    def built(self, result):
        name = f"{result['element']}{result['atoms']}"
        sizes = ' / '.join(f'{v:.5g}' for v in result['candidates'])
        self.set_status(tr('Cluster ready'))
        text = f"{name} · {result['diameter_nm']:.4f} nm\nTarget {result['target']} {result['unit']} · Candidates {sizes}"
        self.show_result(result, text, 'Wulff · '+name)

    def save(self):
        if self.result is None:
            return
        metadata = self.result.copy()
        contents = {'POSCAR': metadata.pop('poscar'), 'wulff.json': json.dumps(metadata, indent=2)+'\n'}
        self.save_folder(self.title, f"{metadata['element']}{metadata['atoms']}_wulff",
                         self.summary.get_text(), contents, 'POSCAR, wulff.json')
