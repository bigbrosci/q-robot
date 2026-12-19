"""Run · Pre-relax a tab's structure with a force field.

New in V2 (1.x has only the command line). The structure shown in the chosen tab is
relaxed in the background by bin/mlip_relax.py with the model's own environment
(`p4vasp.mlip_task`); the steps open as an unsaved trajectory tab (优化前 / 优化后 /
优化步), and 保存到新文件夹 writes the relaxed POSCAR, the input and the relax record.
Model energies are not VASP energies; the page says so.
"""
from pathlib import Path
from p4vasp.i18n import tr
import re
import time

from p4vasp.gtk4 import GLib, Gtk
from p4vasp import structure_ops
from p4vasp.gtk4.crystal_pages import WorkerPage, dropdown, safe_name
from p4vasp.gtk4.model_panel import InputFolderDialog, caption, short_error
from p4vasp.mlip_task import DEVICES, MODELS, OPTIMIZERS, TASKS

MISSING = re.compile(r'install-mlip|no (mace|fairchem) installation|environment', re.I)
BACKENDS = {'mace': 'MACE', 'fairchem': 'FAIR Chemistry', 'emt': 'ASE', 'uff': 'RDKit'}


class RelaxPage(WorkerPage):
    """预优化: source tab, model, optimizer settings; 开始 runs p4v relax; trajectory tab; save folder."""
    title = tr('Pre-relax')
    missing = MISSING

    def __init__(self, window, backend):
        from p4vasp.mlip_launcher import backend_of
        self.backend = backend
        self.models = [(key, label) for key, label in MODELS if backend_of(key) == backend]
        super().__init__(window)
        self._syncing = False
        self.views = []
        self.timer = None
        if backend == 'uff':
            self.box.append(caption(tr('One isolated neutral molecule with explicit hydrogens. Bonds are inferred from coordinates.')))
        elif backend == 'emt':
            self.box.append(caption(self.models[0][1]))
        else:
            self.box.append(caption(tr('Force-field energies are not VASP energies; use only the relaxed structure.')))

        self.heading(tr('Structure'))
        self.source = Gtk.DropDown.new_from_strings([])
        self.manual_view = None
        self.source.connect('notify::selected', self.source_changed)
        self.box.append(self.source)
        self.box.append(caption(tr('Uses the frame currently shown in this tab; atoms fixed in the POSCAR (F F F) stay in place.')))

        self.model = dropdown([label for _, label in self.models])
        self.model.connect('notify::selected', lambda *_: self.changed())
        self.task_choice = dropdown([label for _, label in TASKS])
        self.task_choice.connect('notify::selected', lambda *_: self.changed())
        self.device = dropdown([tr('Auto'), 'CPU', tr('CUDA (NVIDIA GPU)')])
        self.device.connect('notify::selected', lambda *_: self.changed())
        if backend in ('mace', 'fairchem'):
            self.heading(tr('Force field'))
            group = self.boxed()
            if len(self.models) > 1:
                self.row(group, tr('Model'), self.model, subtitle=tr('The model is downloaded automatically on first use'))
            else:
                self.row(group, self.models[0][1], subtitle=tr('The model is downloaded automatically on first use'))
            if backend == 'fairchem':
                self.row(group, tr('Task'), self.task_choice, subtitle=tr('Required for UMA: oc20 for surfaces + adsorbates, omat for bulk'))
            self.row(group, tr('Device'), self.device)
        else:
            self.device.set_selected(1)

        self.heading(tr('Optimization'))
        group = self.boxed()
        self.fmax = self.entry('0.05', 6)
        self.row(group, 'fmax (eV/Å)', self.fmax, subtitle=tr('Only movable atoms are counted'))
        self.steps = self.entry('500', 6)
        self.row(group, tr('Maximum steps'), self.steps)
        self.optimizer = dropdown(OPTIMIZERS)
        self.row(group, tr('Optimizer'), self.optimizer)
        self.cell = Gtk.Switch()
        if backend != 'uff':
            self.row(group, tr('Also relax the cell'), self.cell, subtitle=tr('For bulk only (FrechetCellFilter)'))
        self.single = Gtk.Switch()
        self.row(group, tr('Single point only'), self.single, subtitle=tr('Gives only the energy and maximum force; no optimization, no new tab'))
        for widget in (self.fmax, self.steps):
            widget.connect('changed', lambda *_: self.changed())
        for widget in (self.cell, self.single):
            widget.connect('notify::active', lambda *_: self.changed())
        self.optimizer.connect('notify::selected', lambda *_: self.changed())

        line = Gtk.Box(spacing=6, homogeneous=True)
        self.build_button = Gtk.Button(label=tr('Start pre-relax'))
        self.build_button.add_css_class('suggested-action')
        self.build_button.connect('clicked', lambda *_: self.build())
        self.cancel_button = Gtk.Button(label=tr('Cancel'), sensitive=False)
        self.cancel_button.connect('clicked', lambda *_: self.cancel())
        line.append(self.build_button)
        line.append(self.cancel_button)
        self.box.append(line)
        self.result_section(tr('Creates a folder with the relaxed POSCAR, the original POSCAR_initial, the trajectory relax_mlip.traj and the record relax_mlip.json'),
                            note=tr('Saves the force-field-relaxed structure; any frame seen in the trajectory tab can also be saved on its own with “Save as POSCAR…” (Ctrl+S).'))
        self.open_button.set_label(tr('Open the trajectory tab again'))
        window.tabs.connect('notify::n-pages', lambda *_: self.refresh_tabs())
        self.connect('map', lambda *_: self.refresh_tabs())
        self.set_busy(False)

    # ---- inputs ------------------------------------------------------------------------
    def source_changed(self, *_):
        if not self._syncing:
            view = self.chosen_view()
            self.manual_view = None if isinstance(view, Path) else view
            self.changed()

    def refresh_tabs(self):
        views = self.window.structure_views()
        tabs = self.window.tabs
        titles = [tabs.get_page(view).get_title() for view in views]
        if self.manual_view not in views:
            self.manual_view = None
        current = self.manual_view or self.chosen_view()
        prepared = self.window.input_panel.prepared_folder
        if prepared:
            views.insert(0, prepared/'POSCAR')
            titles.insert(0, tr('Inputs Prep.') + ' · ' + prepared.name + '/POSCAR')
            current = self.manual_view or views[0]
        if current not in views:
            current = self.window.current_view()
        self._syncing = True
        try:
            self.views = views
            self.source.set_model(Gtk.StringList.new(titles))
            self.source.set_selected(views.index(current) if current in views else Gtk.INVALID_LIST_POSITION)
        finally:
            self._syncing = False

    def chosen_view(self):
        index = self.source.get_selected()
        return self.views[index] if index < len(self.views) else None

    def changed(self):
        if hasattr(self, 'summary'):
            self.clear_result(tr('Please pre-relax again.'))

    def request(self):
        from p4vasp.mlip_task import options
        view = self.chosen_view()
        if view is None:
            raise ValueError(tr('Open or create a structure tab first, then choose it.'))
        request = options(self.models[self.model.get_selected()][0], TASKS[self.task_choice.get_selected()][0],
                          self.fmax.get_text(), self.steps.get_text(), OPTIMIZERS[self.optimizer.get_selected()],
                          self.cell.get_active(), self.single.get_active(), DEVICES[self.device.get_selected()])
        if isinstance(view, Path):
            poscar = view.read_text(encoding='utf-8')
        else:
            from p4vasp.gtk4.input_panel import frame_poscar
            poscar = frame_poscar(self.window, view)
        return request, poscar, view

    # ---- worker ------------------------------------------------------------------------
    def set_busy(self, busy):
        self.window.run_panel.method.set_sensitive(not busy)
        self.build_button.set_sensitive(not busy)
        self.cancel_button.set_sensitive(busy)
        has_tab = self.result is not None and not self.result.get('mode', '').startswith('single')
        for button in (self.open_button, self.save_button):
            button.set_sensitive(not busy and has_tab)

    def build(self):
        from p4vasp.mlip_task import RelaxTask, install_target
        if self.task is not None:
            return None
        try:
            request, poscar, view = self.request()
        except (ValueError, OSError) as error:
            self.set_status(str(error), error=True)
            return None
        self.dependency = BACKENDS[request['backend']]
        if self.backend in ('uff', 'emt'):
            self.install_script, self.install_args = 'install-science.sh', ''
        else:
            self.install_script, self.install_args = 'install-mlip.sh', '%s --cpu' % install_target(request['backend'])
        if isinstance(view, Path):
            self.source_title = view.parent.name + '/POSCAR'
            self.source_folder = str(view.parent)
        else:
            self.source_title = view.document['title']
            self.source_folder = self.window._folder(view.document) if view.document['path'] else None
        if self.result is not None:
            self.discard()
            self.result = None
            self.summary.set_text(tr('No result yet.'))
        self.started = time.monotonic()
        text = tr('Running %s: %s (%s)…') % (request['model'], tr('Single point') if request['single'] else tr('Pre-relax'), self.source_title)
        task = self.run(RelaxTask(poscar, request, self.callback(self.built)), text)
        self.timer = GLib.timeout_add_seconds(1, self.tick, text)
        return task

    def tick(self, text):
        if self.task is None:
            self.timer = None
            return GLib.SOURCE_REMOVE
        if self.backend in ('uff', 'emt'):
            return GLib.SOURCE_CONTINUE
        self.set_status(tr('%s %d s elapsed; the first run downloads the model first.') % (text, time.monotonic()-self.started))
        return GLib.SOURCE_CONTINUE

    def built(self, result):
        lines = [tr('%s · %d atoms (%d fixed) · %s (%s %s, %s) · %.1f s') % (
            result['formula'], result['natoms'], result['fixed_atoms'], result['model'], result['backend'],
            result.get('backend_version') or '', result['device'], result['seconds'])]
        if result['mode'] == 'single point':
            lines.append(tr('Single point: E = %.6f eV, max force %.4f eV/Å') % (result['e_eV'], result['fmax_eV_per_A']))
            self.result = result
            self.summary.set_text('\n'.join(lines+[tr('Force-field energies are not VASP energies.')]))
            self.set_busy(False)
            self.set_status(tr('Single point done (no files written, no tab opened).'))
            return
        state = tr('Converged') if result['converged'] else tr('Not converged')
        lines.append(tr('%s: %d steps, E %.6f → %.6f eV, max force %.4f → %.4f eV/Å (target %g)') % (
            state, result['steps'], result['e_initial_eV'], result['e_final_eV'], result['fmax_initial_eV_per_A'],
            result['fmax_final_eV_per_A'], result['fmax_target_eV_per_A']))
        if result.get('cell_relaxed') and result.get('volume_A3'):
            lines.append(tr('The cell was relaxed too; volume %.2f Å³') % result['volume_A3'])
        if len(result['frames']) < result['steps']+1:
            lines.append(tr('The trajectory is long, so the tab holds %d evenly spaced frames (first and last included).') % len(result['frames']))
        lines.append(tr('Force-field energies are not VASP energies; use only the relaxed structure.'))
        view = self.show_result(result, '\n'.join(lines), tr('%s pre-relaxed (%s)') % (self.source_title, result['model']))
        if view is not None:
            self.set_status(tr('%s. The trajectory is open in a new tab; use “Save to a new folder…” to write the relaxed POSCAR.') % (
                tr('Converged') if result['converged'] else tr('Did not converge within %d steps; the structure was written anyway') % result['steps']),
                error=not result['converged'])

    def open_result(self):
        if self.result is None or 'frames' not in self.result:
            return None
        try:
            structures = [structure_ops.parse_poscar(text) for text in self.result['frames']]
        except Exception as error:
            self.set_status(tr('Cannot read the relaxation trajectory: %s') % short_error(error), error=True)
            return None
        self.result_view = self.window.open_trajectory(
            structures, self.result_title, tr('MLIP relaxation steps (%d frames)') % len(structures), self.source_folder,
            (tr('Before relaxation'), tr('After relaxation')))
        return self.result_view

    def discard(self):
        """Remove the scratch folder of the previous result."""
        import shutil
        if self.result and self.result.get('folder'):
            shutil.rmtree(self.result['folder'], ignore_errors=True)

    def clear_result(self, text):
        if self.result is not None:
            self.discard()
        super().clear_result(text)

    def shutdown(self):
        super().shutdown()
        self.discard()

    # ---- output ------------------------------------------------------------------------
    def save(self):
        from p4vasp.ase_neb import write_folders
        from p4vasp.mlip_task import save_contents
        if self.result is None or 'frames' not in self.result:
            return None
        try:
            contents = save_contents(self.result)
        except OSError as error:
            self.set_status(tr('The temporary result is gone: %s Please pre-relax again.') % short_error(error), error=True)
            return None
        name = '%s_mlip' % safe_name(self.source_title.split('/')[0] or 'structure')

        def done(target):
            self.directory = target.parent
            self.set_status(tr('Wrote POSCAR (relaxed), POSCAR_initial, relax_mlip.traj and relax_mlip.json in %s. Add INCAR, KPOINTS and POTCAR, then continue relaxing with VASP.') % target)
            self.window.toast(tr('Saved the pre-relax result to %s') % target, tr('Open POSCAR'), 'win.open-recent', str(target/'POSCAR'))
        self.dialog = InputFolderDialog(self.window, tr('Save pre-relax result'), name, self.directory or self.source_folder or GLib.get_home_dir(),
                                        tr('Creates a folder with the relaxed POSCAR, the original POSCAR_initial, the trajectory and the record (%s).') % self.result['model'],
                                        lambda parent, folder: write_folders(contents, parent, folder), done)
        self.dialog.present(self.window)
        return self.dialog
