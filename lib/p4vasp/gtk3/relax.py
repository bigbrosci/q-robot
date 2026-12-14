"""Models › AI pre-relax: relax a structure with a machine-learned force field (`p4v relax`).

Same as V2 建模 · 预优化 (since 1.3.0): the structure of an open system (the frame
shown in Show, its initial or its final structure) is relaxed in the background by
bin/mlip_relax.py with the model's own environment (shared `p4vasp.mlip_task`); the
steps play in the viewer on the right, “Save to a new folder…” writes the relaxed
POSCAR, POSCAR_initial and the relax record, and “Open in p4vasp” adds the saved
POSCAR to the Structures list. Force-field energies are not VASP energies.
"""
from io import StringIO
from pathlib import Path
import re
import shlex
import shutil
import sys
import time

from p4vasp.gtk3 import Gtk, GLib
from p4vasp.gtk3.neb import NebViewer, parse_poscar
from p4vasp.i18n import tr
from p4vasp.mlip_task import DEVICES, MODELS, OPTIMIZERS, TASKS

MISSING = re.compile(r'install-mlip|no (mace|fairchem) installation|environment', re.I)
FRAMES = (('shown', 'Shown in Show'), ('initial', 'Initial structure'), ('final', 'Final structure'))


def safe_name(text):
    return re.sub(r'[^A-Za-z0-9_.-]+', '_', text).strip('._') or 'structure'


def shown_structure(system):
    """The structure the Show window displays for system, or None."""
    from p4vasp.applet import applets
    from p4vasp.applet.StructureWindowApplet import StructureWindowApplet
    for applet in applets():
        if isinstance(applet, StructureWindowApplet) and applet.system is system:
            try:
                sequence = applet.getSequence()
                if sequence:
                    return sequence[max(0, min(int(applet.index), len(sequence)-1))]
            except Exception:
                continue
    return None


def structure_of(system, which):
    """(Structure, description) of an open system: Show's frame, initial or final."""
    if which == 'shown':
        structure = shown_structure(system)
        if structure is not None:
            return structure, tr(dict(FRAMES)['shown'])
        which = 'initial'
    structure = system.FINAL_STRUCTURE if which == 'final' else None
    if structure is None or not len(structure):
        structure, which = system.INITIAL_STRUCTURE, 'initial'
    if structure is None or not len(structure):
        raise ValueError(tr('%s has no structure.') % system.NAME)
    return structure, tr(dict(FRAMES)[which])


class RelaxPage(Gtk.Paned):
    def __init__(self):
        super().__init__(orientation=Gtk.Orientation.HORIZONTAL)
        self.result = None
        self.task = None
        self.alive = True
        self.saved = None
        self.directory = None
        self.timer = None
        self.systems = []
        controls = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8)
        controls.set_border_width(8)
        intro = Gtk.Label(xalign=0, label='Quickly pre-relax a structure on this computer with a machine-learning force field (MACE, Meta UMA) to get a starting structure for VASP (same as the p4v relax command). Force-field energies are not VASP energies; only the relaxed structure is used, and VASP has the final word.')
        intro.set_line_wrap(True); intro.set_max_width_chars(60)
        controls.pack_start(intro, False, False, 0)

        grid = Gtk.Grid(column_spacing=10, row_spacing=8)
        self.source = Gtk.ComboBoxText()
        self.source.set_hexpand(True)
        self.source_handler = self.source.connect('changed', self.changed)
        refresh = Gtk.Button(label='Refresh')
        refresh.set_tooltip_text('Read the list of open systems again')
        refresh.connect('clicked', lambda *_: self.refresh_systems())
        self.frame = Gtk.ComboBoxText()
        for key, label in FRAMES:
            self.frame.append(key, label)
        self.frame.set_active_id('shown')
        self.frame.connect('changed', self.changed)
        self.model = Gtk.ComboBoxText()
        for key, label in MODELS:
            self.model.append(key, label)
        self.model.set_active_id(MODELS[0][0])
        self.model.set_tooltip_text('The model is downloaded automatically on first use')
        self.model.connect('changed', self.model_changed)
        self.task_choice = Gtk.ComboBoxText()
        for key, label in TASKS:
            self.task_choice.append(key, label)
        self.task_choice.set_active_id('oc20')
        self.task_choice.set_tooltip_text('Required for UMA: oc20 for surfaces + adsorbates, omat for bulk')
        self.task_choice.connect('changed', self.changed)
        self.device = Gtk.ComboBoxText()
        for key, label in zip(DEVICES, ('Auto', 'CPU', 'CUDA (NVIDIA GPU)')):
            self.device.append(key, label)
        self.device.set_active_id('auto')
        self.device.connect('changed', self.changed)
        self.fmax = Gtk.Entry(text='0.05', width_chars=6)
        self.fmax.set_tooltip_text('Only movable atoms are counted')
        self.steps = Gtk.Entry(text='500', width_chars=6)
        self.optimizer = Gtk.ComboBoxText()
        for name in OPTIMIZERS:
            self.optimizer.append(name, name)
        self.optimizer.set_active_id('BFGS')
        self.cell = Gtk.CheckButton(label='Also relax the cell')
        self.cell.set_tooltip_text('For bulk only (FrechetCellFilter)')
        self.single = Gtk.CheckButton(label='Single point only')
        self.single.set_tooltip_text('Gives only the energy and maximum force; no optimization, no new tab')
        for widget in (self.fmax, self.steps):
            widget.connect('changed', self.changed)
        for widget in (self.cell, self.single):
            widget.connect('toggled', self.changed)
        self.optimizer.connect('changed', self.changed)
        source_row = Gtk.Box(spacing=6)
        source_row.pack_start(self.source, True, True, 0)
        source_row.pack_start(refresh, False, False, 0)
        self.task_label = Gtk.Label(label='Task', xalign=0)
        for widget in (self.task_label, self.task_choice):
            widget.set_no_show_all(True)  # shown only for UMA (model_changed)
        rows = (('Structure', source_row), ('Frame', self.frame), ('Model', self.model), (self.task_label, self.task_choice),
                ('Device', self.device), ('fmax (eV/Å)', self.fmax), ('Maximum steps', self.steps), ('Optimizer', self.optimizer))
        for row, (label, widget) in enumerate(rows):
            grid.attach(label if isinstance(label, Gtk.Label) else Gtk.Label(label=label, xalign=0), 0, row, 1, 1)
            grid.attach(widget, 1, row, 1, 1)
        grid.attach(self.cell, 0, len(rows), 2, 1)
        grid.attach(self.single, 0, len(rows)+1, 2, 1)
        self.settings = grid
        controls.pack_start(grid, False, False, 0)

        actions = Gtk.FlowBox(selection_mode=Gtk.SelectionMode.NONE, column_spacing=8, row_spacing=6,
                              max_children_per_line=4, homogeneous=False)
        self.build_button = Gtk.Button(label='Start pre-relax')
        self.cancel_button = Gtk.Button(label='Cancel')
        self.save_button = Gtk.Button(label='Save to a new folder…')
        self.save_button.set_tooltip_text('Creates a folder with the relaxed POSCAR, the original POSCAR_initial, the trajectory relax_mlip.traj and the record relax_mlip.json')
        self.open_button = Gtk.Button(label='Open in p4vasp')
        self.open_button.set_tooltip_text('Add the saved relaxed POSCAR to the Structures list.')
        for button in (self.build_button, self.cancel_button, self.save_button, self.open_button):
            actions.add(button)
        controls.pack_start(actions, False, False, 0)

        self.summary = Gtk.Label(xalign=0, label='No result yet.')
        self.summary.set_line_wrap(True); self.summary.set_selectable(True); self.summary.set_max_width_chars(60)
        controls.pack_start(self.summary, False, False, 0)
        self.status = Gtk.Label(xalign=0, label='Uses the frame currently shown in this tab; atoms fixed in the POSCAR (F F F) stay in place.')
        self.status.set_line_wrap(True); self.status.set_max_width_chars(60)
        controls.pack_start(self.status, False, False, 0)
        self.install_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=4)
        self.install_caption = Gtk.Label(xalign=0)
        self.install_caption.set_line_wrap(True); self.install_caption.set_max_width_chars(60)
        self.install_command = Gtk.Entry(editable=False)
        self.install_box.pack_start(self.install_caption, False, False, 0)
        self.install_box.pack_start(self.install_command, False, False, 0)
        self.install_box.set_no_show_all(True)
        controls.pack_end(self.install_box, False, False, 0)

        left = Gtk.ScrolledWindow()
        left.set_policy(Gtk.PolicyType.NEVER, Gtk.PolicyType.AUTOMATIC)
        left.set_size_request(320, -1)
        left.add(controls)
        self.viewer = NebViewer()
        self.viewer.set_border_width(6)
        self.pack1(left, resize=False, shrink=False)
        self.pack2(self.viewer, resize=True, shrink=False)
        self.set_position(420)

        self.build_button.connect('clicked', self.build)
        self.cancel_button.connect('clicked', self.cancel)
        self.save_button.connect('clicked', self.save)
        self.open_button.connect('clicked', self.open_saved)
        self.connect('map', lambda *_: self.refresh_systems())
        self.connect('destroy', self.destroyed)
        self.refresh_systems()
        self.model_changed()
        self.set_busy(False)

    # Inputs -----------------------------------------------------------------
    def refresh_systems(self):
        """Offer the open systems; keep the chosen one, else choose the current one."""
        from p4vasp.SystemPM import systemlist, getCurrentSystemPM
        chosen = self.chosen_system()
        systems = list(systemlist())
        if chosen not in systems:
            chosen = getCurrentSystemPM()
        if systems == self.systems and chosen is self.chosen_system():
            return
        self.systems = systems
        with self.source.handler_block(self.source_handler):
            self.source.remove_all()
            for system in systems:
                self.source.append_text(str(system.NAME))
            if chosen in systems:
                self.source.set_active(systems.index(chosen))

    def chosen_system(self):
        index = self.source.get_active()
        return self.systems[index] if 0 <= index < len(self.systems) else None

    def model_changed(self, *_):
        from p4vasp.mlip_launcher import backend_of
        fairchem = backend_of(self.model.get_active_id()) == 'fairchem'
        self.task_label.set_visible(fairchem)
        self.task_choice.set_visible(fairchem)
        self.changed()

    def changed(self, *_):
        if self.result is not None:
            self.discard()
            self.result = None
            self.saved = None
            self.summary.set_text('Please pre-relax again.')
        self.set_busy(self.task is not None)

    def request(self):
        from p4vasp.mlip_task import options
        system = self.chosen_system()
        if system is None:
            raise ValueError('Open a structure first, then choose it.')
        request = options(self.model.get_active_id(), self.task_choice.get_active_id(), self.fmax.get_text(),
                          self.steps.get_text(), self.optimizer.get_active_id(), self.cell.get_active(),
                          self.single.get_active(), self.device.get_active_id())
        from p4vasp.Structure import Structure
        structure, description = structure_of(system, self.frame.get_active_id())
        stream = StringIO()
        Structure(structure).write(stream, newformat=1)
        return request, stream.getvalue(), system, description

    # Worker -------------------------------------------------------------------
    def set_busy(self, busy):
        relaxed = self.result is not None and 'frames' in self.result
        self.settings.set_sensitive(not busy)
        self.build_button.set_sensitive(not busy)
        self.cancel_button.set_sensitive(busy)
        self.save_button.set_sensitive(not busy and relaxed)
        self.open_button.set_sensitive(not busy and self.saved is not None)

    def show_install(self, backend):
        from p4vasp.mlip_task import install_target
        import p4vasp
        target = install_target(backend)
        script = Path(p4vasp.p4vasp_home).resolve()/'install'/'install-mlip.sh'
        if sys.platform != 'win32' and not getattr(sys, 'frozen', False) and script.is_file():
            self.install_caption.set_text(tr('%s missing? Copy this command and run it in your Linux/macOS terminal:') % (
                'FAIR Chemistry' if target == 'fairchem' else 'MACE'))
            self.install_command.set_text('bash %s %s --cpu' % (shlex.quote(str(script)), target))
            self.install_command.show()
        else:
            self.install_caption.set_text('Installing the force fields requires a Linux/macOS source checkout.')
            self.install_command.hide()
        self.install_caption.show()
        self.install_box.show()

    def build(self, *_):
        from p4vasp.mlip_task import RelaxTask
        if self.task is not None:
            return None
        try:
            request, poscar, system, description = self.request()
        except ValueError as error:
            self.status.set_text(str(error))
            return None
        self.changed()
        self.install_box.hide()
        self.source_name = str(system.NAME)
        try:
            self.source_folder = Path(system.PATH)
        except Exception:
            self.source_folder = None
        self.backend = request['backend']
        task = RelaxTask(poscar, request, lambda result, error: GLib.idle_add(self.finished, task, result, error))
        self.task = task
        self.started = time.monotonic()
        mode = tr('Single point') if request['single'] else tr('Pre-relax')
        text = tr('Running %s: %s (%s)…') % (request['model'], mode, '%s · %s' % (self.source_name, description))
        self.status.set_text(text)
        self.timer = GLib.timeout_add_seconds(1, self.tick, text)
        self.set_busy(True)
        task.start()
        return task

    def tick(self, text):
        if self.task is None or not self.alive:
            self.timer = None
            return False
        self.status.set_text(tr('%s %d s elapsed; the first run downloads the model first.') % (text, time.monotonic()-self.started))
        return True

    def finished(self, task, result, error):
        if not self.alive or self.task is not task:
            return False
        self.task = None
        if error:
            self.result = None
            self.status.set_text(error)
            if MISSING.search(error):
                self.show_install(self.backend)
            self.set_busy(False)
            return False
        self.result = result
        self.summary.set_text(self.describe(result))
        if result['mode'] == 'single point':
            self.status.set_text(tr('Single point done (no files written, no tab opened).'))
        else:
            frames = [(self.frame_label(i, step, len(result['frames'])), parse_poscar(text))
                      for i, (step, text) in enumerate(zip(result['frame_steps'], result['frames']))]
            self.viewer.set_frames(frames, index=len(frames)-1)
            state = tr('Converged') if result['converged'] else \
                tr('Did not converge within %d steps; the structure was written anyway') % result['steps']
            self.status.set_text('%s. %s' % (state, tr('Step or play the relaxation on the right, then save the relaxed POSCAR to a new folder.')))
        self.set_busy(False)
        return False

    @staticmethod
    def frame_label(index, step, count):
        if index == 0:
            return tr('Before relaxation')
        if index == count-1:
            return '%s · %s' % (tr('After relaxation'), tr('Step %d') % step)
        return tr('Step %d') % step

    def describe(self, result):
        lines = [tr('%s · %d atoms (%d fixed) · %s (%s %s, %s) · %.1f s') % (
            result['formula'], result['natoms'], result['fixed_atoms'], result['model'], result['backend'],
            result.get('backend_version') or '', result['device'], result['seconds'])]
        if result['mode'] == 'single point':
            lines.append(tr('Single point: E = %.6f eV, max force %.4f eV/Å') % (result['e_eV'], result['fmax_eV_per_A']))
            lines.append(tr('Force-field energies are not VASP energies.'))
            return '\n'.join(lines)
        state = tr('Converged') if result['converged'] else tr('Not converged')
        lines.append(tr('%s: %d steps, E %.6f → %.6f eV, max force %.4f → %.4f eV/Å (target %g)') % (
            state, result['steps'], result['e_initial_eV'], result['e_final_eV'], result['fmax_initial_eV_per_A'],
            result['fmax_final_eV_per_A'], result['fmax_target_eV_per_A']))
        if result.get('cell_relaxed') and result.get('volume_A3'):
            lines.append(tr('The cell was relaxed too; volume %.2f Å³') % result['volume_A3'])
        if len(result['frames']) < result['steps']+1:
            lines.append(tr('The trajectory is long, so the tab holds %d evenly spaced frames (first and last included).') % len(result['frames']))
        lines.append(tr('Force-field energies are not VASP energies; use only the relaxed structure.'))
        return '\n'.join(lines)

    def cancel(self, *_):
        if self.task is not None:
            self.task.cancel()
            self.cancel_button.set_sensitive(False)
            self.status.set_text('Cancelling the pre-relaxation…')

    def discard(self):
        """Remove the scratch folder of the previous result."""
        if self.result and self.result.get('folder'):
            shutil.rmtree(self.result['folder'], ignore_errors=True)

    # Output -------------------------------------------------------------------
    def save(self, *_):
        from p4vasp.ase_neb import write_folders
        from p4vasp.gtk3.single_atom import InputFolderDialog
        from p4vasp.mlip_task import save_contents
        if self.result is None or 'frames' not in self.result:
            return None
        try:
            contents = save_contents(self.result)
        except OSError as error:
            self.status.set_text(tr('The temporary result is gone: %s Please pre-relax again.') % (error.strerror or error))
            return None
        parent = self.directory or self.source_folder or Path.home()
        output = InputFolderDialog(self.parent_window(), 'relax', parent, title=tr('Save pre-relax result'),
                                   folder_name='%s_mlip' % safe_name(self.source_name),
                                   summary=tr('Creates a folder with the relaxed POSCAR, the original POSCAR_initial, the trajectory and the record (%s).') % self.result['model'],
                                   writer=lambda folder, name: write_folders(contents, folder, name),
                                   action_label='Save').run()
        if output is not None:
            self.saved = Path(output)
            self.directory = self.saved.parent
            self.status.set_text(tr('Wrote POSCAR (relaxed), POSCAR_initial, relax_mlip.traj and relax_mlip.json in %s. Add INCAR, KPOINTS and POTCAR, then continue relaxing with VASP.') % output)
            self.set_busy(False)
        return output

    def open_saved(self, *_):
        if self.saved is None:
            return
        from p4vasp.applet import getAppletFrame
        frame = getAppletFrame()
        if frame is None or not hasattr(frame, 'openDroppedPaths'):
            self.status.set_text('Open %s with File › Open.' % (self.saved/'POSCAR'))
            return
        frame.openDroppedPaths([str(self.saved/'POSCAR')])
        self.status.set_text('Opened %s in the Structures list.' % (self.saved/'POSCAR'))

    def parent_window(self):
        window = self.get_toplevel()
        return window if isinstance(window, Gtk.Window) else None

    def destroyed(self, *_):
        self.alive = False
        self.viewer.stop()
        if self.task is not None:
            self.task.cancel()
        self.discard()
