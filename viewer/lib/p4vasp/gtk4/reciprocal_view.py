"""分析 · k-points and Brillouin zone: 1.x Analysis › View k-points as a display of the GL view.

1.x opened a separate GLUT window (KpointsViewerApplet). Decision of 2026-12-14
(user: K 点合并进 GL): the zone, k-points and path are drawn by the V2 structure
view itself (OpenGL, or the Cairo fallback), in a centre tab opened from 分析, with
the same mouse (rotate, zoom, pan, Space picks a point). Geometry: p4vasp.brillouin.

- ReciprocalView: a StructureView whose "atoms" are Γ, k-points, high-symmetry
  points and reciprocal lattice points, whose "cell" is the zone edges and whose
  "bonds" are the path; labels and the b1 b2 b3 arrows are drawn on top.
- ReciprocalTab: the centre tab (toolbar, view, status with the picked points);
  attribute `source` (not `document`), like the plot tabs.
- ReciprocalPage: the page in 分析 (cell, what to show, summary, 显示).
"""
import math
import os

from p4vasp import brillouin
from gi.repository import Pango

from p4vasp.gtk4 import GLib, Gio, Gtk
from p4vasp.gtk4.analysis_panel import AnalysisPage
from p4vasp.gtk4.model_panel import caption
from p4vasp.gtk4.structure_view import StructureView
from p4vasp.i18n import punct, tr

KIND_NAMES = dict(gamma='Γ', kpoint=tr('k-points'), special=tr('High-symmetry points'), lattice=tr('Reciprocal lattice points'))
ZONE_COLOR = (.82, .2, .2)  # 1.x drew the zone in red


class ReciprocalView(StructureView):
    document = None

    def __init__(self, renderer=None):
        super().__init__(renderer)
        self.default_zoom = 1.
        self.cell_color = ZONE_COLOR
        self.show_legend = True
        self.scene = None
        self.set_size_request(300, 260)

    def set_scene(self, scene, keep_camera=False):
        """Show brillouin.scene(); keep_camera keeps rotation and zoom (options changed)."""
        rotation, zoom, pan = self.rotation, self.zoom, self.pan
        n = len(scene['positions'])
        self.scene = scene
        self.data = dict(symbols=[KIND_NAMES[k] for k in scene['kinds']], positions=scene['positions'],
                         cell=[[0., 0., 0.]]*3, constrained=set())
        self.positions = scene['positions']
        self.constrained = set()
        self.colors = scene['colors']
        self.radii = scene['radii']
        self.ball_radii = [r/max(self.radius_factor, 1e-6) for r in scene['radii']]
        self.indices, self.offsets = list(range(n)), [(0., 0., 0.)]*n
        self.cell_edges = scene['edges']
        self.bonds = list(scene['bonds'])
        self.bond_radius = .07
        self.hidden = set()
        self.selected.setSelection([])
        self.fit(self.positions)
        if keep_camera:
            self.rotation, self.zoom, self.pan = rotation, zoom, pan
        else:
            self.zoom = self.default_zoom
        self.queue_draw()
        if self.on_selection is not None:
            self.on_selection(self)

    def set_repeats(self, repeats):
        pass  # one zone

    def draw_annotations(self, cr):
        scene = self.scene
        if scene is None:
            return
        theme_text = (.15, .15, .2) if self.modern('background') else (0., 0., 0.)
        cr.select_font_face('Sans', 0, 1)
        if scene['axes']:
            origin = self.project((0., 0., 0.))
            for end, text in scene['axes']:
                tip = self.project(end)
                length = math.hypot(tip[0]-origin[0], tip[1]-origin[1])
                if length < 2:
                    continue
                ux, uy = (tip[0]-origin[0])/length, (tip[1]-origin[1])/length
                head = min(10., .4*length)
                cr.set_source_rgb(.3, .35, .55)
                cr.set_line_width(1.6)
                cr.move_to(*origin[:2])
                cr.line_to(tip[0]-ux*head, tip[1]-uy*head)
                cr.stroke()
                cr.move_to(*tip[:2])
                cr.line_to(tip[0]-ux*head-uy*head*.45, tip[1]-uy*head+ux*head*.45)
                cr.line_to(tip[0]-ux*head+uy*head*.45, tip[1]-uy*head-ux*head*.45)
                cr.close_path()
                cr.fill()
                self._label(cr, tip[0]+ux*8, tip[1]+uy*8, text, (.3, .35, .55))
        cr.set_font_size(13)
        for index, text in scene['labels']:
            if index in self.hidden:
                continue
            x, y, z = self.project(self.positions[index])
            self._label(cr, x+9, y-9, text, theme_text)
        count = scene['kinds'].count('kpoint')
        info = tr('%d k-points | zone: %d faces') % (count, len(scene['zone']['faces']))
        if self.modern('background'):
            self.draw_legend(cr)
            self.draw_info(cr, info)
        else:
            cr.set_source_rgb(.3, .3, .3)
            cr.move_to(10, self.get_allocated_height()-12)
            cr.show_text(info)

    @staticmethod
    def _label(cr, x, y, text, color):
        cr.set_font_size(13)
        extents = cr.text_extents(text)
        x -= extents.width/2
        y += extents.height/2
        cr.move_to(x, y)
        cr.text_path(text)
        cr.set_source_rgba(1., 1., 1., .85)
        cr.set_line_width(3.)
        cr.stroke()
        cr.set_source_rgb(*color)
        cr.move_to(x, y)
        cr.show_text(text)


class ReciprocalTab(Gtk.Box):
    """Centre tab: toolbar (fit, views, save PNG), the reciprocal view and the picked points."""
    plot_key = 'kpoints'

    def __init__(self, window, source, scene, name):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window, self.source, self.name = window, source, name
        bar = Gtk.Box(spacing=6, margin_top=6, margin_bottom=6, margin_start=8, margin_end=8)
        fit = Gtk.Button(icon_name='zoom-fit-best-symbolic', tooltip_text=tr('Fit to window'))
        fit.connect('clicked', lambda *_: self.view.fit_view())
        bar.append(fit)
        views = Gtk.Box(css_classes=['linked'])
        for key, label, tip in (('top', tr('Along z'), tr('Look along kz (down z)')), ('front', tr('Along y'), tr('Look along ky')),
                                ('side', tr('Along x'), tr('Look along kx'))):
            button = Gtk.Button(label=label, tooltip_text=tip)
            button.connect('clicked', lambda *_, k=key: self.view.set_view(k))
            views.append(button)
        bar.append(views)
        self.save_button = Gtk.Button(label=tr('Save image (PNG)…'))
        self.save_button.connect('clicked', lambda *_: self.save())
        bar.append(self.save_button)
        hint = caption(tr('Left-drag rotates, wheel zooms, middle button pans; Space on a point shows its coordinates'))
        hint.set_hexpand(True)
        hint.set_xalign(1)
        hint.set_wrap(False)
        hint.set_ellipsize(Pango.EllipsizeMode.END)
        hint.set_tooltip_text(hint.get_text())
        bar.append(hint)
        self.append(bar)
        self.view = ReciprocalView()
        self.view.on_selection = self.picked
        self.append(self.view)
        self.status = caption('')
        self.status.set_margin_start(8)
        self.status.set_margin_bottom(4)
        self.status.set_selectable(True)
        self.append(self.status)
        self.view.set_scene(scene)

    def set_scene(self, scene, keep_camera=True):
        self.view.set_scene(scene, keep_camera)

    def picked(self, view):
        scene = view.scene
        atoms = view.selected_atoms()
        if scene is None or not atoms:
            self.status.set_text(tr('Space on a point (or Shift+drag a box) shows its coordinates; Esc clears.'))
            return
        texts = [scene['info'][i] for i in atoms[:6] if i < len(scene['info'])]
        more = len(atoms)-len(texts)
        self.status.set_text('; '.join(texts)+(tr(' … and %d more') % more if more > 0 else ''))

    def save(self):
        folder = self.source.get('folder') or (os.path.dirname(self.source['path']) if self.source.get('path') else None)
        dialog = Gtk.FileDialog(title=tr('Save image (PNG)…'), modal=True, initial_name='%s.png' % self.name)
        if folder and os.path.isdir(folder):
            dialog.set_initial_folder(Gio.File.new_for_path(folder))

        def done(dialog, result):
            try:
                target = dialog.save_finish(result)
            except GLib.Error:
                return
            if target is not None and target.get_path():
                self.save_to(target.get_path())
        dialog.save(self.window, None, done)
        self.save_dialog = dialog
        return dialog

    def save_to(self, path):
        """The view as shown (GL or Cairo) into a PNG."""
        if not path.lower().endswith('.png'):
            path += '.png'
        try:
            paintable = Gtk.WidgetPaintable.new(self.view)
            snapshot = Gtk.Snapshot()
            paintable.snapshot(snapshot, self.view.get_width(), self.view.get_height())
            node = snapshot.to_node()
            if node is None:
                raise ValueError(tr('the view has not been drawn yet'))
            texture = self.view.get_native().get_renderer().render_texture(node, None)
            texture.save_to_png(path)
        except Exception as error:
            self.window.toast(tr('Export failed: %s') % error)
            return False
        self.window.toast(tr('Saved %s') % path)
        return True


class ReciprocalPage(AnalysisPage):
    title = tr('k-points and Brillouin zone')
    key = plot_key = 'kpoints'
    intro = tr('The first Brillouin zone of the cell with the k-points of the calculation (vasprun.xml, IBZKPT or KPOINTS) and the band path of a line-mode KPOINTS, as 1.x View k-points; shown in the 3D view in a new tab in the middle.')
    PATHS = (('band', tr('Band path (line-mode KPOINTS)')), ('phonon', tr('Phonon path (DYNA, primitive cell)')), (None, tr('None')))

    def __init__(self, window, panel):
        super().__init__(window, panel)
        self.heading(tr('Show'))
        group = self.boxed()
        self.cell_choice = Gtk.DropDown.new_from_strings([tr('Cell of the structure'), tr('Primitive cell (vasprun.xml)')])
        self.cell_choice.set_tooltip_text(tr('The zone of this cell; k-points stay at their Cartesian positions'))
        self.row(group, tr('Zone of'), self.cell_choice)
        self.switches = {}
        for key, title, subtitle, active in (
                ('kpoints', tr('k-points'), None, True),
                ('folded', tr('Move k-points into the first zone'), tr('Shift each point by a reciprocal lattice vector to the nearest copy of Γ'), True),
                ('axes', tr('Reciprocal vectors b1 b2 b3'), None, True),
                ('lattice', tr('Reciprocal lattice points'), tr('The neighbours of Γ (1.x supercell mode)'), False)):
            switch = Gtk.Switch(active=active)
            switch.connect('notify::active', lambda *_: self.update_plot(select=False))
            self.row(group, title, switch, subtitle=subtitle)
            self.switches[key] = switch
        self.path_choice = Gtk.DropDown.new_from_strings([label for _, label in self.PATHS])
        self.row(group, tr('Path'), self.path_choice)
        for choice in (self.cell_choice, self.path_choice):
            choice.connect('notify::selected', lambda *_: self.update_plot(select=False))
        self.summary = caption('', css='body')
        self.summary.set_selectable(True)
        self.box.append(self.summary)
        self.draw_button = Gtk.Button(label=tr('Show'))
        self.draw_button.add_css_class('suggested-action')
        self.draw_button.connect('clicked', lambda *_: self.update_plot(select=True))
        self.box.append(self.draw_button)

    def read(self, document):
        if not document.get('data'):
            raise ValueError(tr('The current tab has no structure.'))
        data = brillouin.read(document)
        return data, data['source'] or tr('structure only')

    def set_ready(self, ready):
        self.draw_button.set_sensitive(ready)

    def cleared(self):
        self.summary.set_text('')

    def options(self):
        primitive = self.cell_choice.get_selected() == 1
        return dict(cell='primitive' if primitive else 'structure', kpoints=self.switches['kpoints'].get_active(),
                    folded=self.switches['folded'].get_active(), path=self.PATHS[self.path_choice.get_selected()][0],
                    axes=self.switches['axes'].get_active(), lattice=self.switches['lattice'].get_active())

    def loaded(self):
        super().loaded()
        data = self.data
        self.cell_choice.set_sensitive(data['primitive'] is not None)
        if data['primitive'] is None:
            self.cell_choice.set_selected(0)
        if not data['band_path'] and data['phonon_path'] and self.path_choice.get_selected() == 0:
            self.path_choice.set_selected(1)
        self.update_summary()

    def update_summary(self):
        if self.data is None:
            return
        options = self.options()
        cell = self.data['primitive'] if options['cell'] == 'primitive' and self.data['primitive'] is not None else self.data['cell']
        basis = brillouin.reciprocal(cell)
        text = brillouin.summary(self.data, basis, brillouin.zone(basis))
        segments = self.data['band_path'] if options['path'] == 'band' else self.data['phonon_path'] if options['path'] == 'phonon' else None
        if segments is not None:
            text += '\n'+(tr('Path: %s') % ' – '.join(self.path_text(segments)) if segments else
                          tr('No band path: KPOINTS is not in line mode') if options['path'] == 'band' else
                          tr('No phonon path: needs DYNA and the primitive cell in vasprun.xml'))
        self.summary.set_text(text)

    @staticmethod
    def path_text(segments):
        names = []
        for _, _, a, b in segments:
            if not names or names[-1] != (a or '?'):
                if names:
                    names[-1] += '|'+(a or '?')
                else:
                    names.append(a or '?')
            names.append(b or '?')
        return names

    def plot_title(self):
        return tr('%s · Brillouin zone') % self.document['title']

    def update_plot(self, select):
        """Draw into the reciprocal tab of this document (created when select is True)."""
        self.update_summary()
        if self.data is None or self.document is None:
            return None
        tab = self.window.plot_tab(self.document, self.plot_key)
        if not select and tab is None:
            return None
        try:
            scene = brillouin.scene(self.data, **self.options())
        except Exception as error:  # a degenerate cell
            self.window.toast(tr('Cannot draw the Brillouin zone: %s') % error)
            return None
        return self.window.open_reciprocal(self.document, scene, self.plot_title(), select=select)
