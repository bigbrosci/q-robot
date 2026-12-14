"""Plot tabs for V2 分析: a Cairo plot widget and the tab around it.

Decision of 2026-12-13 (user: 按建议): plots open as their own tab in the centre
(图标签), the controls stay in the right panel; one tab per (file, analysis),
refreshed when its settings change. The drawing is `p4vasp.plot_model.draw`,
which the PNG / SVG / PDF export also uses.
Mouse: scroll zooms (Shift: only x, Ctrl: only y), drag pans, double-click
fits everything; the point under the pointer is named in the tab's status line.
"""
import os
from p4vasp.i18n import enumeration, punct, tr

from gi.repository import Pango

from p4vasp import plot_model
from p4vasp.gtk4 import Gdk, Gio, GLib, Gtk
from p4vasp.gtk4.model_panel import caption, short_error

ZOOM_STEP = 1.25


class PlotView(Gtk.DrawingArea):
    def __init__(self, plot=None):
        super().__init__(hexpand=True, vexpand=True, focusable=True, content_width=200, content_height=160)
        self.plot = plot or plot_model.Plot()
        self.view = None  # None = fit all data
        self.frame = self.frame_plot = None
        self.on_hover = None
        self.set_draw_func(self._draw)
        scroll = Gtk.EventControllerScroll(flags=Gtk.EventControllerScrollFlags.VERTICAL)
        scroll.connect('scroll', self._scroll)
        self.add_controller(scroll)
        self.pointer = None
        motion = Gtk.EventControllerMotion()
        motion.connect('motion', self._motion)
        motion.connect('leave', lambda *_: self._hover(None))
        self.add_controller(motion)
        drag = Gtk.GestureDrag()
        drag.connect('drag-begin', self._drag_begin)
        drag.connect('drag-update', self._drag_update)
        self.add_controller(drag)
        click = Gtk.GestureClick()
        click.connect('pressed', lambda gesture, count, x, y: count == 2 and self.fit())
        self.add_controller(click)

    def set_plot(self, plot, keep_view=False):
        self.plot = plot
        if not keep_view:
            self.view = None
        self.queue_draw()

    def current_view(self):
        if self.plot.image is not None and self.frame is not None and self.frame_plot is self.plot:
            # equal scales widen the drawn range
            return (self.frame.xmin, self.frame.xmax, self.frame.ymin, self.frame.ymax)
        return self.view or self.plot.extent()

    def fit(self):
        self.view = None
        self.queue_draw()

    def _draw(self, area, ctx, width, height):
        self.frame = plot_model.draw(ctx, width, height, self.plot, self.view)
        self.frame_plot = self.plot

    def _scroll(self, controller, dx, dy):
        if self.frame is None or self.pointer is None or not dy:
            return False
        state = controller.get_current_event_state()
        axes = 'x' if state & Gdk.ModifierType.SHIFT_MASK else 'y' if state & Gdk.ModifierType.CONTROL_MASK else 'xy'
        center = self.frame.to_data(*self.pointer)
        self.view = plot_model.zoom(self.current_view(), center, ZOOM_STEP if dy > 0 else 1/ZOOM_STEP, axes)
        self.queue_draw()
        return True

    def _motion(self, controller, x, y):
        self.pointer = (x, y)
        if self.frame is None:
            return
        hit = plot_model.nearest(self.plot, self.frame, x, y)
        if hit is None and self.plot.image is not None and self.frame.inside(x, y):
            px, py = self.frame.to_data(x, y)
            value = self.plot.image.value_at(px, py)
            self._hover(punct('%s = %.6g, %s = %.6g: %s %.6g') % (self.plot.xlabel or 'x', px, self.plot.ylabel or 'y', py,
                                                       self.plot.image.label or tr('value'), value))
        elif hit is None:
            self._hover(None)
        else:
            series = self.plot.series[hit[0]]
            self._hover(punct('%s: %s = %.6g, %s = %.6g') % (series.name or tr('Data'), self.plot.xlabel or 'x', series.x[hit[1]],
                                                    self.plot.ylabel or 'y', series.y[hit[1]]))

    def _hover(self, text):
        if self.on_hover:
            self.on_hover(text)

    def _drag_begin(self, gesture, x, y):
        self.drag_view = self.current_view()

    def _drag_update(self, gesture, dx, dy):
        if self.frame is None or (abs(dx) < 2 and abs(dy) < 2):
            return
        xmin, xmax, ymin, ymax = self.drag_view
        sx = (xmax-xmin)/max(1., self.frame.right-self.frame.left)
        sy = (ymax-ymin)/max(1., self.frame.bottom-self.frame.top)
        self.view = (xmin-dx*sx, xmax-dx*sx, ymin+dy*sy, ymax+dy*sy)
        self.queue_draw()


class PlotTab(Gtk.Box):
    """Centre tab: toolbar (适合全部, 导出图片…, 导出 CSV…), the plot and a status line.

    `source` is the document the plot belongs to (not `document`: the window
    treats tabs with a document as structure tabs); `plot_key` names the analysis.
    """

    def __init__(self, window, source, key, plot, name):
        super().__init__(orientation=Gtk.Orientation.VERTICAL)
        self.window, self.source, self.plot_key, self.name = window, source, key, name
        bar = Gtk.Box(spacing=6, margin_top=6, margin_bottom=6, margin_start=8, margin_end=8)
        fit = Gtk.Button(icon_name='zoom-fit-best-symbolic', tooltip_text=tr('Fit all (or double-click the plot)'))
        fit.connect('clicked', lambda *_: self.view.fit())
        bar.append(fit)
        self.export_button = Gtk.Button(label=tr('Export image…'), tooltip_text=tr('PNG (2× pixels), SVG or PDF, at the current zoom range'))
        self.export_button.connect('clicked', lambda *_: self.export(('png', 'svg', 'pdf')))
        bar.append(self.export_button)
        self.csv_button = Gtk.Button(label=tr('Export CSV…'), tooltip_text=tr('Data of all curves'))
        self.csv_button.connect('clicked', lambda *_: self.export(('csv',)))
        bar.append(self.csv_button)
        hint = caption(tr('Scroll to zoom (Shift: x only, Ctrl: y only), drag to pan'))
        hint.set_hexpand(True)
        hint.set_xalign(1)
        hint.set_wrap(False)
        hint.set_ellipsize(Pango.EllipsizeMode.END)
        hint.set_tooltip_text(hint.get_text())
        bar.append(hint)
        self.append(bar)
        self.view = PlotView(plot)
        self.append(self.view)
        self.status = caption('')
        self.status.set_margin_start(8)
        self.status.set_margin_bottom(4)
        self.status.set_selectable(True)
        self.append(self.status)
        self.view.on_hover = lambda text: self.status.set_text(text or '')

    def set_plot(self, plot, keep_view=False):
        self.view.set_plot(plot, keep_view)

    def export(self, kinds):
        folder = self.source.get('folder') or (os.path.dirname(self.source['path']) if self.source.get('path') else None)
        dialog = Gtk.FileDialog(title=tr('Export CSV') if kinds == ('csv',) else tr('Export image'), modal=True,
                                initial_name='%s.%s' % (self.name, kinds[0]))
        if folder and os.path.isdir(folder):
            dialog.set_initial_folder(Gio.File.new_for_path(folder))

        def done(dialog, result):
            try:
                target = dialog.save_finish(result)
            except GLib.Error:
                return  # cancelled
            if target is not None and target.get_path():
                self.export_to(target.get_path(), kinds)
        dialog.save(self.window, None, done)
        self.export_dialog = dialog
        return dialog

    def export_to(self, path, kinds=('png', 'svg', 'pdf', 'csv')):
        if '.' not in os.path.basename(path):
            path += '.'+kinds[0]
        kind = path.rsplit('.', 1)[-1].lower()
        try:
            if kind not in kinds:
                raise ValueError(tr('The file name must end with %s') % enumeration().join('.'+k for k in kinds))
            plot_model.export(self.view.plot, path, self.view.view)
        except Exception as error:
            self.window.toast(tr('Could not export: %s') % short_error(error))
            return False
        self.window.toast(tr('Exported %s') % path)
        return True
