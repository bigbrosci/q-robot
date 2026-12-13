"""导出图片: the 1.x Export PNG+Script dialog for the V2 Cairo view.

Studio-rendered transparent PNG of the current view (`p4vasp.render_cli`), plus
the 1.x replay bundle beside it: structure snapshot POSCAR, view preset JSON and
a script that re-renders the picture with `p4v` (`p4vasp.render_recipe`). The
camera comes from `p4vasp.view_export`. Rendering runs in a worker thread.
"""
import tempfile
from pathlib import Path
from threading import Event, Thread

from p4vasp.gtk4 import Adw, Gdk, Gio, GLib, Gtk

MODELS = (('spheres', '球'), ('ball-stick', '球棍'), ('stick', '棍'), ('space-filling', '空间填充'))
MATERIALS = (('matte', '哑光'), ('classic', '经典'), ('glossy', '光泽'))
PREVIEW_WIDTH = 520


class ExportDialog(Adw.Dialog):
    def __init__(self, window, view):
        super().__init__(title='导出图片', content_width=600, content_height=720)
        self.window, self.view = window, view
        self.busy = False
        self.cancel = Event()
        self.temp = tempfile.TemporaryDirectory(prefix='p4v-v2-preview-')
        self.export_folder = None
        self.last_output = None
        self.connect('closed', lambda *_: self._closed())

        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=10, margin_top=12, margin_bottom=12,
                      margin_start=12, margin_end=12)
        intro = Gtk.Label(label='当前视角 · 透明背景 PNG · 旁边另存可重放的脚本', xalign=0, wrap=True)
        intro.add_css_class('dim-label')
        box.append(intro)
        group = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE)
        group.add_css_class('boxed-list')
        self.model = Gtk.DropDown.new_from_strings([label for _, label in MODELS])
        self.material = Gtk.DropDown.new_from_strings([label for _, label in MATERIALS])
        self.width = Gtk.SpinButton.new_with_range(64, 4096, 100)
        self.width.set_value(800)
        self.quality = Gtk.SpinButton.new_with_range(1, 4, 1)
        self.quality.set_value(2)
        self.brightness = Gtk.SpinButton.new_with_range(.1, 2., .05)
        self.brightness.set_digits(2)
        self.brightness.set_value(1.)
        for label, widget, subtitle in (('模型', self.model, ''), ('材质', self.material, ''),
                                        ('宽度 (px)', self.width, '高度按视图的宽高比'),
                                        ('质量', self.quality, '超采样倍数，越高越平滑也越慢'),
                                        ('亮度', self.brightness, '')):
            widget.set_valign(Gtk.Align.CENTER)
            row = Adw.ActionRow(title=label, subtitle=subtitle)
            row.add_suffix(widget)
            group.append(row)
        box.append(group)
        for widget in (self.model, self.material):
            widget.connect('notify::selected', lambda *_: self.start())

        self.preview = Gtk.Picture(content_fit=Gtk.ContentFit.CONTAIN, height_request=260, can_shrink=True)
        frame = Gtk.Frame(child=self.preview)
        box.append(frame)
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.status.add_css_class('dim-label')
        box.append(self.status)
        line = Gtk.Box(spacing=6)
        self.command = Gtk.Entry(editable=False, hexpand=True, placeholder_text='导出后这里显示重放命令')
        self.command.set_tooltip_text('用保存的结构快照和视角重新生成这张图；批量出图时替换其中的输入文件')
        self.copy_button = Gtk.Button(label='复制命令', sensitive=False)
        self.copy_button.connect('clicked', lambda *_: self.copy_command())
        line.append(self.command)
        line.append(self.copy_button)
        box.append(line)
        actions = Gtk.Box(spacing=6, homogeneous=True)
        self.refresh_button = Gtk.Button(label='刷新预览', tooltip_text='转动视图后刷新')
        self.refresh_button.connect('clicked', lambda *_: self.start())
        self.save_button = Gtk.Button(label='导出 PNG + 脚本…')
        self.save_button.add_css_class('suggested-action')
        self.save_button.connect('clicked', lambda *_: self.choose_file())
        actions.append(self.refresh_button)
        actions.append(self.save_button)
        box.append(actions)

        scroller = Gtk.ScrolledWindow(hscrollbar_policy=Gtk.PolicyType.NEVER, propagate_natural_height=True)
        scroller.set_child(box)
        toolbar = Adw.ToolbarView()
        toolbar.add_top_bar(Adw.HeaderBar())
        toolbar.set_content(scroller)
        self.set_child(toolbar)
        self.start()

    def _closed(self):
        self.cancel.set()
        if not self.busy:
            self.temp.cleanup()

    def options(self, output):
        from p4vasp.view_export import render_size, view_state
        captured = view_state(self.view)
        state, base, display = captured
        width = self.width.get_value_as_int() if output else PREVIEW_WIDTH
        options = dict(state, model=MODELS[self.model.get_selected()][0],
                       material=MATERIALS[self.material.get_selected()][0],
                       size=render_size(state['camera'], width),
                       quality=self.quality.get_value_as_int() if output else 1,
                       brightness=self.brightness.get_value(), transparent=True, renderer='studio',
                       cancelled=self.cancel.is_set)
        return options, base, display

    def start(self, output=None):
        """Render a preview (output None) or the PNG and its replay files."""
        if self.busy:
            return False
        try:
            options, base, display = self.options(output)
            recipe = paths = None
            if output is not None:
                from p4vasp.render_recipe import bundle_paths, make
                recipe = make(options['camera'], options, display)
                paths = bundle_paths(output)
        except Exception as error:
            self.status.set_text(str(error))
            return False
        self.busy = True
        for widget in (self.refresh_button, self.save_button, self.model, self.material):
            widget.set_sensitive(False)
        self.status.set_text('正在渲染…（视图仍可操作）')
        target = output or str(Path(self.temp.name)/'preview.png')

        def work():
            error = command = None
            try:
                from p4vasp.render_cli import render
                render(None, target, **options)
                if paths and not self.cancel.is_set():
                    from p4vasp.render_recipe import save_bundle
                    try:
                        command = save_bundle(paths, Path(output).absolute(), base, recipe)
                    except Exception as problem:
                        raise ValueError('PNG 已保存，但重放文件写入失败：%s' % problem) from problem
            except Exception as problem:
                error = str(problem)
            GLib.idle_add(self.finished, target, output is not None, error, command, paths)
        Thread(target=work, daemon=True).start()
        return True

    def finished(self, target, saved, error, command, paths):
        self.busy = False
        if self.cancel.is_set():
            self.temp.cleanup()
            return GLib.SOURCE_REMOVE
        for widget in (self.refresh_button, self.save_button, self.model, self.material):
            widget.set_sensitive(True)
        if error:
            self.status.set_text('导出失败：%s' % error)
        elif saved:
            self.last_output = target
            names = '、'.join(p.name for p in paths) if paths else ''
            self.status.set_text('已保存 %s\n旁边另存了 %s（结构快照、视角、重放脚本）。' % (target, names))
            self.command.set_text(command or '')
            self.copy_button.set_sensitive(bool(command))
            self.window.toast('已导出图片 %s' % Path(target).name)
        else:
            self.preview.set_filename(target)
            self.status.set_text('预览用当前视角；转动视图后点“刷新预览”。箭头和等值面不导出。')
        if getattr(self, 'on_finished', None):
            self.on_finished(saved, error)
        return GLib.SOURCE_REMOVE

    def choose_file(self):
        dialog = Gtk.FileDialog(title='导出 PNG', modal=True, initial_name='structure.png')
        folder = self.export_folder or self.window._folder(self.view.document)
        dialog.set_initial_folder(Gio.File.new_for_path(folder))
        png = Gtk.FileFilter(name='PNG 图片')
        png.add_suffix('png')
        filters = Gio.ListStore(item_type=Gtk.FileFilter)
        filters.append(png)
        dialog.set_filters(filters)

        def done(dialog, result):
            try:
                target = dialog.save_finish(result)
            except GLib.Error:
                return
            if target is not None and target.get_path():
                self.export(target.get_path())
        dialog.save(self.window, None, done)
        return dialog

    def export(self, path):
        path = str(path)
        if not path.lower().endswith('.png'):
            path += '.png'
        self.export_folder = str(Path(path).parent)
        return self.start(path)

    def copy_command(self):
        Gdk.Display.get_default().get_clipboard().set(self.command.get_text())
        self.window.toast('已复制重放命令')
