"""V2 main window, laid out as in the mockup the user confirmed on 2026-12-13.

  header bar:  [打开 ▾ recent]   [搜索功能（Ctrl+K）]   [main menu]
  tab bar:     欢迎 | Cu111_CO/POSCAR | ...
  body:        sections (结构 建模 输入文件 分析 AI 助手) | view | section panel
  bottom:      status line

Phase 1 fills 结构 (view buttons, cell/bond switches, structure information);
the other sections say which phase brings them.
"""
import os
import threading

from gi.repository import Pango

from p4vasp.gtk4 import Adw, Gdk, Gio, GLib, Gtk
from p4vasp.gtk4 import community, documents
from p4vasp.gtk4.search import CommandSearch
from p4vasp.gtk4.structure_view import StructureView

TITLE = 'p4vasp 2'

SECTIONS = (
    ('struct', '结构', 'view-grid-symbolic'),
    ('model', '建模', 'applications-engineering-symbolic'),
    ('input', '输入文件', 'text-x-generic-symbolic'),
    ('analysis', '分析', 'x-office-spreadsheet-symbolic'),
    ('ai', 'AI 助手', 'chat-message-new-symbolic'),
)
# Not yet migrated: (title, tools as in the mockup, phase that brings them).
PLANNED = {
    'model': ('建模', '表面、体相、吸附、气相、NEB、AI 预优化', '阶段 2'),
    'input': ('输入文件', 'INCAR、KPOINTS、POTCAR', '阶段 2'),
    'analysis': ('分析', 'DOS、能带、收敛、振动、STM', '阶段 2'),
    'ai': ('AI 助手', '云端（Claude）与本地（Ollama）模型，改文件前先确认', '阶段 4'),
}
VIEW_BUTTONS = (('top', '俯视'), ('side', '侧视'), ('front', '正视'))


class MainWindow(Adw.ApplicationWindow):
    def __init__(self, app):
        super().__init__(application=app, title=TITLE, default_width=1280, default_height=800)
        self.loading = 0
        self._actions()

        # Header bar
        self.header = Adw.HeaderBar()
        self.open_button = Adw.SplitButton(label='打开', action_name='win.open', tooltip_text='打开文件（Ctrl+O）',
                                           dropdown_tooltip='最近打开')
        self.header.pack_start(self.open_button)
        self.search = CommandSearch()
        self.header.set_title_widget(self.search)
        menu = Gio.Menu()
        section = Gio.Menu()
        section.append('打开文件…', 'win.open')
        section.append('关闭标签', 'win.close-tab')
        menu.append_section(None, section)
        section = Gio.Menu()
        section.append('帮助与社区', 'win.community')
        section.append('使用教程', 'win.tutorial')
        section.append('关于 p4vasp', 'win.about')
        menu.append_section(None, section)
        section = Gio.Menu()
        section.append('退出', 'app.quit')
        menu.append_section(None, section)
        self.menu_button = Gtk.MenuButton(icon_name='open-menu-symbolic', menu_model=menu, tooltip_text='主菜单',
                                          primary=True)
        self.header.pack_end(self.menu_button)

        # Documents: the welcome tab plus one tab per opened file.
        self.tabs = Adw.TabView(vexpand=True, hexpand=True)
        self.tabs.connect('close-page', self._close_page)
        self.tab_bar = Adw.TabBar(view=self.tabs, autohide=False)
        self.welcome = community.WelcomeView(self.open_contact)
        self.welcome_page = self.tabs.append(self.welcome)
        self.welcome_page.set_title('欢迎')
        self.welcome_page.set_icon(Gio.ThemedIcon.new('go-home-symbolic'))
        self.tabs.set_page_pinned(self.welcome_page, True)  # icon-only tab without a close button

        # Sections and their panel.
        self.sections = Gtk.ListBox(selection_mode=Gtk.SelectionMode.SINGLE, width_request=150)
        self.sections.add_css_class('navigation-sidebar')
        self.section_rows = {}
        for name, label, icon in SECTIONS:
            row = Gtk.ListBoxRow()
            box = Gtk.Box(spacing=10, margin_top=4, margin_bottom=4)
            box.append(Gtk.Image(icon_name=icon))
            box.append(Gtk.Label(label=label, xalign=0))
            row.set_child(box)
            row.section = name
            self.sections.append(row)
            self.section_rows[name] = row
        self.sections.connect('row-selected', lambda box, row: row and self.panel.set_visible_child_name(row.section))
        self.panel = Gtk.Stack(transition_type=Gtk.StackTransitionType.CROSSFADE, width_request=300)
        self.panel.add_named(self._structure_panel(), 'struct')
        for name, (title, tools, phase) in PLANNED.items():
            page = Adw.StatusPage(title=title, description='%s\n\n%s 搬入 V2；现在请用 1.x 界面（p4v.py）。' % (tools, phase))
            page.add_css_class('compact')
            self.panel.add_named(page, name)

        body = Gtk.Box()
        body.append(self.sections)
        body.append(Gtk.Separator(orientation=Gtk.Orientation.VERTICAL))
        self.paned = Gtk.Paned(start_child=self.tabs, end_child=self.panel, hexpand=True,
                               resize_start_child=True, resize_end_child=False, shrink_end_child=False)
        body.append(self.paned)

        self.status = Gtk.Label(xalign=0, margin_start=12, margin_end=12, margin_top=4, margin_bottom=4,
                                ellipsize=Pango.EllipsizeMode.END)
        self.status.add_css_class('dim-label')
        self.toasts = Adw.ToastOverlay(child=body)
        view = Adw.ToolbarView()
        view.add_top_bar(self.header)
        view.add_top_bar(self.tab_bar)
        view.set_content(self.toasts)
        view.add_bottom_bar(self.status)
        self.set_content(view)

        drop = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        drop.connect('drop', self._drop)
        self.add_controller(drop)

        self.tabs.connect('notify::selected-page', lambda *_: self.refresh_panel())
        self._commands()
        self.update_recent()
        self.select_section('struct')
        self.set_status('就绪。打开 POSCAR、CONTCAR、vasprun.xml、OUTCAR 或 XDATCAR，或把文件夹拖进窗口。')
        self.refresh_panel()

    # ---- actions and commands -------------------------------------------------
    def _actions(self):
        def add(name, callback, parameter=None):
            action = Gio.SimpleAction.new(name, GLib.VariantType.new(parameter) if parameter else None)
            action.connect('activate', lambda a, value: callback(value.unpack()) if value is not None else callback())
            self.add_action(action)
        add('open', self.choose_files)
        add('open-recent', self.open_paths_one, 's')
        add('close-tab', self.close_tab)
        add('search', lambda: self.search.grab_focus())
        add('view', self.set_view, 's')
        add('fit', self.fit_view)
        add('section', self.select_section, 's')
        add('community', lambda: community.community_dialog().present(self))
        add('tutorial', lambda: community.tutorial_dialog().present(self))
        add('about', lambda: community.about_dialog().present(self))

    def _commands(self):
        s = self.search
        s.add('打开文件…', '文件', self.choose_files, 'open poscar contcar vasprun outcar xdatcar')
        for name, label, _ in SECTIONS:
            s.add(label, '侧栏', lambda n=name: self.select_section(n))
        for name, label in VIEW_BUTTONS:
            s.add(label, '结构 · 显示', lambda n=name: self.set_view(n), 'view '+name)
        s.add('适合窗口', '结构 · 显示', self.fit_view, 'fit zoom')
        s.add('显示晶胞', '结构 · 显示', lambda: self.cell_switch.set_active(not self.cell_switch.get_active()), 'cell')
        s.add('显示化学键', '结构 · 显示', lambda: self.bond_switch.set_active(not self.bond_switch.get_active()), 'bond')
        for name, (title, tools, phase) in PLANNED.items():
            for tool in tools.split('、'):
                if tool and '（' not in tool:
                    s.add('%s（%s）' % (tool, phase), title, lambda n=name: self.select_section(n), name)
        s.add('帮助与社区', '帮助', lambda: self.activate_action('win.community', None), 'qq 微信 公众号 community')
        s.add('使用教程', '帮助', lambda: self.activate_action('win.tutorial', None), 'tutorial')
        s.add('关于 p4vasp', '帮助', lambda: self.activate_action('win.about', None), 'about version')

    # ---- structure panel --------------------------------------------------------
    def _structure_panel(self):
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=12, margin_top=12, margin_bottom=12,
                      margin_start=12, margin_end=12)
        title = Gtk.Label(label='结构 · 显示', xalign=0)
        title.add_css_class('title-4')
        box.append(title)
        views = Gtk.Box(spacing=6, homogeneous=True)
        self.view_buttons = {}
        for name, label in VIEW_BUTTONS:
            button = Gtk.Button(label=label, action_name='win.view', action_target=GLib.Variant('s', name))
            views.append(button)
            self.view_buttons[name] = button
        fit = Gtk.Button(label='适合窗口', action_name='win.fit')
        views.append(fit)
        box.append(views)
        options = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE)
        options.add_css_class('boxed-list')
        self.cell_switch = Gtk.Switch(active=True, valign=Gtk.Align.CENTER)
        self.cell_switch.connect('notify::active', lambda *_: self._each_view(lambda v: v.set_cell_visible(self.cell_switch.get_active())))
        self.bond_switch = Gtk.Switch(active=True, valign=Gtk.Align.CENTER)
        self.bond_switch.connect('notify::active', lambda *_: self._each_view(lambda v: v.set_bonds_visible(self.bond_switch.get_active())))
        for label, switch in (('显示晶胞', self.cell_switch), ('显示化学键', self.bond_switch)):
            row = Adw.ActionRow(title=label)
            row.add_suffix(switch)
            row.set_activatable_widget(switch)
            options.append(row)
        box.append(options)
        info_title = Gtk.Label(label='结构信息', xalign=0, margin_top=6)
        info_title.add_css_class('heading')
        box.append(info_title)
        self.info = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE)
        self.info.add_css_class('boxed-list')
        box.append(self.info)
        hint = Gtk.Label(label='鼠标：左键拖动旋转，Ctrl+左键绕视线转，中键平移，右键拖动或滚轮缩放。编辑、测量、旋转、移动在阶段 2 搬入。',
                         xalign=0, wrap=True)
        hint.add_css_class('dim-label')
        box.append(hint)
        scroller = Gtk.ScrolledWindow(hscrollbar_policy=Gtk.PolicyType.NEVER)
        scroller.set_child(box)
        return scroller

    def refresh_panel(self):
        while (row := self.info.get_row_at_index(0)) is not None:
            self.info.remove(row)
        document = self.current_document()
        rows = [('文件', document['path'])] + documents.summary(document['structure'], document['data']) if document else \
            [('未打开结构', '点“打开”或把文件拖进窗口')]
        for label, value in rows:
            row = Adw.ActionRow(title=label, subtitle=value, subtitle_selectable=True)
            row.add_css_class('property')
            self.info.append(row)
        for button in self.view_buttons.values():
            button.set_sensitive(document is not None)

    def _each_view(self, apply):
        for index in range(self.tabs.get_n_pages()):
            child = self.tabs.get_nth_page(index).get_child()
            if isinstance(child, StructureView):
                apply(child)

    # ---- state helpers ----------------------------------------------------------
    def current_document(self):
        page = self.tabs.get_selected_page()
        return getattr(page.get_child(), 'document', None) if page else None

    def current_view(self):
        page = self.tabs.get_selected_page()
        child = page.get_child() if page else None
        return child if isinstance(child, StructureView) else None

    def set_status(self, text):
        self.status.set_text(text)

    def toast(self, text):
        self.toasts.add_toast(Adw.Toast(title=GLib.markup_escape_text(text), timeout=6))
        self.set_status(text)

    def select_section(self, name):
        self.sections.select_row(self.section_rows[name])
        self.panel.set_visible_child_name(name)

    def set_view(self, name):
        view = self.current_view()
        if view:
            view.set_view(name)

    def fit_view(self):
        view = self.current_view()
        if view:
            view.fit_view()

    def open_contact(self, title):
        dialog = community.contact_dialog(title)
        dialog.present(self)
        return dialog

    # ---- opening files ------------------------------------------------------------
    def choose_files(self):
        dialog = Gtk.FileDialog(title='打开计算文件', modal=True)

        def done(dialog, result):
            try:
                files = dialog.open_multiple_finish(result)
            except GLib.Error:
                return  # cancelled
            self.open_paths([f.get_path() for f in files if f.get_path()])
        dialog.open_multiple(self, None, done)

    def _drop(self, target, value, x, y):
        paths = [f.get_path() for f in value.get_files() if f.get_path()]
        self.open_paths(paths)
        return bool(paths)

    def open_paths_one(self, path):
        self.open_paths([path])

    def open_paths(self, paths):
        """Open files or calculation folders (folders resolve like a 1.x drop)."""
        for dropped in paths:
            targets, problem = documents.resolve(dropped)
            if problem:
                self.toast(problem)
            for target in targets:
                self.open_file(target)

    def page_for(self, path):
        for index in range(self.tabs.get_n_pages()):
            page = self.tabs.get_nth_page(index)
            document = getattr(page.get_child(), 'document', None)
            if document and documents.same_path(document['path'], path):
                return page
        return None

    def open_file(self, path):
        existing = self.page_for(path)
        if existing is not None:
            self.tabs.set_selected_page(existing)
            return
        self.loading += 1
        self.set_status('正在读取 %s …' % path)

        def work():
            try:
                result, error = documents.load(path), None
            except Exception as problem:  # reported to the user, not raised in the thread
                result, error = None, problem
            GLib.idle_add(self._loaded, path, result, error)
        threading.Thread(target=work, daemon=True).start()

    def _loaded(self, path, document, error):
        self.loading -= 1
        if error is not None:
            self.toast('打不开 %s：%s' % (os.path.basename(path), error))
            return GLib.SOURCE_REMOVE
        view = StructureView()
        view.document = document
        view.set_cell_visible(self.cell_switch.get_active())
        view.set_bonds_visible(self.bond_switch.get_active())
        view.show_structure(document['data'])
        page = self.tabs.append(view)
        page.set_title(document['title'])
        page.set_tooltip(GLib.markup_escape_text(document['path']))
        self.tabs.set_selected_page(page)
        self.select_section('struct')
        documents.remember(path)
        self.update_recent()
        self.set_status('已打开 %s（%d 个原子）' % (document['path'], len(document['data']['symbols'])))
        return GLib.SOURCE_REMOVE

    def update_recent(self):
        menu = Gio.Menu()
        for path in documents.recent():
            item = Gio.MenuItem.new(documents.title_for(path), None)
            item.set_action_and_target_value('win.open-recent', GLib.Variant('s', path))
            menu.append_item(item)
        if not menu.get_n_items():
            menu.append('（还没有最近打开的文件）', 'win.none')
        self.open_button.set_menu_model(menu)

    # ---- tabs --------------------------------------------------------------------------
    def _close_page(self, view, page):
        # The welcome tab stays (it is the start page); other tabs close normally.
        view.close_page_finish(page, page is not self.welcome_page)
        return Gdk.EVENT_STOP

    def close_tab(self):
        page = self.tabs.get_selected_page()
        if page is not None and page is not self.welcome_page:
            self.tabs.close_page(page)
