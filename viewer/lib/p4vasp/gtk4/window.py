"""V2 main window, laid out as in the mockup the user confirmed on 2026-12-13.

  header bar:  [打开 ▾ recent]   [搜索功能（Ctrl+K）]   [main menu]
  document area: tab bar above open files and plots
  body:        sections (欢迎 结构 建模 输入文件 运行 分析 AI 助手) | welcome or (view | section panel)
  bottom:      status line

结构 has five pages: 显示 (view, selection, frames, display options, information),
编辑 (`edit_panel`: atoms, lattice, multiply cell, save / export) and 测量 / 旋转 /
移动 (`tool_pages`). Edits go
through `MainWindow.edit`, which keeps five undo steps per tab and marks the tab
as changed (● in its title) until the structure is saved.
建模 (`model_panel`) builds structures that open as new unsaved tabs (no file
until 另存为). 输入文件 (`input_panel`) writes INCAR, KPOINTS and POTCAR for the current tab.
分析 (`analysis_panel`) lists the analyses with file hints; plots open as plot
tabs (`plot_view.PlotTab`, attribute `source` instead of `document`).
The other sections say which phase brings them.
"""
import os
from p4vasp.i18n import punct, tr
import threading

from gi.repository import Pango

from p4vasp.gtk4 import Adw, Gdk, Gio, GLib, Gtk
from p4vasp import structure_ops
from p4vasp.gtk4 import community, documents
from p4vasp.gtk4.edit_panel import EditPanel
from p4vasp.gtk4.plot_view import PlotTab
from p4vasp.gtk4.tool_pages import MeasurePage, MovePage, RotatePage
from p4vasp.gtk4.search import CommandSearch
from p4vasp.gtk4.structure_view import StructureView

from p4vasp.branding import NAME as TITLE

SECTIONS = (
    ('welcome', tr('Welcome'), 'user-home-symbolic'),
    ('struct', tr('Structure'), 'view-grid-symbolic'),
    ('model', tr('Modeling'), 'applications-engineering-symbolic'),
    ('input', tr('Inputs Prep.'), 'text-x-generic-symbolic'),
    ('run', tr('Run'), 'media-playback-start-symbolic'),
    ('analysis', tr('Analysis'), 'x-office-spreadsheet-symbolic'),
    ('ai', tr('AI assistant'), 'chat-message-new-symbolic'),
    ('scripts', tr('Scripts'), 'utilities-terminal-symbolic'),
    ('shortcuts', tr('Shortcuts'), 'input-keyboard-symbolic'),
    ('resources', tr('Resources'), 'system-help-symbolic'),
    ('support', tr('Support'), 'dialog-question-symbolic'),
    ('activate', tr('Activate'), 'dialog-password-symbolic'),
)
VIEW_BUTTONS = (('top', tr('View from top')), ('side', tr('View from side')), ('front', tr('View from front')))


class MainWindow(Adw.ApplicationWindow):
    def __init__(self, app):
        super().__init__(application=app, title=TITLE, default_width=1280, default_height=800)
        self.community = app.community
        self.pilot = app.pilot
        self.grant = app.grant
        self.loading = 0
        self._actions()

        # Header bar
        self.header = Adw.HeaderBar()
        self.open_button = Adw.SplitButton(label=tr('Open'), action_name='win.open', tooltip_text=tr('Open file (Ctrl+O)'),
                                           dropdown_tooltip=tr('Recent files'))
        self.search = CommandSearch()
        self.header.set_title_widget(self.search)
        menu = Gio.Menu()
        section = Gio.Menu()
        section.append(tr('Open file…'), 'win.open')
        section.append(tr('Save as POSCAR…'), 'win.save-as')
        section.append(tr('Reload file'), 'win.reload')
        section.append(tr('Export image…'), 'win.export-image')
        section.append(tr('Copy structure summary for AI…'), 'win.ai-summary')
        section.append(tr('Close tab'), 'win.close-tab')
        menu.append_section(None, section)
        section = Gio.Menu()
        section.append(tr('Settings…'), 'win.settings')
        menu.append_section(None, section)
        section = Gio.Menu()
        section.append(tr('Help and shortcuts'), 'win.help')
        section.append(tr('Resources (databases, tools, links)'), 'win.resources')
        section.append(tr('Help and community'), 'win.community')
        section.append(tr('Tutorial'), 'win.tutorial')
        section.append(tr('Q-Robot updates'), 'win.check-updates')
        section.append(tr('About Q-Robot'), 'win.about')
        menu.append_section(None, section)
        section = Gio.Menu()
        section.append(tr('Exit'), 'app.quit')
        menu.append_section(None, section)
        self.menu_button = Gtk.MenuButton(icon_name='open-menu-symbolic', menu_model=menu, tooltip_text=tr('Main menu'),
                                          primary=True)
        self.header.pack_end(self.menu_button)

        # The document area stays intact while the separate Welcome section is visible.
        self.tabs = Adw.TabView(vexpand=True, hexpand=True)
        self.tabs.connect('close-page', self._close_page)
        self.tab_bar = Adw.TabBar(view=self.tabs, autohide=False)
        self.welcome = community.WelcomeView()
        self.welcome.professional = bool(self.grant)
        self.documents_area = Gtk.Stack(hexpand=True, vexpand=True)
        self.empty = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=12,
                             halign=Gtk.Align.CENTER, valign=Gtk.Align.CENTER)
        self.empty_open = Gtk.Button(action_name='win.open', halign=Gtk.Align.CENTER,
                                     tooltip_text=tr('Open file (Ctrl+O)'))
        self.empty_open.set_child(Adw.ButtonContent(icon_name='document-open-symbolic', label=tr('Open')))
        self.empty_open.add_css_class('suggested-action')
        self.empty.append(self.empty_open)
        hint = Gtk.Label(label=tr('Drag a file or folder into the window'), wrap=True,
                         justify=Gtk.Justification.CENTER)
        hint.add_css_class('dim-label')
        self.empty.append(hint)
        self.documents_area.add_named(self.empty, 'empty')
        self.documents_area.add_named(self.tabs, 'tabs')

        # Sections and their panel.
        self.sections = Gtk.ListBox(selection_mode=Gtk.SelectionMode.BROWSE, width_request=150)
        self.sections.add_css_class('navigation-sidebar')
        self.active_section = 'welcome'
        self._build_sidebar()
        self.panel = Gtk.Stack(transition_type=Gtk.StackTransitionType.CROSSFADE, width_request=300)
        self.panel.add_named(self._structure_panel(), 'struct')
        if not self.community:
            self._professional_panels()
        body = Gtk.Box()
        body.append(Gtk.ScrolledWindow(child=self.sections, hscrollbar_policy=Gtk.PolicyType.NEVER))
        body.append(Gtk.Separator(orientation=Gtk.Orientation.VERTICAL))
        # Keep the sidebar and tool panels stationary when document tabs appear.
        documents_column = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        documents_column.append(self.tab_bar)
        canvas = Gtk.Overlay(child=self.documents_area)
        self.structure_open = Gtk.Button(icon_name='document-open-symbolic', action_name='win.open',
                                         tooltip_text=tr('Open file (Ctrl+O)'),
                                         halign=Gtk.Align.START, valign=Gtk.Align.CENTER,
                                         margin_start=12, visible=False)
        self.structure_open.add_css_class('circular')
        canvas.add_overlay(self.structure_open)
        documents_column.append(canvas)
        self.paned = Gtk.Paned(start_child=documents_column, end_child=self.panel, hexpand=True,
                               resize_start_child=True, resize_end_child=False, shrink_end_child=False)
        self.workspace = Gtk.Stack(hexpand=True, vexpand=True)
        self.workspace.add_named(self.welcome.page(self.open_button), 'welcome')
        self.scripts = None
        self.support = community.SupportPage(self)
        self.workspace.add_named(self.support, 'support')
        if self.community:
            self.activation = community.ActivationPage(self)
            self.workspace.add_named(self.activation, 'activate')
        self.workspace.add_named(self.paned, 'work')
        self.preview_target = None
        self.preview_bar = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6,
                                   margin_top=8, margin_bottom=8, visible=False)
        self.preview_description = Gtk.Label(wrap=True, justify=Gtk.Justification.CENTER)
        self.preview_activate = Gtk.Button(label=tr('Activate'), halign=Gtk.Align.CENTER)
        self.preview_activate.add_css_class('suggested-action')
        self.preview_activate.add_css_class('pill')
        self.preview_activate.connect('clicked', lambda *_: self.select_section('activate'))
        self.preview_bar.append(self.preview_description)
        self.preview_bar.append(self.preview_activate)
        workspace_column = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, hexpand=True, vexpand=True)
        workspace_column.append(self.workspace)
        workspace_column.append(self.preview_bar)
        body.append(workspace_column)
        self.section_handler = self.sections.connect('row-selected', self._section_selected)

        self.status = Gtk.Label(xalign=0, margin_start=12, margin_end=12, margin_top=4, margin_bottom=4,
                                ellipsize=Pango.EllipsizeMode.END)
        self.status.add_css_class('dim-label')
        self.toasts = Adw.ToastOverlay(child=body)
        view = Adw.ToolbarView()
        view.add_top_bar(self.header)
        view.set_content(self.toasts)
        view.add_bottom_bar(self.status)
        self.set_content(view)

        self.connect('close-request', self._close_request)
        drop = Gtk.DropTarget.new(Gdk.FileList, Gdk.DragAction.COPY)
        drop.connect('drop', self._drop)
        self.add_controller(drop)

        self.tabs.connect('notify::selected-page', self._document_selected)
        self._commands()
        from p4vasp.gtk4.update_ui import UpdateNotifier
        self.updates = UpdateNotifier(self)
        self.updates.start()
        self.update_recent()
        self.select_section('welcome')
        if self.grant:
            from p4vasp.pilot import renewal_due
            if renewal_due(self.grant):
                self.toast(tr('Your license expires within 30 days. Renew in Settings.'))
        if app.license_error and app.license_error not in ('inactive', 'expired'):
            self.toast(community.license_message(app.license_error))
        self.set_status(tr('Ready. Open POSCAR, CONTCAR, vasprun.xml, OUTCAR or XDATCAR, or drag a folder into the window.'))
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
        add('tutorial', self.show_tutorial)
        add('about', lambda: community.about_dialog().present(self))
        add('check-updates', self.show_updates)
        add('settings', lambda: self.show_settings())
        add('help', lambda: self.show_help())
        add('reload', lambda: self.reload_document())
        add('ai-summary', lambda: self.show_ai_summary())
        add('resources', lambda: self.show_resources())
        add('settings-page', self.show_settings, 's')
        add('undo', lambda: self.undo(False))
        add('redo', lambda: self.undo(True))
        add('save-as', self.save_as)
        add('export-image', self.export_image)
        add('export-trajectory', self.export_trajectory)
        add('struct-page', self.show_struct_page, 's')

    def _professional_panels(self):
        # A preview and the unlocked workspace share the same panel instances.
        if self.panel.get_child_by_name('model') is not None:
            return
        from p4vasp.gtk4.model_panel import ModelPanel
        from p4vasp.gtk4.input_panel import InputPanel
        from p4vasp.gtk4.analysis_panel import AnalysisPanel
        self.model_panel = ModelPanel(self)
        self.model_prepare = self.prepare_button()
        self.model_panel.append(self.model_prepare)
        self.panel.add_named(self.model_panel, 'model')
        self.input_panel = InputPanel(self)
        self.panel.add_named(self.input_panel, 'input')
        from p4vasp.gtk4.run_panel import RunPanel
        self.run_panel = RunPanel(self)
        self.panel.add_named(self.run_panel, 'run')
        self.analysis_panel = AnalysisPanel(self)
        self.panel.add_named(self.analysis_panel, 'analysis')
        from p4vasp.gtk4.ai_panel import AiPanel
        self.ai_panel = AiPanel(self)
        self.ai_summary_button = self.ai_panel.summary_button
        self.panel.add_named(self.ai_panel, 'ai')

    def _professional_commands(self, s):
        self.model_panel.register(s)
        self.input_panel.register(s)
        self.run_panel.register(s)
        self.analysis_panel.register(s)

    def _build_sidebar(self):
        if self.community:
            # Stable partition keeps the normal relative order within each group.
            self.sidebar_items = sorted(SECTIONS, key=lambda item: item[0] in community.PREVIEWS)
        else:
            self.sidebar_items = [item for item in SECTIONS if item[0] != 'activate']
        self.locks = []
        self.section_rows = {}
        for name, label, icon in self.sidebar_items:
            row = Gtk.ListBoxRow()
            box = Gtk.Box(spacing=10, margin_top=5, margin_bottom=5)
            box.append(Gtk.Image(icon_name=icon))
            box.append(Gtk.Label(label=label, xalign=0))
            if self.community and name in community.PREVIEWS:
                box.append(Gtk.Image(icon_name='changes-prevent-symbolic', hexpand=True,
                                     halign=Gtk.Align.END, tooltip_text='Q-Robot Professional'))
                self.locks.append(box.get_last_child())
            if name in ('scripts', 'activate') or (self.community and name == 'model'):
                row.set_margin_top(8)
            row.set_child(box)
            row.section = name
            self.sections.append(row)
            self.section_rows[name] = row

    def renew_license(self):
        self._single('upgrade_dialog', lambda: community.renewal_dialog(self))

    def enable_professional(self, grant, section):
        if not self.community:
            self.grant = grant
            self.toast(tr('License updated. See Settings for the expiry date.'))
            return
        self._professional_panels()
        self.grant = grant
        self.community = False
        self.welcome.professional = True
        self.welcome.queue_draw()
        target = section or self.active_section
        if target == 'activate':
            target = self.preview_target or ('struct' if self.current_view() is not None else 'welcome')
        with self.sections.handler_block(self.section_handler):
            for row in self.section_rows.values():
                self.sections.remove(row)
            self._build_sidebar()
        self.search.clear()
        self.search.commands.clear()
        self._commands()
        self.refresh_panel()
        self.select_section(target)
        self.workspace.remove(self.activation)
        self.activation = None

    def _commands(self):
        s = self.search
        s.add(tr('Open file…'), tr('File'), self.choose_files, 'open poscar contcar vasprun outcar xdatcar')
        keywords = {'shortcuts': 'keyboard mouse shortcuts 快捷键 鼠标',
                    'resources': 'lessons tags dictionary books resources 教程 资源',
                    'scripts': 'scripts usage qr 脚本', 'activate': 'activate license registration renewal 激活 注册 续费'}
        for name, label, _ in self.sidebar_items:
            s.add(label, tr('Sidebar'), lambda n=name: self.select_section(n),
                  keywords.get(name, ''))
        for name, label in VIEW_BUTTONS:
            s.add(label, tr('Structure · View'), lambda n=name: self.set_view(n), 'view '+name)
        s.add(tr('Fit to window'), tr('Structure · View'), self.fit_view, 'fit zoom')
        s.add(tr('Show Cell'), tr('Structure · View'), lambda: self.cell_switch.set_active(not self.cell_switch.get_active()), 'cell')
        s.add(tr('Show chemical bonds'), tr('Structure · View'), lambda: self.bond_switch.set_active(not self.bond_switch.get_active()), 'bond')
        s.add(tr('Persp.'), tr('Structure · View'), lambda: self.perspective_switch.set_active(not self.perspective_switch.get_active()), 'perspective')
        s.add(tr('Select atoms'), tr('Structure · Selection'), lambda: self.selection_entry.grab_focus(), 'select selection 选择')
        s.add(tr('Clear selection'), tr('Structure · Selection'), self.clear_selection, 'clear selection')
        for mode, label in (('hide', tr('Hide selected')), ('show-only', tr('Show only selected')), ('all', tr('Show all'))):
            s.add(label, tr('Structure · View'), lambda m=mode: self.show_hide(m), 'hide show 隐藏')
        s.add(tr('Play trajectory'), tr('Structure · Frames'), self.toggle_play, 'play xdatcar trajectory 轨迹 帧')
        s.add(tr('Edit structure'), tr('Structure · Edit'), lambda: self.show_struct_page('edit'), 'edit build 编辑 原子 表格')
        s.add(tr('Undo'), tr('Structure · Edit'), lambda: self.undo(False), 'undo ctrl+z')
        s.add(tr('Redo'), tr('Structure · Edit'), lambda: self.undo(True), 'redo')
        s.add(tr('Save as POSCAR…'), tr('File'), self.save_as, 'save poscar 保存 ctrl+s')
        s.add(tr('Export trajectory as XDATCAR…'), tr('File'), self.export_trajectory, 'export xdatcar trajectory 导出 轨迹')
        s.add(tr('Export image (PNG + script)…'), tr('File'), self.export_image, 'export png image picture render 导出 图片 截图')
        s.add(tr('Remove selected atoms'), tr('Structure · Edit'), lambda: self.edit_panel.delete_selected(), 'delete 删除')
        s.add(tr('Add atoms'), tr('Structure · Edit'), lambda: (self.show_struct_page('edit'), self.edit_panel.element_entry.grab_focus()), 'add atom 添加')
        s.add(tr('Lattice parameters'), tr('Structure · Edit'), lambda: (self.show_struct_page('edit'), self.edit_panel.crystal.grab_focus()), 'lattice cell 晶格')
        s.add(tr('Make supercell'), tr('Structure · Edit'), lambda: (self.show_struct_page('edit'), self.edit_panel.multiply_spins[0].grab_focus()), 'multiply supercell 超胞 扩胞')
        s.add(tr('Measure distance / angle / dihedral'), tr('Structure · Measure'), lambda: self.show_struct_page('measure'), 'measure distance angle dihedral 测量 距离 键长 键角')
        s.add(tr('Rotate atoms'), tr('Structure · Rotate'), lambda: self.show_struct_page('rotate'), 'rotate atoms 旋转')
        s.add(tr('Move / copy atoms'), tr('Structure · Move'), lambda: self.show_struct_page('move'), 'move copy translate 移动 复制 平移')
        s.add(tr('POSCAR text'), tr('Structure · Edit'), lambda: (self.show_struct_page('edit'), self.edit_panel.atom_stack.set_visible_child_name('text')), 'poscar text 文本')
        if not self.community:
            self._professional_commands(s)
        s.add(tr('Settings'), tr('Settings'), lambda: self.show_settings('general'), 'settings preferences 主题 强调色 球大小 potcar materials project key')
        s.add(tr('Element colors and radii'), tr('Settings'), lambda: self.show_settings('elements'), 'elements color radius 元素 颜色 半径 magmom potcar')
        s.add(tr('Reload current file'), tr('File'), lambda: self.reload_document(), 'reload refresh f5 刷新 重新读')
        s.add(tr('Structure summary to copy to an AI'), tr('File'), lambda: self.show_ai_summary(), 'ai chat chatgpt claude 摘要 context prompt')
        s.add(tr('AI assistant settings'), tr('Settings'), lambda: self.show_settings('ai'), 'ai claude ollama model effort key anthropic 模型 助手 本地')
        s.add(tr('Help and shortcuts'), tr('Help'), lambda: self.show_help(), 'help shortcuts keyboard mouse 快捷键 鼠标 命令行 command')
        s.add(tr('Resources: databases, tools, links'), tr('Help'), lambda: self.show_resources(), 'database tools links 数据库 网站 resources')
        s.add(tr('Help and community'), tr('Help'), lambda: self.activate_action('win.community', None), 'qq 微信 公众号 community')
        s.add(tr('Tutorial'), tr('Help'), lambda: self.activate_action('win.tutorial', None), 'tutorial')
        s.add(tr('About Q-Robot'), tr('Help'), lambda: self.activate_action('win.about', None), 'about version')
        s.add(tr('Q-Robot updates'), tr('Help'), self.show_updates,
              'update upgrade new version github 更新 升级 新版本')

    # ---- structure panel --------------------------------------------------------
    def _structure_panel(self):
        """结构 · 显示: selection, frames, view, display options, show/hide, information.

        Every control acts on the current tab; switching tabs reads that tab's state back.
        """
        self._syncing = False
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=12, margin_top=12, margin_bottom=12,
                      margin_start=12, margin_end=12)
        title = Gtk.Label(label=tr('Structure · View'), xalign=0)
        title.add_css_class('title-4')
        box.append(title)

        def heading(text):
            label = Gtk.Label(label=text, xalign=0, margin_top=4)
            label.add_css_class('heading')
            box.append(label)

        def boxed():
            group = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE)
            group.add_css_class('boxed-list')
            box.append(group)
            return group

        def row(group, label, widget, subtitle=None):
            item = Adw.ActionRow(title=label, subtitle=subtitle or '')
            item.add_suffix(widget)
            if isinstance(widget, Gtk.Switch):
                item.set_activatable_widget(widget)
            group.append(item)
            return item

        # Selection (1.x Selection box: zero-based indices, ranges, element names)
        heading(tr('Selection'))
        line = Gtk.Box(spacing=6)
        self.selection_entry = Gtk.Entry(hexpand=True, placeholder_text=tr('all, 0-9, Cu (indices start at 0)'))
        self.selection_entry.connect('activate', lambda *_: self.apply_selection_text())
        apply = Gtk.Button(icon_name='object-select-symbolic', tooltip_text=tr('Select from input (Enter)'))
        apply.connect('clicked', lambda *_: self.apply_selection_text())
        clear = Gtk.Button(label='0', tooltip_text=tr('Clear selection (or press Esc in the view)'))
        clear.connect('clicked', lambda *_: self.clear_selection())
        for widget in (self.selection_entry, apply, clear):
            line.append(widget)
        box.append(line)
        self.selection_label = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.selection_label.add_css_class('dim-label')
        box.append(self.selection_label)
        tip = Gtk.Label(label=tr('In the view: Space selects / deselects the atom under the cursor, Shift+left-drag toggles atoms in a box, Esc clears.'), xalign=0, wrap=True)
        tip.add_css_class('dim-label')
        tip.add_css_class('caption')
        box.append(tip)

        # Frames: initial / final / trajectory (1.x Control)
        self.frame_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        label = Gtk.Label(label=tr('Structure frames'), xalign=0, margin_top=4)
        label.add_css_class('heading')
        self.frame_box.append(label)
        self.frame_keys = []
        self.frame_choice = Gtk.DropDown.new_from_strings([])
        self.frame_choice.connect('notify::selected', lambda *_: self._frame_chosen())
        self.frame_box.append(self.frame_choice)
        steps = Gtk.Box(spacing=6)
        self.play_button = Gtk.Button(icon_name='media-playback-start-symbolic', tooltip_text=tr('Play / Pause'))
        self.play_button.connect('clicked', lambda *_: self.toggle_play())
        self.step_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, 0, 1, 1)
        self.step_scale.set_hexpand(True)
        self.step_scale.set_digits(0)
        self.step_scale.set_draw_value(False)
        self.step_scale.connect('value-changed', lambda *_: self._step_changed())
        self.step_label = Gtk.Label(width_chars=9)
        for widget in (self.play_button, self.step_scale, self.step_label):
            steps.append(widget)
        self.step_box = steps
        self.frame_box.append(steps)
        # Arrows (1.x Control › Arrows): forces or displacement of the shown frame
        self.arrow_box = Gtk.Box(spacing=6)
        self.arrow_box.append(Gtk.Label(label=tr('Arrows'), xalign=0))
        self.arrow_kinds = [None]
        self.arrow_choice = Gtk.DropDown.new_from_strings([tr('None')])
        self.arrow_choice.set_hexpand(True)
        self.arrow_choice.connect('notify::selected', lambda *_: self._arrow_chosen())
        self.arrow_box.append(self.arrow_choice)
        self.arrow_spin = Gtk.SpinButton.new_with_range(.1, 20., .1)
        self.arrow_spin.set_digits(1)
        self.arrow_spin.set_value(1.)
        self.arrow_spin.set_tooltip_text(tr('Arrow length ×'))
        self.arrow_spin.connect('value-changed', lambda *_: self._on_view(lambda v: v.set_arrows(v.arrows, self.arrow_spin.get_value())))
        self.arrow_box.append(self.arrow_spin)
        self.frame_box.append(self.arrow_box)
        self.arrow_info = Gtk.Label(xalign=0, wrap=True)
        self.arrow_info.add_css_class('caption')
        self.arrow_info.add_css_class('dim-label')
        self.frame_box.append(self.arrow_info)
        box.append(self.frame_box)
        self.play_source = None

        # View
        heading(tr('Viewpoint'))
        views = Gtk.Box(spacing=6, homogeneous=True)
        self.view_buttons = {}
        for name, label in VIEW_BUTTONS:
            button = Gtk.Button(label=label, action_name='win.view', action_target=GLib.Variant('s', name))
            views.append(button)
            self.view_buttons[name] = button
        fit = Gtk.Button(label=tr('Fit to window'), action_name='win.fit', tooltip_text=tr('Recenter and fit (Home in 1.x)'))
        views.append(fit)
        box.append(views)
        self.export_image_button = Gtk.Button(label=tr('Export image (PNG + replay script)…'), action_name='win.export-image',
                                              tooltip_text=tr('Renders a transparent PNG from the current viewpoint and saves a structure snapshot, the viewpoint and a replay script next to it'))
        box.append(self.export_image_button)

        # Display options
        heading(tr('Show'))
        options = boxed()
        self.cell_switch = Gtk.Switch(active=True, valign=Gtk.Align.CENTER)
        self.cell_switch.connect('notify::active', lambda *_: self._on_view(lambda v: v.set_cell_visible(self.cell_switch.get_active())))
        self.bond_switch = Gtk.Switch(active=False, valign=Gtk.Align.CENTER)
        self.bond_switch.connect('notify::active', lambda *_: self._on_view(lambda v: v.set_bonds_visible(self.bond_switch.get_active())))
        self.perspective_switch = Gtk.Switch(active=False, valign=Gtk.Align.CENTER)
        self.perspective_switch.connect('notify::active', lambda *_: self._on_view(lambda v: v.set_perspective(self.perspective_switch.get_active())))
        row(options, tr('Show Cell'), self.cell_switch)
        row(options, tr('Show chemical bonds'), self.bond_switch)
        row(options, tr('Persp.'), self.perspective_switch)
        from p4vasp.gtk4.structure_view import gl_failure, renderer_preference
        self.gl_switch = Gtk.Switch(active=renderer_preference() == 'gl' and gl_failure() is None, valign=Gtk.Align.CENTER)
        self.gl_switch.connect('notify::active', lambda *_: self.set_renderer('gl' if self.gl_switch.get_active() else 'cairo'))
        self.gl_row = row(options, tr('OpenGL view'), self.gl_switch, tr('Draws with the graphics card; off: Cairo view (slower, works everywhere)'))
        StructureView.on_renderer_failed = self.renderer_failed
        from p4vasp.resource_data import SPHERE_SIZE_RANGE
        self.sphere_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, *SPHERE_SIZE_RANGE, .1)
        self.sphere_scale.set_size_request(130, -1)
        self.sphere_scale.set_value(2.)
        self.sphere_scale.connect('value-changed', lambda *_: self._on_view(lambda v: v.set_sphere_size(self.sphere_scale.get_value())))
        row(options, tr('Sphere size'), self.sphere_scale)
        repeat = Gtk.Box(spacing=6, homogeneous=True)
        self.repeat_spins = []
        for axis in 'abc':
            spin = Gtk.SpinButton.new_with_range(1, 5, 1)
            spin.set_tooltip_text(tr('Number of cells shown along %s') % axis)
            spin.connect('value-changed', lambda *_: self._on_view(lambda v: v.set_repeat_counts([int(s.get_value()) for s in self.repeat_spins])))
            repeat.append(spin)
            self.repeat_spins.append(spin)
        label = Gtk.Label(label=tr('Cell repeat a × b × c (display only; the structure is unchanged)'), xalign=0, wrap=True)
        label.add_css_class('caption')
        box.append(label)
        box.append(repeat)

        # Show / hide (1.x Show/hide atoms)
        heading(tr('Show / hide atoms'))
        hide = Gtk.FlowBox(selection_mode=Gtk.SelectionMode.NONE, max_children_per_line=3, column_spacing=6, row_spacing=6,
                           homogeneous=True)
        self.hide_buttons = {}
        for mode, label, tip in (('show', tr('Show selected'), tr('Show the selected hidden atoms again')),
                                 ('hide', tr('Hide selected'), tr('Hide the selected atoms')),
                                 ('show-only', tr('Show only selected'), tr('Hide the other atoms')),
                                 ('hide-only', tr('Hide only selected'), tr('Show the other atoms and hide only the selected ones')),
                                 ('all', tr('Show all'), tr('Show all atoms'))):
            button = Gtk.Button(label=label, tooltip_text=tip)
            button.connect('clicked', lambda b, m=mode: self.show_hide(m))
            hide.append(button)
            self.hide_buttons[mode] = button
        box.append(hide)

        # Isosurface (1.x Control › Isosurface)
        heading(tr('Isosurface'))
        from p4vasp.gtk4.iso_panel import IsoPanel
        self.iso_panel = IsoPanel(self)
        box.append(self.iso_panel)

        # Information
        heading(tr('Structure info'))
        self.info = boxed()
        hint = Gtk.Label(label=tr('Mouse: left-drag rotates, Ctrl+left rotates about the line of sight, middle button pans, right-drag or wheel zooms. Editing atoms, lattice, supercell and saving are on the “Edit” page; measure, rotate and move each have a page.'),
                         xalign=0, wrap=True)
        hint.add_css_class('dim-label')
        box.append(hint)
        scroller = Gtk.ScrolledWindow(hscrollbar_policy=Gtk.PolicyType.NEVER, vexpand=True)
        scroller.set_child(box)

        # 显示 | 编辑 | 测量 | 旋转 | 移动
        self.edit_panel = EditPanel(self)
        self.measure_page = MeasurePage(self)
        self.rotate_page = RotatePage(self)
        self.move_page = MovePage(self)
        self.struct_stack = Gtk.Stack(transition_type=Gtk.StackTransitionType.CROSSFADE, vexpand=True)
        self.struct_stack.add_titled(scroller, 'display', tr('Show'))
        self.struct_stack.add_titled(self.edit_panel, 'edit', tr('Edit'))
        self.struct_stack.add_titled(self.measure_page, 'measure', tr('Measure'))
        self.struct_stack.add_titled(self.rotate_page, 'rotate', tr('Rotate'))
        self.struct_stack.add_titled(self.move_page, 'move', tr('Move'))
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        switcher = Gtk.StackSwitcher(stack=self.struct_stack, margin_top=8, margin_start=12, margin_end=12,
                                     halign=Gtk.Align.CENTER)
        page.append(switcher)
        page.append(self.struct_stack)
        self.struct_prepare = self.prepare_button()
        page.append(self.struct_prepare)
        return page

    def prepare_button(self):
        button = Gtk.Button(margin_start=12, margin_end=12, margin_top=6, margin_bottom=8)
        button.set_child(Gtk.Label(ellipsize=Pango.EllipsizeMode.END, max_width_chars=35))
        button.connect('clicked', self.prepare_inputs)
        return button

    def prepare_inputs(self, *_):
        if self.community:
            return self.select_section('input')
        if self.current_view() is not None:
            self.stop_play()
            self.input_panel.show('models')
            self.select_section('input')

    def show_struct_page(self, name):
        self.select_section('struct')
        self.struct_stack.set_visible_child_name(name)

    def refresh_panel(self):
        """Read the current tab's state into the panel."""
        self.stop_play()
        while (row := self.info.get_row_at_index(0)) is not None:
            self.info.remove(row)
        document = self.current_document()
        view = self.current_view()
        rows = [(tr('File'), document['path'] or tr('New structure, not saved yet'))] + documents.summary(document['structure'], document['data']) if document else \
            [(tr('No structure open'), tr('Drag a file or folder into the window'))]
        for label, value in rows:
            row = Adw.ActionRow(title=label, subtitle=value, subtitle_selectable=True)
            row.add_css_class('property')
            self.info.append(row)
        widgets = list(self.view_buttons.values())+list(self.hide_buttons.values())+[self.export_image_button,
            self.cell_switch, self.bond_switch, self.perspective_switch, self.sphere_scale, self.selection_entry, self.gl_switch]+self.repeat_spins
        for widget in widgets:
            widget.set_sensitive(view is not None)
        from p4vasp.gtk4.structure_view import gl_failure
        if gl_failure() is not None:
            self.gl_switch.set_sensitive(False)
        self._syncing = True
        try:
            if view is not None:
                self.cell_switch.set_active(view.show_cell)
                self.bond_switch.set_active(view.show_bonds)
                self.perspective_switch.set_active(view.perspective)
                self.gl_switch.set_active(view.renderer == 'gl')
                self.sphere_scale.set_value(view.radius_factor*2.)
                for spin, count in zip(self.repeat_spins, view.repeats):
                    spin.set_value(count)
            frames = document['frames'] if document else []
            self.frame_keys = [(key, count) for key, _, count in frames]
            self.frame_choice.set_model(Gtk.StringList.new([label for _, label, _ in frames]))
            current = getattr(view, 'frame', ('initial', 0)) if view else ('initial', 0)
            keys = [key for key, _ in self.frame_keys]
            self.frame_choice.set_selected(keys.index(current[0]) if current[0] in keys else 0)
            self.frame_box.set_visible(len(frames) > 1)
            self._sync_steps(view)
            self._sync_arrows(view)
        finally:
            self._syncing = False
        self.edit_panel.refresh()
        for page in (self.rotate_page, self.move_page):
            page.refresh()
        self.iso_panel.refresh()
        self.update_selection(view)
        for button in ([self.struct_prepare] if self.community else [self.struct_prepare, self.model_prepare]):
            button.set_sensitive(view is not None)
            label = tr('Inputs Prep.')
            if view is not None:
                label = document['title'] + ' → ' + label
            button.get_child().set_text(label)
            button.set_tooltip_text(label)
        if not self.community:
            self.input_panel.refresh()
            self.analysis_panel.refresh()
            if self.ai_panel.get_mapped():
                self.ai_panel.refresh()

    # ---- renderer (OpenGL / Cairo) ------------------------------------------------------
    def set_renderer(self, name):
        """显示 › OpenGL view: switch every structure tab and remember the choice."""
        if self._syncing:
            return
        from p4vasp.gtk4.structure_view import gl_failure
        for view in self.structure_views():
            view.use_renderer(name)
        if name == 'gl' and gl_failure() is not None:
            self.renderer_failed(gl_failure())
            return
        from p4vasp import general_settings
        from p4vasp.resource_data import ResourceStore
        try:
            general_settings.save(ResourceStore(), dict(structure_renderer=name))
        except Exception as error:
            self.toast(tr('Not saved: %s') % error)

    def renderer_failed(self, reason):
        """OpenGL could not be used: every tab draws with Cairo; say why once."""
        for view in self.structure_views():
            view.use_renderer('cairo')
        self._syncing, syncing = True, self._syncing
        try:
            self.gl_switch.set_active(False)
        finally:
            self._syncing = syncing
        self.gl_switch.set_sensitive(False)
        self.gl_row.set_subtitle(tr('Not available: %s') % reason)
        if not getattr(self, '_gl_notice', False):
            self._gl_notice = True
            self.toast(tr('OpenGL view unavailable; using the Cairo view (%s)') % reason)

    def _on_view(self, apply):
        """Apply a panel change to the current tab (not while the panel is being synced)."""
        view = self.current_view()
        if view is not None and not self._syncing:
            apply(view)

    # ---- selection ---------------------------------------------------------------------
    def update_selection(self, view=None):
        view = view or self.current_view()
        document = getattr(view, 'document', None)
        if view is None or view is self.current_view():
            self.measure_page.refresh()
        if view is None or document is None:
            self.selection_label.set_text('')
            return
        atoms = view.selected_atoms()
        if atoms:
            from p4vasp.selection_render import selection_summary
            text = tr('%d selected: %s') % (len(atoms), selection_summary(view.data['symbols'], atoms))
        else:
            text = tr('No atoms selected')
        self.selection_label.set_text(text)
        self.edit_panel.sync_table_selection(view)
        if not self.selection_entry.has_focus():
            self.selection_entry.set_text(view.selection_text(document['structure']))
        if view is self.current_view() and atoms:
            self.set_status(text)

    def apply_selection_text(self):
        view = self.current_view()
        if view is None:
            return
        text = self.selection_entry.get_text().strip()
        try:
            view.select_text(text, view.document['structure']) if text else view.set_selection([])
        except Exception as error:
            self.toast(tr('Invalid selection expression: %s') % error)

    def clear_selection(self):
        view = self.current_view()
        if view is not None:
            view.set_selection([])

    def show_hide(self, mode):
        view = self.current_view()
        if view is not None:
            view.show_hide(mode)
            shown = len(view.positions)-len(view.hidden)
            self.set_status(tr('Showing %d / %d atoms') % (shown, len(view.positions)))

    # ---- frames ------------------------------------------------------------------------
    def _sync_steps(self, view):
        key, step = getattr(view, 'frame', ('initial', 0)) if view else ('initial', 0)
        count = dict(self.frame_keys).get(key, 1)
        self.step_box.set_visible(key == 'sequence')
        self.step_scale.set_range(0, max(1, count-1))
        self.step_scale.set_value(step)
        self.step_label.set_text('%d / %d' % (step+1, count))

    # ---- arrows ----------------------------------------------------------------------------
    ARROW_LABELS = {'forces': 'Forces', 'from_initial': 'Step - Initial', 'to_final': 'Final - Step'}

    def _sync_arrows(self, view):
        """Offer the arrow kinds of the current tab's file and show its choice."""
        from p4vasp import arrow_data
        kinds = arrow_data.available(view.document) if view is not None else []
        self.arrow_kinds = [None]+kinds
        self.arrow_choice.set_model(Gtk.StringList.new([tr('None')]+[tr(self.ARROW_LABELS[k]) for k in kinds]))
        kind = view.arrow_kind if view is not None and view.arrow_kind in kinds else None
        self.arrow_choice.set_selected(self.arrow_kinds.index(kind))
        self.arrow_spin.set_value(view.arrow_scale if view is not None else 1.)
        self.arrow_box.set_visible(bool(kinds))
        if view is not None and view.arrow_kind is not None:
            self.update_arrows(view)  # the frame or the structure may have changed (edits, reload)
        self._arrow_info(view)

    def _arrow_chosen(self):
        view = self.current_view()
        if self._syncing or view is None:
            return
        index = self.arrow_choice.get_selected()
        view.arrow_kind = self.arrow_kinds[index] if 0 <= index < len(self.arrow_kinds) else None
        self.update_arrows(view)

    def update_arrows(self, view):
        """Recompute the arrows of view's shown frame (after a frame change or a new choice)."""
        from p4vasp import arrow_data
        vectors = None
        if view.arrow_kind is not None:
            key, step = getattr(view, 'frame', ('initial', 0))
            try:
                vectors = arrow_data.vectors(view.document, key, step, view.arrow_kind, documents.frame_data)
            except Exception as error:
                self.toast(tr('Cannot read this frame: %s') % error)
        view.set_arrows(vectors)
        if view is self.current_view():
            self._arrow_info(view)

    def _arrow_info(self, view):
        from p4vasp import arrow_data
        text = ''
        if view is not None and view.arrow_kind is not None:
            best = arrow_data.largest(view.arrows, view.hidden)
            unit = 'eV/Å' if view.arrow_kind == 'forces' else 'Å'
            text = tr('Longest: %.3g %s (atom %d)') % (best[0], unit, best[1]) if best else tr('No arrows for this frame')
        self.arrow_info.set_text(text)
        self.arrow_info.set_visible(bool(text))

    def _frame_chosen(self):
        if self._syncing:
            return
        index = self.frame_choice.get_selected()
        if 0 <= index < len(self.frame_keys):
            self.show_frame(self.frame_keys[index][0], 0)

    def _step_changed(self):
        if not self._syncing:
            self.show_frame('sequence', int(round(self.step_scale.get_value())))

    def show_frame(self, key, step=0):
        """Show the initial / final structure or one trajectory step in the current tab."""
        view = self.current_view()
        if view is None:
            return
        try:
            data = documents.frame_data(view.document, key, step)
        except Exception as error:
            self.stop_play()
            self.toast(tr('Cannot read this frame: %s') % error)
            return
        view.frame = (key, step)
        was_editable, view.editable = view.editable, key == 'initial'
        view.show_frame(data)
        self.update_arrows(view)
        if was_editable != view.editable:
            for page in (self.edit_panel, self.rotate_page, self.move_page):
                page.refresh()
        self.measure_page.refresh()
        self._syncing = True
        try:
            keys = [k for k, _ in self.frame_keys]
            if key in keys and self.frame_choice.get_selected() != keys.index(key):
                self.frame_choice.set_selected(keys.index(key))  # Play switches to the trajectory
            self._sync_steps(view)
        finally:
            self._syncing = False
        if not self.community:
            self.input_panel.refresh()

    def toggle_play(self):
        if self.play_source is not None:
            self.stop_play()
            return
        view = self.current_view()
        if view is None:
            return
        key, step = getattr(view, 'frame', ('initial', 0))
        count = dict(self.frame_keys).get('sequence', 1)
        if key != 'sequence' or step >= count-1:
            self.show_frame('sequence', 0)

        def tick():
            current = self.current_view()
            if current is not view:
                self.play_source = None
                self.play_button.set_icon_name('media-playback-start-symbolic')
                return GLib.SOURCE_REMOVE
            _, at = view.frame
            if at >= count-1:
                self.stop_play()
                return GLib.SOURCE_REMOVE
            self.show_frame('sequence', at+1)
            return GLib.SOURCE_CONTINUE
        self.play_source = GLib.timeout_add(200, tick)
        self.play_button.set_icon_name('media-playback-pause-symbolic')

    def stop_play(self):
        if getattr(self, 'play_source', None) is not None:
            GLib.source_remove(self.play_source)
            self.play_source = None
        if hasattr(self, 'play_button'):
            self.play_button.set_icon_name('media-playback-start-symbolic')

    # ---- state helpers ----------------------------------------------------------
    def current_document(self):
        page = self.tabs.get_selected_page()
        return getattr(page.get_child(), 'document', None) if page else None

    def show_settings(self, page='general'):
        """主菜单 › 设置… (Ctrl+,); one settings window at a time."""
        if self.community and page == 'ai':
            return self.select_section('ai')
        from p4vasp.gtk4.settings_dialog import SettingsDialog
        dialog = getattr(self, 'settings_dialog', None)
        if dialog is None:
            dialog = self.settings_dialog = SettingsDialog(self)
            dialog.connect('closed', lambda d: setattr(self, 'settings_dialog', None) if self.settings_dialog is d else None)
            dialog.show_page(page)
            dialog.present(self)
        else:
            dialog.show_page(page)
        return dialog

    def show_help(self):
        """帮助与快捷键 (F1)."""
        from p4vasp.gtk4.help_dialog import HelpDialog
        return self._single('help_dialog', HelpDialog)

    def show_tutorial(self):
        from p4vasp.gtk4.help_dialog import HelpDialog
        return self._single('tutorial_dialog', lambda: HelpDialog(tutorial=True))

    def show_updates(self):
        return self.updates.check_now()

    def show_resources(self):
        """资源: databases, tools and links (1.x Database menu)."""
        from p4vasp.gtk4.help_dialog import ResourcesDialog
        return self._single('resources_dialog', lambda: ResourcesDialog(self))

    def _single(self, name, make):
        """Present one dialog per kind; a second request brings the open one back."""
        dialog = getattr(self, name, None)
        if dialog is not None:
            dialog.present(self)
            return dialog
        dialog = make()
        setattr(self, name, dialog)
        dialog.connect('closed', lambda d: setattr(self, name, None) if getattr(self, name, None) is d else None)
        dialog.present(self)
        return dialog

    def show_ai_summary(self):
        """复制给 AI 的结构摘要 (1.x AI chat) for the current tab."""
        if self.community:
            return self.select_section('ai')
        from p4vasp.gtk4.chat_dialog import ChatContextDialog
        dialog = self._single('ai_summary_dialog', lambda: ChatContextDialog(self))
        dialog.capture()
        return dialog

    # ---- 重新读取 (F5) -----------------------------------------------------------------
    def reload_target(self):
        """(document, view) to reread: the current tab's file, or the calculation behind a plot tab."""
        document = self.analysis_document()
        return document, (self.structure_view_of(document) if document is not None else None)

    def reload_document(self):
        """Read the current tab's file again in place (1.x File › Reload data); asks before dropping edits."""
        document, view = self.reload_target()
        if document is None or view is None:
            self.toast(tr('No file to reload: open a file first'))
            return None
        if document['path'] is None:
            self.toast(tr('%s is a new structure; there is no file to reload') % document['title'])
            return None
        if not document.get('modified'):
            return self._reread(document, view)
        dialog = Adw.AlertDialog(heading=tr('Discard changes and reload?'),
                                 body=tr('The initial structure of %s has unsaved changes; reloading will discard them.') % document['title'])
        dialog.add_response('cancel', tr('Cancel'))
        dialog.add_response('reload', tr('Reload file'))
        dialog.set_response_appearance('reload', Adw.ResponseAppearance.DESTRUCTIVE)
        dialog.set_close_response('cancel')
        dialog.connect('response', lambda d, r: self._reread(document, view) if r == 'reload' else None)
        dialog.present(self)
        self.reload_dialog = dialog
        return dialog

    def _reread(self, document, view):
        self.loading += 1
        self.set_status(tr('Reloading %s…') % document['path'])
        path = document['path']

        def work():
            try:
                result, error = documents.load(path), None
            except Exception as problem:  # reported; the tab keeps the old data
                result, error = None, problem
            GLib.idle_add(self._reread_done, document, view, result, error)
        threading.Thread(target=work, daemon=True).start()
        return None

    def _reread_done(self, document, view, result, error):
        self.loading -= 1
        if error is not None:
            self.toast(tr('Reload failed; the tab keeps its previous content: %s') % error)
            self.set_status(tr('Reloading %s failed') % document['path'])
            return GLib.SOURCE_REMOVE
        old_frames = {key: count for key, _, count in document['frames']}
        key, step = view.frame
        document.clear()
        document.update(result)  # same dict: plot tabs and analysis tabs stay linked to it
        frames = {k: count for k, _, count in document['frames']}
        if key not in frames:
            key, step = 'initial', 0
        step = min(step, frames[key]-1)
        page = self.tabs.get_page(view)
        page.set_title(document['title'])
        selected = self.tabs.get_selected_page() is page
        if selected:
            self.refresh_panel()
            self.show_frame(key, step)
        else:
            view.frame = (key, step)
            view.editable = key == 'initial'
            view.show_frame(documents.frame_data(document, key, step))
        for child in (() if self.community else self.analysis_panel.analysis_pages()):
            if child.document is document:
                child.data = None  # stale: reread when shown
                if self.plot_tab(document, child.plot_key) is not None or child.get_mapped():
                    child.load(force=True)
        added = sum(frames.values()) - sum(old_frames.values())
        more = tr(', %d new frames') % added if added > 0 else ''
        self.set_status(tr('Reloaded %s (%d atoms%s)') % (document['path'], len(document['data']['symbols']), more))
        self.toast(tr('Reloaded %s%s') % (document['title'], more))
        return GLib.SOURCE_REMOVE

    def structure_views(self):
        views = []
        for index in range(self.tabs.get_n_pages()):
            child = self.tabs.get_nth_page(index).get_child()
            if isinstance(child, StructureView):
                views.append(child)
        return views

    def refresh_elements(self):
        """设置 › 元素 saved: reread colors / radii for new documents and redraw open tabs."""
        import p4vasp.util
        p4vasp.util.atomtypes_ = None
        for view in self.structure_views():
            view.refresh_elements()

    def current_view(self):
        page = self.tabs.get_selected_page()
        child = page.get_child() if page else None
        return child if isinstance(child, StructureView) else None

    def analysis_document(self):
        """Document of the current tab for 分析: a structure tab's or a plot tab's source."""
        page = self.tabs.get_selected_page()
        child = page.get_child() if page else None
        document = getattr(child, 'document', None) or getattr(child, 'source', None)
        # tabs made by an analysis (vibration animation, displaced structure) belong to their calculation
        return document.get('analysis_source', document) if document else None

    def structure_view_of(self, document):
        for index in range(self.tabs.get_n_pages()):
            child = self.tabs.get_nth_page(index).get_child()
            if isinstance(child, StructureView) and child.document is document:
                return child
        return None

    def plot_tab(self, source, key):
        for index in range(self.tabs.get_n_pages()):
            child = self.tabs.get_nth_page(index).get_child()
            if getattr(child, 'plot_key', None) == key and getattr(child, 'source', None) is source:  # PlotTab, ReciprocalTab
                return child
        return None

    def open_plot(self, source, key, plot, title, select=True, keep_view=False):
        """分析: show plot in the (source, key) plot tab, creating it; returns the PlotTab."""
        tab = self.plot_tab(source, key)
        if tab is None:
            tab = PlotTab(self, source, key, plot, title.replace(' · ', '_').replace(' ', '_'))
            page = self.tabs.append(tab)
            page.set_title(title)
            page.set_icon(Gio.ThemedIcon.new('x-office-spreadsheet-symbolic'))
            page.set_tooltip(GLib.markup_escape_text(source.get('path') or source['title']))
        else:
            tab.set_plot(plot, keep_view)  # keep_view: same axes, keep the zoom (STM contrast)
        if select:
            self.tabs.set_selected_page(self.tabs.get_page(tab))
        self.set_status(punct('%s: %s') % (title, plot.title))
        return tab

    def open_reciprocal(self, source, scene, title, select=True):
        """分析 · k-points and Brillouin zone: show scene in the source's reciprocal tab, creating it."""
        from p4vasp.gtk4.reciprocal_view import ReciprocalTab
        tab = self.plot_tab(source, ReciprocalTab.plot_key)
        if tab is None:
            tab = ReciprocalTab(self, source, scene, title.replace(' · ', '_').replace(' ', '_'))
            page = self.tabs.append(tab)
            page.set_title(title)
            page.set_icon(Gio.ThemedIcon.new('globe-symbolic'))
            page.set_tooltip(GLib.markup_escape_text(source.get('path') or source['title']))
        else:
            tab.set_scene(scene)
        if select:
            self.tabs.set_selected_page(self.tabs.get_page(tab))
        self.set_status(title)
        return tab

    def set_status(self, text):
        self.status.set_text(text)

    def toast(self, text, button=None, action=None, target=None):
        """Short message; optionally with a button running a window action (e.g. 打开)."""
        toast = Adw.Toast(title=GLib.markup_escape_text(text), timeout=6)
        if button:
            toast.set_button_label(button)
            toast.set_action_name(action)
            if target is not None:
                toast.set_action_target_value(GLib.Variant('s', target))
        self.toasts.add_toast(toast)
        self.set_status(text)
        return toast

    def select_section(self, name):
        if name == 'activate' and not self.community:
            return self.show_settings()
        self.sections.select_row(self.section_rows[name])

    def _section_selected(self, sections, row):
        if row is None:
            return
        preview = self.community and row.section in community.PREVIEWS
        if preview:
            self.stop_play()
            self._professional_panels()
            self.model_prepare.get_child().set_text(self.struct_prepare.get_child().get_text())
            self.preview_description.set_text(community.PREVIEWS[row.section][1])
        if row.section == 'activate':
            self.preview_target = self.active_section if self.active_section in community.PREVIEWS else None
        self.preview_bar.set_visible(preview)
        self.paned.set_sensitive(not preview)
        self.documents_area.set_opacity(0.76 if preview else 1.0)
        self.active_section = row.section
        if row.section == 'scripts' and self.scripts is None:
            from p4vasp.gtk4.scripts_page import ScriptsPage
            self.scripts = ScriptsPage(self)
            self.workspace.add_named(self.scripts, 'scripts')
        if row.section in ('shortcuts', 'resources') and self.workspace.get_child_by_name(row.section) is None:
            from p4vasp.gtk4.reference_pages import ResourcesPage, ShortcutsPage
            page = ShortcutsPage() if row.section == 'shortcuts' else ResourcesPage()
            self.workspace.add_named(page, row.section)
        standalone = row.section in ('welcome', 'scripts', 'shortcuts', 'resources', 'support', 'activate')
        if standalone:
            self.stop_play()
        else:
            if row.section == 'run' and not preview:
                self.run_panel.enter()
            self.panel.set_visible_child_name(row.section)
        self.status.set_visible(not standalone)
        self.workspace.set_visible_child_name(row.section if standalone else 'work')
        self._sync_documents()

    def _document_selected(self, *_):
        self._sync_documents()
        self.refresh_panel()

    def _sync_documents(self):
        has_page = self.tabs.get_selected_page() is not None
        self.documents_area.set_visible_child(self.tabs if has_page else self.empty)
        visible = has_page and self.workspace.get_visible_child() is self.paned
        self.tab_bar.set_visible(visible)
        self.structure_open.set_visible(visible and self.active_section == 'struct')
        self.empty_open.set_visible(self.active_section == 'struct')
        for name in ('close-tab', 'reload', 'save-as', 'export-image', 'export-trajectory',
                     'undo', 'redo', 'ai-summary', 'fit', 'view'):
            self.lookup_action(name).set_enabled(visible and not self.preview_bar.get_visible())

    def set_view(self, name):
        view = self.current_view()
        if view:
            view.set_view(name)

    def fit_view(self):
        view = self.current_view()
        if view:
            view.fit_view()

    # ---- opening files ------------------------------------------------------------
    def choose_files(self):
        dialog = Gtk.FileDialog(title=tr('Open calculation files'), modal=True)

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
            if document and document['path'] and documents.same_path(document['path'], path):
                return page
        return None

    def open_file(self, path):
        existing = self.page_for(path)
        if existing is not None:
            self.select_section('struct')
            self.tabs.set_selected_page(existing)
            return
        self.loading += 1
        self.set_status(tr('Reading %s…') % path)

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
            self.toast(tr('Cannot open %s: %s') % (os.path.basename(path), error))
            return GLib.SOURCE_REMOVE
        self.add_document(document)
        self.select_section('struct')
        documents.remember(path)
        self.update_recent()
        self.set_status(tr('Opened %s (%d atoms)') % (document['path'], len(document['data']['symbols'])))
        return GLib.SOURCE_REMOVE

    def add_document(self, document):
        """Show a document in a new tab and select it; returns the view."""
        if self.workspace.get_visible_child() is not self.paned or self.preview_bar.get_visible():
            self.select_section('struct')
        view = StructureView()
        view.show_bonds = False   # bonds hidden by default (user request 2026-12-16)
        view.document = document
        if document.get('boxed'):
            view.show_cell = False
        view.frame = ('initial', 0)
        view.on_selection = self.update_selection
        view.editable = True
        view.on_edit = lambda operation, argument, v=view: self.view_edit(v, operation, argument)
        view.show_structure(document['data'])
        page = self.tabs.append(view)
        page.set_title(('● ' if document.get('modified') else '')+document['title'])
        page.set_tooltip(GLib.markup_escape_text(document['path'] or tr('New structure, not saved yet (Ctrl+S saves as POSCAR)')))
        self.tabs.set_selected_page(page)
        return view

    def open_structure(self, structure, title, folder=None):
        """建模: show a structure that has no file yet in a new tab, marked unsaved (●)."""
        view = self.add_document(documents.new_document(structure, title, folder))
        view.default_zoom = view.zoom = 1.  # whole cell in view, as the 1.x model previews (files open at 2×)
        view.queue_draw()
        self.set_status(tr('Opened %s in a new tab (%d atoms, not saved). Save it with “Save as POSCAR…” (Ctrl+S); view, edit, measure or export images in the “Structure” group.') % (title, len(structure)))
        return view

    def open_trajectory(self, structures, title, label, folder=None, end_labels=(tr('Initial structure'), tr('Last structure'))):
        """建模 · NEB: unsaved tab whose frames play on the 显示 page like a trajectory; shows the sequence."""
        view = self.add_document(documents.new_trajectory(structures, title, label, folder, end_labels))
        view.default_zoom = view.zoom = 1.
        self.refresh_panel()
        self.show_frame('sequence', 0)
        self.set_status(tr('Opened %s in a new tab (%d frames, not saved). Step through or play it under “Structure frames” in “Structure · View”.') % (title, len(structures)))
        return view

    def update_recent(self):
        menu = Gio.Menu()
        for path in documents.recent():
            item = Gio.MenuItem.new(documents.title_for(path), None)
            item.set_action_and_target_value('win.open-recent', GLib.Variant('s', path))
            menu.append_item(item)
        if not menu.get_n_items():
            menu.append(tr('(No recent files yet)'), 'win.none')
        self.open_button.set_menu_model(menu)

    # ---- tabs --------------------------------------------------------------------------
    def _close_page(self, view, page):
        # Only changed structures need confirmation.
        document = getattr(page.get_child(), 'document', None)
        if not (document and document.get('modified')):
            view.close_page_finish(page, True)
            return Gdk.EVENT_STOP
        body = tr('%s is a new structure and has not been saved.') if document['path'] is None else tr('The initial structure of %s has unsaved changes.')
        dialog = Adw.AlertDialog(heading=tr('Save changes before closing?'), body=body % document['title'])
        dialog.add_response('cancel', tr('Cancel'))
        dialog.add_response('discard', tr("Don't save"))
        dialog.add_response('save', tr('Save as…'))
        dialog.set_response_appearance('discard', Adw.ResponseAppearance.DESTRUCTIVE)
        dialog.set_response_appearance('save', Adw.ResponseAppearance.SUGGESTED)
        dialog.set_default_response('save')
        dialog.set_close_response('cancel')

        def answered(dialog, response):
            if getattr(dialog, 'answered', False):
                return  # one answer per question
            dialog.answered = True
            view.close_page_finish(page, response == 'discard')
            if response == 'save':
                self.tabs.set_selected_page(page)
                self.save_as()
        dialog.connect('response', answered)
        dialog.present(self)
        self.close_dialog = dialog
        return Gdk.EVENT_STOP

    def unsaved(self):
        titles = []
        for index in range(self.tabs.get_n_pages()):
            document = getattr(self.tabs.get_nth_page(index).get_child(), 'document', None)
            if document and document.get('modified'):
                titles.append(document['title'])
        return titles

    def confirm_quit(self, then):
        """Run then() now, or after the user agrees to drop unsaved structure edits."""
        titles = self.unsaved()
        if not titles:
            then()
            return None
        dialog = Adw.AlertDialog(heading=tr('Discard changes before quitting?'),
                                 body=tr('The structures in these tabs have unsaved changes:\n%s') % '\n'.join(titles))
        dialog.add_response('cancel', tr('Cancel'))
        dialog.add_response('discard', tr('Quit without saving'))
        dialog.set_response_appearance('discard', Adw.ResponseAppearance.DESTRUCTIVE)
        dialog.set_close_response('cancel')
        dialog.connect('response', lambda d, response: response == 'discard' and then())
        dialog.present(self)
        self.close_dialog = dialog
        return dialog

    def _close_request(self, *_):
        if getattr(self, 'closing', False) or not self.unsaved():
            return False

        def close():
            self.closing = True
            self.close()
        self.confirm_quit(close)
        return True

    # ---- editing -------------------------------------------------------------------------
    def edit(self, label, change, clear_selection=False, view=None):
        """Apply change(structure) to the initial structure of a tab, with undo.

        Returns False (and leaves the structure as it was) when the change fails.
        """
        from p4vasp.structure_history import StructureHistory
        view = view or self.current_view()
        if view is None:
            return False
        if not view.editable:
            self.toast(tr('Only the initial structure can be edited: go back to it in “Structure frames”'))
            return False
        document = view.document
        structure = document['structure']
        history = document.get('history')
        if history is None:
            history = document['history'] = StructureHistory(structure, view.selected)
        before = history.snapshot()
        try:
            change(structure)
            if not len(structure):
                raise ValueError(tr('Cannot delete all atoms'))
        except Exception as error:
            structure.setStructure(before[0])
            reason = (str(error).strip().splitlines() or [type(error).__name__])[0]
            self.toast(tr('%s not done: %s') % (label, reason))
            return False
        history.record(before)
        if not history.undo or history.undo[-1] is not before:
            return True  # nothing changed
        if clear_selection:
            view.selected.setSelection([])
            view.marked_images = {}
        self.structure_changed(view, tr('Done: %s') % label)
        return True

    def view_edit(self, view, operation, argument):
        """Delete / arrows / Shift+arrows / Ctrl+drag in the view (1.x Show)."""
        from p4vasp import atom_movement
        atoms = view.selected_atoms()
        if not atoms:
            self.set_status(tr('Select atoms first: Space selects the atom under the cursor, or Shift+drag a box'))
            return
        change, label = {
            'delete': (lambda s: atom_movement.delete_selected(s, atoms, len(s)), tr('Delete %d atoms') % len(atoms)),
            'move': (lambda s: atom_movement.move_selected(s, atoms, argument), tr('Move selected atoms')),
            'translate': (lambda s: atom_movement.translate_selected(s, atoms, argument), tr('Translate selected atoms')),
            'rotate': (lambda s: atom_movement.rotate_selected(s, atoms, argument), tr('Rotate selected atoms')),
        }[operation]
        self.edit(label, change, clear_selection=operation == 'delete', view=view)

    def structure_changed(self, view, message):
        """Redraw a tab after its initial structure changed (camera, repeats and hidden atoms stay)."""
        from p4vasp.mode_render import structure_data
        document = view.document
        data = structure_data(document['structure'])
        document['data'] = data
        document['cache'] = {('initial', 0): data}
        view.show_frame(data)
        self.mark_modified(view, True)
        if view is self.current_view():
            self.refresh_panel()
        self.set_status(tr('%s. Save with “Save as POSCAR…” (Ctrl+S).') % message)

    def mark_modified(self, view, value):
        view.document['modified'] = value
        page = self.tabs.get_page(view)
        page.set_title(('● ' if value else '')+view.document['title'])

    def undo(self, redo=False):
        """Ctrl+Z / Ctrl+Shift+Z: text fields keep their own undo, otherwise the structure history."""
        focus = self.get_focus()
        if isinstance(focus, Gtk.Text):
            focus.activate_action('text.redo' if redo else 'text.undo', None)
            return
        if isinstance(focus, Gtk.TextView):
            buffer = focus.get_buffer()
            buffer.redo() if redo else buffer.undo()
            return
        view = self.current_view()
        if view is None:
            return
        history = view.document.get('history')
        if not view.editable:
            self.toast(tr('Only the initial structure can be edited: go back to it in “Structure frames”'))
        elif history is not None and history.restore(redo=redo):
            self.structure_changed(view, tr('Redone') if redo else tr('Undone'))
        else:
            self.set_status(tr('Nothing to redo') if redo else tr('Nothing to undo'))

    # ---- saving --------------------------------------------------------------------------
    def frame_structure(self, view):
        """The Structure shown in a tab (initial, final or one trajectory step)."""
        key, step = view.frame
        system = view.document['system']
        if key == 'initial':
            return view.document['structure']
        return system.FINAL_STRUCTURE if key == 'final' else system.STRUCTURE_SEQUENCE_L[step]

    def _folder(self, document):
        path = document['path']
        if path is None:
            return document.get('folder') or os.path.expanduser('~')
        return path if os.path.isdir(path) else os.path.dirname(path)

    def _save_dialog(self, title, name, callback):
        document = self.current_document()
        dialog = Gtk.FileDialog(title=title, modal=True, initial_name=name)
        dialog.set_initial_folder(Gio.File.new_for_path(self._folder(document)))

        def done(dialog, result):
            try:
                target = dialog.save_finish(result)
            except GLib.Error:
                return  # cancelled
            if target is not None and target.get_path():
                callback(target.get_path())
        dialog.save(self, None, done)
        return dialog

    def save_as(self):
        if self.current_view() is not None:
            self._save_dialog(tr('Save as POSCAR'), 'POSCAR', self.save_to)

    def save_to(self, path):
        """Write the structure shown in the current tab as POSCAR (VASP 5 format)."""
        view = self.current_view()
        if view is None:
            return False
        try:
            structure_ops.save_poscar(self.frame_structure(view), path)
        except Exception as error:
            self.toast(tr('Save failed: %s') % error)
            return False
        document = view.document
        if document['path'] is None:  # a new structure now has its file
            document['path'] = os.path.abspath(path)
            document['title'] = documents.title_for(document['path'])
            self.tabs.get_page(view).set_tooltip(GLib.markup_escape_text(document['path']))
            documents.remember(document['path'])
            self.update_recent()
        if view.frame[0] == 'initial':
            self.mark_modified(view, False)
        if view is self.current_view():
            self.refresh_panel()
        self.toast(tr('Saved %s') % path)
        return True

    def export_image(self):
        """导出图片: studio PNG of the current view plus the replay bundle (1.x Export PNG+Script)."""
        from p4vasp.gtk4.export_dialog import ExportDialog
        view = self.current_view()
        if view is None:
            self.toast(tr('Open a structure first'))
            return None
        self.export_dialog = ExportDialog(self, view)
        self.export_dialog.present(self)
        return self.export_dialog

    def sequence_count(self, document):
        return dict((key, count) for key, _, count in document['frames']).get('sequence', 0)

    def export_trajectory(self):
        document = self.current_document()
        if document is None or not self.sequence_count(document):
            self.toast(tr('This file has no trajectory (ionic steps or XDATCAR) to export'))
            return
        self._save_dialog(tr('Export trajectory as XDATCAR'), 'XDATCAR_Q-Robot', self.export_to)

    def export_to(self, path):
        document = self.current_document()
        count = self.sequence_count(document) if document else 0
        if not count:
            return False
        folder = self._folder(document)
        sources = [document['path'] or '']+[os.path.join(folder, name) for name in ('XDATCAR', 'vasprun.xml', 'OUTCAR')]
        if any(documents.same_path(path, source) for source in sources if os.path.exists(source)):
            self.toast(tr('Cannot overwrite the calculation file being read; choose another name'))
            return False
        try:
            sequence = document['system'].STRUCTURE_SEQUENCE_L
            written = structure_ops.write_xdatcar((sequence[i] for i in range(count)), path)
        except Exception as error:
            self.toast(tr('Export failed: %s') % error)
            return False
        self.toast(tr('Exported %d frames to %s') % (written, path))
        return True

    def close_tab(self):
        page = self.tabs.get_selected_page()
        if page is not None and self.workspace.get_visible_child() is self.paned:
            self.tabs.close_page(page)
