"""V2 main window, laid out as in the mockup the user confirmed on 2026-12-13.

  header bar:  [打开 ▾ recent]   [搜索功能（Ctrl+K）]   [main menu]
  tab bar:     欢迎 | Cu111_CO/POSCAR | ...
  body:        sections (结构 建模 输入文件 分析 AI 助手) | view | section panel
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
import threading

from gi.repository import Pango

from p4vasp.gtk4 import Adw, Gdk, Gio, GLib, Gtk
from p4vasp import structure_ops
from p4vasp.gtk4 import community, documents
from p4vasp.gtk4.edit_panel import EditPanel
from p4vasp.gtk4.model_panel import ModelPanel
from p4vasp.gtk4.input_panel import InputPanel
from p4vasp.gtk4.analysis_panel import AnalysisPanel
from p4vasp.gtk4.plot_view import PlotTab
from p4vasp.gtk4.tool_pages import MeasurePage, MovePage, RotatePage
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
        section.append('另存为 POSCAR…', 'win.save-as')
        section.append('重新读取', 'win.reload')
        section.append('导出图片…', 'win.export-image')
        section.append('复制给 AI 的结构摘要…', 'win.ai-summary')
        section.append('关闭标签', 'win.close-tab')
        menu.append_section(None, section)
        section = Gio.Menu()
        section.append('设置…', 'win.settings')
        menu.append_section(None, section)
        section = Gio.Menu()
        section.append('帮助与快捷键', 'win.help')
        section.append('资源（数据库、工具、链接）', 'win.resources')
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
        self.model_panel = ModelPanel(self)
        self.panel.add_named(self.model_panel, 'model')
        self.input_panel = InputPanel(self)
        self.panel.add_named(self.input_panel, 'input')
        self.analysis_panel = AnalysisPanel(self)
        self.panel.add_named(self.analysis_panel, 'analysis')
        for name, (title, tools, phase) in PLANNED.items():
            page = Adw.StatusPage(title=title, description='%s\n\n%s 搬入 V2；现在请用 1.x 界面（p4v.py）。' % (tools, phase))
            page.add_css_class('compact')
            if name == 'ai':
                button = Gtk.Button(label='复制给 AI 的结构摘要…', action_name='win.ai-summary', halign=Gtk.Align.CENTER,
                                    tooltip_text='现在就能用：把当前结构的摘要复制下来，粘贴到任意 AI 聊天里')
                button.add_css_class('pill')
                page.set_child(button)
                self.ai_summary_button = button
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

        self.connect('close-request', self._close_request)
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
        s.add('透视', '结构 · 显示', lambda: self.perspective_switch.set_active(not self.perspective_switch.get_active()), 'perspective')
        s.add('选择原子', '结构 · 选择', lambda: self.selection_entry.grab_focus(), 'select selection 选择')
        s.add('清空选择', '结构 · 选择', self.clear_selection, 'clear selection')
        for mode, label in (('hide', '隐藏选中'), ('show-only', '只显示选中'), ('all', '全部显示')):
            s.add(label, '结构 · 显示', lambda m=mode: self.show_hide(m), 'hide show 隐藏')
        s.add('播放轨迹', '结构 · 帧', self.toggle_play, 'play xdatcar trajectory 轨迹 帧')
        s.add('编辑结构', '结构 · 编辑', lambda: self.show_struct_page('edit'), 'edit build 编辑 原子 表格')
        s.add('撤销', '结构 · 编辑', lambda: self.undo(False), 'undo ctrl+z')
        s.add('重做', '结构 · 编辑', lambda: self.undo(True), 'redo')
        s.add('另存为 POSCAR…', '文件', self.save_as, 'save poscar 保存 ctrl+s')
        s.add('导出轨迹为 XDATCAR…', '文件', self.export_trajectory, 'export xdatcar trajectory 导出 轨迹')
        s.add('导出图片（PNG + 脚本）…', '文件', self.export_image, 'export png image picture render 导出 图片 截图')
        s.add('删除选中原子', '结构 · 编辑', lambda: self.edit_panel.delete_selected(), 'delete 删除')
        s.add('添加原子', '结构 · 编辑', lambda: (self.show_struct_page('edit'), self.edit_panel.element_entry.grab_focus()), 'add atom 添加')
        s.add('晶格参数', '结构 · 编辑', lambda: (self.show_struct_page('edit'), self.edit_panel.crystal.grab_focus()), 'lattice cell 晶格')
        s.add('扩胞', '结构 · 编辑', lambda: (self.show_struct_page('edit'), self.edit_panel.multiply_spins[0].grab_focus()), 'multiply supercell 超胞 扩胞')
        s.add('测量距离 / 角 / 二面角', '结构 · 测量', lambda: self.show_struct_page('measure'), 'measure distance angle dihedral 测量 距离 键长 键角')
        s.add('旋转原子', '结构 · 旋转', lambda: self.show_struct_page('rotate'), 'rotate atoms 旋转')
        s.add('移动 / 复制原子', '结构 · 移动', lambda: self.show_struct_page('move'), 'move copy translate 移动 复制 平移')
        s.add('POSCAR 文本', '结构 · 编辑', lambda: (self.show_struct_page('edit'), self.edit_panel.atom_stack.set_visible_child_name('text')), 'poscar text 文本')
        self.model_panel.register(s)
        self.input_panel.register(s)
        self.analysis_panel.register(s)
        for name, (title, tools, phase) in PLANNED.items():
            for tool in tools.split('、'):
                if tool and '（' not in tool:
                    s.add('%s（%s）' % (tool, phase), title, lambda n=name: self.select_section(n), name)
        s.add('设置', '设置', lambda: self.show_settings('general'), 'settings preferences 主题 强调色 球大小 potcar materials project key')
        s.add('元素颜色与半径', '设置', lambda: self.show_settings('elements'), 'elements color radius 元素 颜色 半径 magmom potcar')
        s.add('重新读取当前文件', '文件', lambda: self.reload_document(), 'reload refresh f5 刷新 重新读')
        s.add('复制给 AI 的结构摘要', '文件', lambda: self.show_ai_summary(), 'ai chat chatgpt claude 摘要 context prompt')
        s.add('帮助与快捷键', '帮助', lambda: self.show_help(), 'help shortcuts keyboard mouse 快捷键 鼠标 命令行 command')
        s.add('资源：数据库、工具、链接', '帮助', lambda: self.show_resources(), 'database tools links 数据库 网站 resources')
        s.add('帮助与社区', '帮助', lambda: self.activate_action('win.community', None), 'qq 微信 公众号 community')
        s.add('使用教程', '帮助', lambda: self.activate_action('win.tutorial', None), 'tutorial')
        s.add('关于 p4vasp', '帮助', lambda: self.activate_action('win.about', None), 'about version')

    # ---- structure panel --------------------------------------------------------
    def _structure_panel(self):
        """结构 · 显示: selection, frames, view, display options, show/hide, information.

        Every control acts on the current tab; switching tabs reads that tab's state back.
        """
        self._syncing = False
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=12, margin_top=12, margin_bottom=12,
                      margin_start=12, margin_end=12)
        title = Gtk.Label(label='结构 · 显示', xalign=0)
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
        heading('选择')
        line = Gtk.Box(spacing=6)
        self.selection_entry = Gtk.Entry(hexpand=True, placeholder_text='all、0-9、Cu（序号从 0 起）')
        self.selection_entry.connect('activate', lambda *_: self.apply_selection_text())
        apply = Gtk.Button(icon_name='object-select-symbolic', tooltip_text='按输入选择（Enter）')
        apply.connect('clicked', lambda *_: self.apply_selection_text())
        clear = Gtk.Button(label='0', tooltip_text='清空选择（视图中按 Esc 也可以）')
        clear.connect('clicked', lambda *_: self.clear_selection())
        for widget in (self.selection_entry, apply, clear):
            line.append(widget)
        box.append(line)
        self.selection_label = Gtk.Label(xalign=0, wrap=True, selectable=True)
        self.selection_label.add_css_class('dim-label')
        box.append(self.selection_label)
        tip = Gtk.Label(label='视图中：Space 选 / 取消光标下的原子，Shift+左键拖框反选框内原子，Esc 清空。', xalign=0, wrap=True)
        tip.add_css_class('dim-label')
        tip.add_css_class('caption')
        box.append(tip)

        # Frames: initial / final / trajectory (1.x Control)
        self.frame_box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        label = Gtk.Label(label='结构帧', xalign=0, margin_top=4)
        label.add_css_class('heading')
        self.frame_box.append(label)
        self.frame_keys = []
        self.frame_choice = Gtk.DropDown.new_from_strings([])
        self.frame_choice.connect('notify::selected', lambda *_: self._frame_chosen())
        self.frame_box.append(self.frame_choice)
        steps = Gtk.Box(spacing=6)
        self.play_button = Gtk.Button(icon_name='media-playback-start-symbolic', tooltip_text='播放 / 暂停')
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
        box.append(self.frame_box)
        self.play_source = None

        # View
        heading('视角')
        views = Gtk.Box(spacing=6, homogeneous=True)
        self.view_buttons = {}
        for name, label in VIEW_BUTTONS:
            button = Gtk.Button(label=label, action_name='win.view', action_target=GLib.Variant('s', name))
            views.append(button)
            self.view_buttons[name] = button
        fit = Gtk.Button(label='适合窗口', action_name='win.fit', tooltip_text='重新居中并适配（1.x 的 Home）')
        views.append(fit)
        box.append(views)
        self.export_image_button = Gtk.Button(label='导出图片（PNG + 重放脚本）…', action_name='win.export-image',
                                              tooltip_text='按当前视角渲染透明背景 PNG，旁边另存结构快照、视角和重放脚本')
        box.append(self.export_image_button)

        # Display options
        heading('显示')
        options = boxed()
        self.cell_switch = Gtk.Switch(active=True, valign=Gtk.Align.CENTER)
        self.cell_switch.connect('notify::active', lambda *_: self._on_view(lambda v: v.set_cell_visible(self.cell_switch.get_active())))
        self.bond_switch = Gtk.Switch(active=True, valign=Gtk.Align.CENTER)
        self.bond_switch.connect('notify::active', lambda *_: self._on_view(lambda v: v.set_bonds_visible(self.bond_switch.get_active())))
        self.perspective_switch = Gtk.Switch(active=False, valign=Gtk.Align.CENTER)
        self.perspective_switch.connect('notify::active', lambda *_: self._on_view(lambda v: v.set_perspective(self.perspective_switch.get_active())))
        row(options, '显示晶胞', self.cell_switch)
        row(options, '显示化学键', self.bond_switch)
        row(options, '透视', self.perspective_switch)
        from p4vasp.resource_data import SPHERE_SIZE_RANGE
        self.sphere_scale = Gtk.Scale.new_with_range(Gtk.Orientation.HORIZONTAL, *SPHERE_SIZE_RANGE, .1)
        self.sphere_scale.set_size_request(130, -1)
        self.sphere_scale.set_value(2.)
        self.sphere_scale.connect('value-changed', lambda *_: self._on_view(lambda v: v.set_sphere_size(self.sphere_scale.get_value())))
        row(options, '球大小', self.sphere_scale)
        repeat = Gtk.Box(spacing=6, homogeneous=True)
        self.repeat_spins = []
        for axis in 'abc':
            spin = Gtk.SpinButton.new_with_range(1, 5, 1)
            spin.set_tooltip_text('沿 %s 方向显示的晶胞个数' % axis)
            spin.connect('value-changed', lambda *_: self._on_view(lambda v: v.set_repeat_counts([int(s.get_value()) for s in self.repeat_spins])))
            repeat.append(spin)
            self.repeat_spins.append(spin)
        label = Gtk.Label(label='晶胞复制 a × b × c（只是显示，不改变结构）', xalign=0, wrap=True)
        label.add_css_class('caption')
        box.append(label)
        box.append(repeat)

        # Show / hide (1.x Show/hide atoms)
        heading('显示 / 隐藏原子')
        hide = Gtk.FlowBox(selection_mode=Gtk.SelectionMode.NONE, max_children_per_line=3, column_spacing=6, row_spacing=6,
                           homogeneous=True)
        self.hide_buttons = {}
        for mode, label, tip in (('show', '显示选中', '把选中的隐藏原子重新显示'),
                                 ('hide', '隐藏选中', '隐藏选中的原子'),
                                 ('show-only', '只显示选中', '隐藏其余原子'),
                                 ('hide-only', '只隐藏选中', '显示其余原子，只隐藏选中的'),
                                 ('all', '全部显示', '显示所有原子')):
            button = Gtk.Button(label=label, tooltip_text=tip)
            button.connect('clicked', lambda b, m=mode: self.show_hide(m))
            hide.append(button)
            self.hide_buttons[mode] = button
        box.append(hide)

        # Information
        heading('结构信息')
        self.info = boxed()
        hint = Gtk.Label(label='鼠标：左键拖动旋转，Ctrl+左键绕视线转，中键平移，右键拖动或滚轮缩放。'
                               '编辑原子、晶格、扩胞和保存在“编辑”页；测量、旋转、移动各有一页。',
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
        self.struct_stack.add_titled(scroller, 'display', '显示')
        self.struct_stack.add_titled(self.edit_panel, 'edit', '编辑')
        self.struct_stack.add_titled(self.measure_page, 'measure', '测量')
        self.struct_stack.add_titled(self.rotate_page, 'rotate', '旋转')
        self.struct_stack.add_titled(self.move_page, 'move', '移动')
        page = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        switcher = Gtk.StackSwitcher(stack=self.struct_stack, margin_top=8, margin_start=12, margin_end=12,
                                     halign=Gtk.Align.CENTER)
        page.append(switcher)
        page.append(self.struct_stack)
        return page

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
        rows = [('文件', document['path'] or '新建结构，还没有保存')] + documents.summary(document['structure'], document['data']) if document else \
            [('未打开结构', '点“打开”或把文件拖进窗口')]
        for label, value in rows:
            row = Adw.ActionRow(title=label, subtitle=value, subtitle_selectable=True)
            row.add_css_class('property')
            self.info.append(row)
        widgets = list(self.view_buttons.values())+list(self.hide_buttons.values())+[self.export_image_button,
            self.cell_switch, self.bond_switch, self.perspective_switch, self.sphere_scale, self.selection_entry]+self.repeat_spins
        for widget in widgets:
            widget.set_sensitive(view is not None)
        self._syncing = True
        try:
            if view is not None:
                self.cell_switch.set_active(view.show_cell)
                self.bond_switch.set_active(view.show_bonds)
                self.perspective_switch.set_active(view.perspective)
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
        finally:
            self._syncing = False
        self.edit_panel.refresh()
        for page in (self.rotate_page, self.move_page):
            page.refresh()
        self.update_selection(view)
        self.input_panel.refresh()
        self.analysis_panel.refresh()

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
            text = '已选 %d 个：%s' % (len(atoms), selection_summary(view.data['symbols'], atoms))
        else:
            text = '未选择原子'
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
            self.toast('选择表达式有误：%s' % error)

    def clear_selection(self):
        view = self.current_view()
        if view is not None:
            view.set_selection([])

    def show_hide(self, mode):
        view = self.current_view()
        if view is not None:
            view.show_hide(mode)
            shown = len(view.positions)-len(view.hidden)
            self.set_status('显示 %d / %d 个原子' % (shown, len(view.positions)))

    # ---- frames ------------------------------------------------------------------------
    def _sync_steps(self, view):
        key, step = getattr(view, 'frame', ('initial', 0)) if view else ('initial', 0)
        count = dict(self.frame_keys).get(key, 1)
        self.step_box.set_visible(key == 'sequence')
        self.step_scale.set_range(0, max(1, count-1))
        self.step_scale.set_value(step)
        self.step_label.set_text('%d / %d' % (step+1, count))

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
            self.toast('读不出这一帧：%s' % error)
            return
        view.frame = (key, step)
        was_editable, view.editable = view.editable, key == 'initial'
        view.show_frame(data)
        if was_editable != view.editable:
            for page in (self.edit_panel, self.rotate_page, self.move_page):
                page.refresh()
        self.measure_page.refresh()
        self._syncing = True
        try:
            self._sync_steps(view)
        finally:
            self._syncing = False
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
            self.toast('没有可重新读取的文件：先打开一个文件')
            return None
        if document['path'] is None:
            self.toast('%s 是新建的结构，没有文件可重新读取' % document['title'])
            return None
        if not document.get('modified'):
            return self._reread(document, view)
        dialog = Adw.AlertDialog(heading='放弃修改并重新读取？',
                                 body='%s 的初始结构改过还没有保存，重新读取会丢掉这些修改。' % document['title'])
        dialog.add_response('cancel', '取消')
        dialog.add_response('reload', '重新读取')
        dialog.set_response_appearance('reload', Adw.ResponseAppearance.DESTRUCTIVE)
        dialog.set_close_response('cancel')
        dialog.connect('response', lambda d, r: self._reread(document, view) if r == 'reload' else None)
        dialog.present(self)
        self.reload_dialog = dialog
        return dialog

    def _reread(self, document, view):
        self.loading += 1
        self.set_status('正在重新读取 %s …' % document['path'])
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
            self.toast('重新读取失败，标签保留原来的内容：%s' % error)
            self.set_status('重新读取 %s 失败' % document['path'])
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
        for child in self.analysis_panel.analysis_pages():
            if child.document is document:
                child.data = None  # stale: reread when shown
                if self.plot_tab(document, child.plot_key) is not None or child.get_mapped():
                    child.load(force=True)
        added = sum(frames.values()) - sum(old_frames.values())
        more = '，多了 %d 帧' % added if added > 0 else ''
        self.set_status('已重新读取 %s（%d 个原子%s）' % (document['path'], len(document['data']['symbols']), more))
        self.toast('已重新读取 %s%s' % (document['title'], more))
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
            if isinstance(child, PlotTab) and child.source is source and child.plot_key == key:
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
        self.set_status('%s：%s' % (title, plot.title))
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
            if document and document['path'] and documents.same_path(document['path'], path):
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
        self.add_document(document)
        self.select_section('struct')
        documents.remember(path)
        self.update_recent()
        self.set_status('已打开 %s（%d 个原子）' % (document['path'], len(document['data']['symbols'])))
        return GLib.SOURCE_REMOVE

    def add_document(self, document):
        """Show a document in a new tab and select it; returns the view."""
        view = StructureView()
        view.document = document
        view.frame = ('initial', 0)
        view.on_selection = self.update_selection
        view.editable = True
        view.on_edit = lambda operation, argument, v=view: self.view_edit(v, operation, argument)
        view.show_structure(document['data'])
        page = self.tabs.append(view)
        page.set_title(('● ' if document.get('modified') else '')+document['title'])
        page.set_tooltip(GLib.markup_escape_text(document['path'] or '新建结构，还没有保存（Ctrl+S 另存为 POSCAR）'))
        self.tabs.set_selected_page(page)
        return view

    def open_structure(self, structure, title, folder=None):
        """建模: show a structure that has no file yet in a new tab, marked unsaved (●)."""
        view = self.add_document(documents.new_document(structure, title, folder))
        view.default_zoom = view.zoom = 1.  # whole cell in view, as the 1.x model previews (files open at 2×)
        view.queue_draw()
        self.set_status('已在新标签打开 %s（%d 个原子，未保存）。用“另存为 POSCAR…”（Ctrl+S）保存，'
                        '在“结构”组里查看、编辑、测量或导出图片。' % (title, len(structure)))
        return view

    def open_trajectory(self, structures, title, label, folder=None, end_labels=('初始结构', '最终结构')):
        """建模 · NEB: unsaved tab whose frames play on the 显示 page like a trajectory; shows the sequence."""
        view = self.add_document(documents.new_trajectory(structures, title, label, folder, end_labels))
        view.default_zoom = view.zoom = 1.
        self.refresh_panel()
        self.show_frame('sequence', 0)
        self.set_status('已在新标签打开 %s（%d 帧，未保存）。在“结构 · 显示”的“结构帧”里逐帧查看或播放。' % (title, len(structures)))
        return view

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
        # The welcome tab stays (it is the start page); a changed structure asks first.
        document = getattr(page.get_child(), 'document', None)
        if page is self.welcome_page or not (document and document.get('modified')):
            view.close_page_finish(page, page is not self.welcome_page)
            return Gdk.EVENT_STOP
        body = '%s 是新建的结构，还没有保存。' if document['path'] is None else '%s 的初始结构改过，还没有保存。'
        dialog = Adw.AlertDialog(heading='关闭前保存修改？', body=body % document['title'])
        dialog.add_response('cancel', '取消')
        dialog.add_response('discard', '不保存')
        dialog.add_response('save', '另存为…')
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
        dialog = Adw.AlertDialog(heading='退出前放弃修改？',
                                 body='这些标签的结构改过还没有保存：\n%s' % '\n'.join(titles))
        dialog.add_response('cancel', '取消')
        dialog.add_response('discard', '不保存，退出')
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
            self.toast('只能编辑初始结构：在“结构帧”里选回初始结构')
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
                raise ValueError('不能删掉全部原子')
        except Exception as error:
            structure.setStructure(before[0])
            reason = (str(error).strip().splitlines() or [type(error).__name__])[0]
            self.toast('%s没有完成：%s' % (label, reason))
            return False
        history.record(before)
        if not history.undo or history.undo[-1] is not before:
            return True  # nothing changed
        if clear_selection:
            view.selected.setSelection([])
            view.marked_images = {}
        self.structure_changed(view, '已%s' % label)
        return True

    def view_edit(self, view, operation, argument):
        """Delete / arrows / Shift+arrows / Ctrl+drag in the view (1.x Show)."""
        from p4vasp import atom_movement
        atoms = view.selected_atoms()
        if not atoms:
            self.set_status('先选择原子：Space 选光标下的原子，Shift+拖框')
            return
        change, label = {
            'delete': (lambda s: atom_movement.delete_selected(s, atoms, len(s)), '删除 %d 个原子' % len(atoms)),
            'move': (lambda s: atom_movement.move_selected(s, atoms, argument), '移动选中原子'),
            'translate': (lambda s: atom_movement.translate_selected(s, atoms, argument), '平移选中原子'),
            'rotate': (lambda s: atom_movement.rotate_selected(s, atoms, argument), '旋转选中原子'),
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
        self.set_status('%s。用“另存为 POSCAR…”（Ctrl+S）保存。' % message)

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
            self.toast('只能编辑初始结构：在“结构帧”里选回初始结构')
        elif history is not None and history.restore(redo=redo):
            self.structure_changed(view, '已重做' if redo else '已撤销')
        else:
            self.set_status('没有可重做的编辑' if redo else '没有可撤销的编辑')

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
            self._save_dialog('另存为 POSCAR', 'POSCAR', self.save_to)

    def save_to(self, path):
        """Write the structure shown in the current tab as POSCAR (VASP 5 format)."""
        view = self.current_view()
        if view is None:
            return False
        try:
            structure_ops.save_poscar(self.frame_structure(view), path)
        except Exception as error:
            self.toast('保存失败：%s' % error)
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
        self.toast('已保存 %s' % path)
        return True

    def export_image(self):
        """导出图片: studio PNG of the current view plus the replay bundle (1.x Export PNG+Script)."""
        from p4vasp.gtk4.export_dialog import ExportDialog
        view = self.current_view()
        if view is None:
            self.toast('先打开一个结构')
            return None
        self.export_dialog = ExportDialog(self, view)
        self.export_dialog.present(self)
        return self.export_dialog

    def sequence_count(self, document):
        return dict((key, count) for key, _, count in document['frames']).get('sequence', 0)

    def export_trajectory(self):
        document = self.current_document()
        if document is None or not self.sequence_count(document):
            self.toast('这个文件没有轨迹（离子步或 XDATCAR）可导出')
            return
        self._save_dialog('导出轨迹为 XDATCAR', 'XDATCAR_p4vasp', self.export_to)

    def export_to(self, path):
        document = self.current_document()
        count = self.sequence_count(document) if document else 0
        if not count:
            return False
        folder = self._folder(document)
        sources = [document['path'] or '']+[os.path.join(folder, name) for name in ('XDATCAR', 'vasprun.xml', 'OUTCAR')]
        if any(documents.same_path(path, source) for source in sources if os.path.exists(source)):
            self.toast('不能覆盖正在读取的计算文件；请换个文件名')
            return False
        try:
            sequence = document['system'].STRUCTURE_SEQUENCE_L
            written = structure_ops.write_xdatcar((sequence[i] for i in range(count)), path)
        except Exception as error:
            self.toast('导出失败：%s' % error)
            return False
        self.toast('已导出 %d 帧到 %s' % (written, path))
        return True

    def close_tab(self):
        page = self.tabs.get_selected_page()
        if page is not None and page is not self.welcome_page:
            self.tabs.close_page(page)
