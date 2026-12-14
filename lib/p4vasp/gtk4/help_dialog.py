"""V2 帮助与快捷键 (F1) and 资源 (databases, tools, links) windows.

帮助 replaces the 1.x sidebar Help (gtk3/help_page.py), rewritten for the V2
mouse, keyboard and panels; the command-line tools are the same as in 1.x.
资源 replaces the 1.x Database menu (ResourceHubApplet): the database list is
data/resources/websites.json, the tool and link cards the 1.x USEFUL_TOOLS /
USEFUL_LINKS. A card opens the page in the browser and copies its URL.
"""
from p4vasp.gtk4 import Adw, Gdk, GLib, Gtk

# (title, kind, rows): 'keys' = [(keys, action)], 'commands' = [(command, what it does)], 'text' = [paragraph]
SECTIONS = [
    ('开始', 'text', [
        '打开：左上角“打开”（Ctrl+O）、把文件或文件夹拖进窗口，或在终端运行 p4v.py --v2 文件或文件夹。'
        '每个文件一个标签；左边的分组（结构、建模、输入文件、分析）都作用于当前标签。',
        '找功能：顶部搜索框（Ctrl+K）输入名称或英文关键词。设置（主菜单 › 设置…，Ctrl+,）：主题、强调色、'
        '默认球大小、POTCAR 库、Materials Project key、元素颜色与半径。'
        '主菜单 › 复制给 AI 的结构摘要…：把当前结构的组成和晶胞（可加 POSCAR、INCAR）复制下来，粘贴到任意 AI 聊天。',
    ]),
    ('全局快捷键', 'keys', [
        ('Ctrl+O', '打开文件'),
        ('Ctrl+S', '当前帧另存为 POSCAR'),
        ('F5', '重新读取当前文件（计算还在跑时看新的离子步；有未保存的编辑时先问）'),
        ('Ctrl+W', '关闭当前标签（有未保存的编辑时先问）'),
        ('Ctrl+Z / Ctrl+Shift+Z', '撤销 / 重做结构编辑（最多 5 步）'),
        ('Ctrl+K', '搜索功能'),
        ('Ctrl+,', '设置'),
        ('F1', '帮助与快捷键（本窗口）'),
        ('Ctrl+Q', '退出'),
    ]),
    ('结构视图里的鼠标', 'keys', [
        ('左键拖动', '旋转'),
        ('Ctrl + 左键拖动', '有选中原子且显示的是初始结构时移动选中原子；否则绕视线旋转'),
        ('中键拖动', '平移'),
        ('右键拖动 / 滚轮', '缩放'),
        ('Shift + 左键拖框', '选中或取消框内的原子'),
        ('把文件或文件夹拖进窗口', '打开（POSCAR、CONTCAR、vasprun.xml、OUTCAR、XDATCAR、LOCPOT……）'),
    ]),
    ('结构视图里的键盘', 'keys', [
        ('空格', '选中或取消鼠标下的原子'),
        ('Esc', '清空选择；取消拖框或拖动'),
        ('Delete', '删除选中原子（显示初始结构时）'),
        ('← → ↑ ↓', '在屏幕平面里移动选中原子'),
        ('Shift + ← → ↑ ↓', '选中原子绕质心旋转'),
        ('原子上的 ×', '该原子至少有一个方向固定（选择性动力学 F）'),
    ]),
    ('图（收敛、DOS、能带……）', 'keys', [
        ('滚轮', '缩放；Shift 只缩横轴，Ctrl 只缩纵轴'),
        ('拖动', '平移'),
        ('双击 / “适合全部”按钮', '回到全部范围'),
        ('鼠标停在图上', '显示坐标；二维图（STM）显示该点的值'),
        ('导出图片… / 导出 CSV…', 'PNG（2 倍像素）、SVG、PDF 按当前范围；CSV 是全部数据'),
    ]),
    ('在终端打开文件', 'commands', [
        ('p4v.py --v2', '打开 V2 主窗口'),
        ('p4v.py --v2 POSCAR', '打开结构（也可以 CONTCAR、*.vasp）'),
        ('p4v.py --v2 vasprun.xml', '打开计算：结构、能量、DOS、能带……'),
        ('p4v.py --v2 .', '打开当前文件夹（按 1.x 规则找 vasprun.xml、OUTCAR、POSCAR……）'),
        ('p4v.py --v2 --check', '只检查 GTK4 / libadwaita 能否打开窗口，然后退出'),
        ('p4v --version', '显示 p4vasp 版本'),
    ]),
    ('命令行工具（不开窗口，同 1.x）', 'commands', [
        ('p4v tools', '列出全部工具；每个工具加 --help 看用法'),
        ('p4v energy', '本文件夹下每个计算的能量 / 力表（--csv e.csv）'),
        ('p4v structure .', '最后一个离子步存为 POSCAR_final（--step initial、--step 10、--xyz）'),
        ('p4v minforce .', '最大力最小的离子步存为 POSCAR_minforce'),
        ('p4v extract .', '从 vasprun.xml 重建 POSCAR、INCAR 和 KPOINTS'),
        ('p4v supercell CONTCAR 2 2 1', '扩胞，保持元素块与 F 标记'),
        ('p4v unselect CONTCAR', '去掉选择性动力学'),
        ('p4v sortz CONTCAR', '每种元素内按 z 排序'),
        ('p4v pp Cu O H', '写 POTCAR（不写元素名时按 POSCAR 和保存的默认）'),
        ('p4v DOSCAR 1-4 d both -6 0 out.csv', '不开窗口的 d 带分析（p4v --dos-analysis --help）'),
        ('p4v bulk Cu fcc cubic --a 3.615 -o POSCAR', '建体相（p4v bulk --help）'),
        ('p4v relax POSCAR', '用机器学习力场预优化（MACE；--model、--task）'),
        ('p4v POSCAR -o top.png --view top', '不开窗口保存结构图片'),
        ('p4v energy . --json', '任何工具加 --json 都输出一个 JSON 对象，给脚本和 AI 用'),
        ('p4v.exe energy', 'Windows exe：命令是 p4v.exe（p4vasp 文件夹在 PATH 上时 cmd 里可直接用 p4v）'),
    ]),
    ('p4vasp 文件夹里的脚本', 'commands', [
        ('bin/p4v.sh', 'macOS 和 Linux 上 p4v 命令的启动脚本'),
        ('bin/p4v-windows.cmd', 'Windows 上的启动脚本'),
        ('bin/vasp_tools.py', 'p4v 工具命令（energy、structure……），用科学计算 Python 运行'),
        ('bin/mlip_relax.py', 'p4v relax 命令，用力场环境运行'),
        ('install/install.sh', '安装或更新 p4vasp（见 install/install.md）'),
    ]),
    ('更多', 'text', [
        'doc/usage_commands.md：全部命令与例子。doc/interface-guide-zh.md：1.x 界面指南。'
        '主菜单 › 关于 p4vasp：版本、作者与致谢。网站 https://p4vasp.github.io，源码 https://github.com/p4vasp/p4vasp',
    ]),
]

# Same cards as the 1.x Database menu (applet/ResourceHubApplet.py USEFUL_TOOLS / USEFUL_LINKS;
# testV2Help checks they stay equal). The database list is the shared websites.json.
USEFUL_TOOLS = [
    ('ASE', 'https://docs.ase-lib.org/'),
    ('Pymatgen', 'https://pymatgen.org/'),
    ('phonopy', 'https://phonopy.github.io/phonopy/'),
    ('Cantera', 'https://cantera.org/'),
]
USEFUL_LINKS = [
    ('VASPwiki', 'https://vasp.at/wiki/Main_page'),
    ('大师兄网站', 'https://www.bigbrosci.com/zh-cn/latest/'),
]


def markup(text):
    return GLib.markup_escape_text(text)


def copy_text(widget, text):
    widget.get_clipboard().set(text)


def open_uri(window, url):
    """Open a web page in the default browser (tests replace this)."""
    Gtk.UriLauncher.new(url).launch(window, None, None, None)


class HelpDialog(Adw.Dialog):
    """帮助与快捷键: V2 mouse and keyboard, plots, command line; commands have a copy button."""

    def __init__(self):
        super().__init__(title='帮助与快捷键', content_width=820, content_height=680)
        page = Adw.PreferencesPage()
        self.copy_buttons = {}
        self.toasts = Adw.ToastOverlay(child=page)
        for heading, kind, rows in SECTIONS:
            group = Adw.PreferencesGroup(title=heading)
            if kind == 'text':
                for paragraph in rows:
                    label = Gtk.Label(label=paragraph, xalign=0, wrap=True, margin_bottom=6)  # selectable would grab focus and select all
                    group.add(label)
            for left, right in (rows if kind != 'text' else ()):
                if kind == 'commands':
                    row = Adw.ActionRow(title='<tt>%s</tt>' % markup(left), subtitle=markup(right))
                    button = Gtk.Button(icon_name='edit-copy-symbolic', tooltip_text='复制这条命令', valign=Gtk.Align.CENTER)
                    button.add_css_class('flat')
                    button.connect('clicked', lambda b, t=left: self.copy(t))
                    row.add_suffix(button)
                    self.copy_buttons[left] = button
                else:
                    row = Adw.ActionRow(title=markup(right))
                    key = Gtk.Label(label=left, valign=Gtk.Align.CENTER, selectable=True)
                    key.add_css_class('dim-label')
                    row.add_prefix(key)
                    key.set_size_request(210, -1)
                    key.set_xalign(0)
                group.add(row)
            page.add(group)
        view = Adw.ToolbarView(content=self.toasts)
        view.add_top_bar(Adw.HeaderBar())
        self.set_child(view)

    def copy(self, text):
        copy_text(self, text)
        self.toasts.add_toast(Adw.Toast(title='已复制：%s' % text, timeout=2))


class ResourcesDialog(Adw.Dialog):
    """资源: 数据库 (editable list), 工具 and 链接 cards; a click opens the page and copies its URL."""

    def __init__(self, window, store=None):
        super().__init__(title='资源', content_width=860, content_height=600)
        from p4vasp.resource_data import ResourceStore
        self.window = window
        self.store = store or ResourceStore()
        self.editor = None
        self.stack = Adw.ViewStack(vexpand=True)
        self.cards = {}  # (page, name) → card button
        self.database_flow = self.flow()
        databases = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8)
        databases.append(self.scrolled(self.database_flow))
        edit = Gtk.Button(label='编辑列表…', halign=Gtk.Align.START, margin_start=12, margin_bottom=6,
                          tooltip_text='改 data/resources/websites.json（保存前检查格式并留备份）')
        edit.connect('clicked', lambda *_: self.edit_list())
        self.edit_button = edit
        databases.append(edit)
        self.stack.add_titled_with_icon(databases, 'databases', '数据库', 'network-server-symbolic')
        tools = self.flow()
        self.fill(tools, [(name, '', url) for name, url in USEFUL_TOOLS], 'tools')
        self.stack.add_titled_with_icon(self.scrolled(tools), 'tools', '工具', 'applications-engineering-symbolic')
        links = self.flow()
        self.fill(links, [(name, '', url) for name, url in USEFUL_LINKS], 'links')
        self.stack.add_titled_with_icon(self.scrolled(links), 'links', '链接', 'web-browser-symbolic')

        self.url = Gtk.Entry(editable=False, hexpand=True, placeholder_text='点卡片：用浏览器打开并复制网址')
        copy = Gtk.Button(icon_name='edit-copy-symbolic', tooltip_text='复制网址')
        copy.connect('clicked', lambda *_: self.url.get_text() and self.copy_url(self.url.get_text()))
        bar = Gtk.Box(spacing=6, margin_start=12, margin_end=12, margin_top=6, margin_bottom=10)
        bar.append(self.url)
        bar.append(copy)
        self.status = Gtk.Label(xalign=0, margin_start=12, margin_end=12, wrap=True)
        self.status.add_css_class('dim-label')
        body = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
        body.append(self.stack)
        body.append(bar)
        body.append(self.status)
        header = Adw.HeaderBar(title_widget=Adw.ViewSwitcher(stack=self.stack, policy=Adw.ViewSwitcherPolicy.WIDE))
        self.toasts = Adw.ToastOverlay(child=body)
        view = Adw.ToolbarView(content=self.toasts)
        view.add_top_bar(header)
        self.set_child(view)
        self.refresh()

    @staticmethod
    def flow():
        return Gtk.FlowBox(selection_mode=Gtk.SelectionMode.NONE, homogeneous=True, min_children_per_line=2,
                           max_children_per_line=4, column_spacing=8, row_spacing=8, valign=Gtk.Align.START,
                           margin_top=12, margin_bottom=12, margin_start=12, margin_end=12)

    @staticmethod
    def scrolled(child):
        return Gtk.ScrolledWindow(child=child, vexpand=True, hscrollbar_policy=Gtk.PolicyType.NEVER)

    def fill(self, flow, sites, page):
        flow.remove_all()
        for name, description, url in sites:
            box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=2, margin_top=8, margin_bottom=8)
            title = Gtk.Label(label=name, wrap=True, max_width_chars=22, justify=Gtk.Justification.CENTER)
            title.add_css_class('heading')
            box.append(title)
            if description:
                text = Gtk.Label(label=description, wrap=True, max_width_chars=26, justify=Gtk.Justification.CENTER)
                text.add_css_class('caption')
                text.add_css_class('dim-label')
                box.append(text)
            button = Gtk.Button(child=box, tooltip_text=url)
            button.add_css_class('card')
            button.connect('clicked', lambda b, n=name, u=url: self.open(n, u))
            self.cards[page, name] = button  # ASE and Pymatgen are both a database and a tool
            flow.append(button)

    def refresh(self):
        """Reread the database list (websites.json)."""
        from p4vasp.resource_data import validate
        for key in [key for key in self.cards if key[0] == 'databases']:
            del self.cards[key]
        try:
            sites = validate('websites', self.store.read('websites')[0])
        except Exception as error:
            self.database_flow.remove_all()
            self.database_flow.append(Gtk.Label(label='读不了数据库列表：%s' % error, wrap=True))
            return False
        self.fill(self.database_flow, [(s['name'], s.get('description', ''), s['url']) for s in sites], 'databases')
        self.status.set_text('%d 个数据库。' % len(sites))
        return True

    def open(self, name, url):
        self.url.set_text(url)
        self.copy_url(url, quiet=True)
        try:
            open_uri(self.window, url)
            self.status.set_text('%s：已用浏览器打开，网址已复制。' % name)
        except Exception as error:
            self.status.set_text('%s：打不开浏览器（%s），网址已复制。' % (name, error))

    def copy_url(self, url, quiet=False):
        copy_text(self, url)
        if not quiet:
            self.toasts.add_toast(Adw.Toast(title='网址已复制', timeout=2))

    def edit_list(self):
        if self.editor is not None:
            self.editor.present(self.window)
            return self.editor
        try:
            self.editor = ListEditor(self.store, 'websites', '编辑数据库列表', self.list_saved)
        except Exception as error:
            self.toasts.add_toast(Adw.Toast(title='打不开：%s' % error))
            return None
        self.editor.connect('closed', lambda d: setattr(self, 'editor', None) if self.editor is d else None)
        self.editor.present(self.window)
        return self.editor

    def list_saved(self, key):
        self.refresh()


class ListEditor(Adw.Dialog):
    """Text editor for one bundled resource file: checked before saving, with a backup (1.x ResourceEditor)."""

    def __init__(self, store, key, title, on_saved=None):
        super().__init__(title=title, content_width=720, content_height=520)
        self.store, self.key, self.on_saved = store, key, on_saved
        self.text = Gtk.TextView(monospace=True, top_margin=6, bottom_margin=6, left_margin=8, right_margin=8)
        self.buffer = self.text.get_buffer()
        self.buffer.connect('changed', lambda *_: self.set_modified(True))
        self.path = Gtk.Label(label=str(store.path(key)), xalign=0, selectable=True, wrap=True)
        self.path.add_css_class('caption')
        self.status = Gtk.Label(xalign=0, wrap=True, selectable=True,
                                label='改的是 p4vasp 自带的文件：保存前检查格式并在 ~/.p4vasp/backups 留备份；'
                                      '更新 p4vasp（git pull）时若这个文件也有改动会冲突。')
        self.status.add_css_class('dim-label')
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin_start=12, margin_end=12,
                      margin_top=6, margin_bottom=12)
        box.append(self.path)
        box.append(self.status)
        box.append(Gtk.ScrolledWindow(child=self.text, vexpand=True))
        header = Adw.HeaderBar(show_end_title_buttons=False, show_start_title_buttons=False)
        cancel = Gtk.Button(label='关闭')
        cancel.connect('clicked', lambda *_: self.request_close())
        reload = Gtk.Button(icon_name='view-refresh-symbolic', tooltip_text='重新读取（放弃未保存的修改）')
        reload.connect('clicked', lambda *_: self.reload())
        self.save_button = Gtk.Button(label='保存')
        self.save_button.add_css_class('suggested-action')
        self.save_button.connect('clicked', lambda *_: self.save())
        header.pack_start(cancel)
        header.pack_end(self.save_button)
        header.pack_end(reload)
        view = Adw.ToolbarView(content=box)
        view.add_top_bar(header)
        self.set_child(view)
        self.set_can_close(False)
        self.connect('close-attempt', lambda *_: self.request_close())
        self.reload()

    def set_modified(self, value):
        self.modified = value
        self.set_title(('● ' if value else '')+self.get_title().lstrip('● '))

    def contents(self):
        return self.buffer.get_text(self.buffer.get_start_iter(), self.buffer.get_end_iter(), True)

    def reload(self):
        text, self.expected = self.store.read(self.key)
        self.buffer.set_text(text)
        self.set_modified(False)

    def save(self):
        try:
            self.expected, backup = self.store.save(self.key, self.contents(), self.expected)
        except Exception as error:
            self.status.set_text('没有保存：%s' % error)
            self.status.remove_css_class('dim-label')
            self.status.add_css_class('error')
            return False
        self.set_modified(False)
        self.status.remove_css_class('error')
        self.status.set_text('已保存。备份：%s' % backup)
        if self.on_saved:
            self.on_saved(self.key)
        return True

    def request_close(self):
        """Ask before throwing away unsaved edits."""
        if not self.modified:
            self.force_close()
            return
        dialog = Adw.AlertDialog(heading='放弃未保存的修改？', body='列表改过但还没保存。')
        dialog.add_response('cancel', '继续编辑')
        dialog.add_response('discard', '放弃')
        dialog.set_response_appearance('discard', Adw.ResponseAppearance.DESTRUCTIVE)
        dialog.connect('response', lambda d, r: self.force_close() if r == 'discard' else None)
        dialog.present(self)
        self.alert = dialog
