# V2：GTK4 迁移清单

2026-12-13 用户确认：V2（将来 2.0.0）全部迁移到 GTK4，在分支 `gtk4` 上开发；1.x 在 `p4vasp-py3` 上只修 bug（规则见 `AGENTS.md`）。本文是迁移计划和逐项清单，每完成一项就在这里打勾，并在 `agent/update_history/` 的更新记录里写验证证据。

已定的设计决定（用户 2026-12-13）：

- 界面用 **libadwaita**（`Adw.Application`、`Adw.ApplicationWindow`、`Adw.HeaderBar`、`Adw.TabView`、`Adw.NavigationSplitView`），布局以界面草图为准（https://claude.ai/artifact/4YcURvGjthFH6PWEy6McB3，用户 12-13 确认）。
- 3D 结构窗口用 **Gtk.GLArea** 做主视图，**Cairo 视图**做后备；最终去掉 FLTK。
- 主窗口加入 **AI 助手**（云端 Claude 和本地 Ollama），接口已写好：`lib/p4vasp/ai/`，说明见 `doc/ai-assistant-zh.md`。
- 本项目与 qrob_v3 无关。

## 1. 现状普查（2026-12-13，`gtk4` 分支 662bacb，助手只读检查）

数字是在 `lib/` 和 `p4v.py` 的 Python 文件里用 `rg` 统计的，只用来估计工作量，不是精确清单。

| 项目 | 数量 |
|---|---|
| Python 总行数（`lib/`） | 约 61,000 |
| `lib/p4vasp/gtk3/` | 41 个模块，约 8,300 行 |
| `lib/p4vasp/applet/` | 45 个文件，约 12,300 行 |
| Glade 2 布局 `data/glade2/*.glade` | 46 个，经 `gtk3/glade.py`（自写的 libglade 兼容加载器，554 行）载入 |
| GUI 测试（文件名含 Gtk） | 41 个（`test/` 共 126 个文件） |

GTK3 → GTK4 不兼容的写法：

| GTK3 写法 | GTK4 替代 | 文件数 / 处数 |
|---|---|---|
| `pack_start` / `pack_end` | `Gtk.Box.append` / `prepend`，用 `hexpand`/`vexpand` 代替 expand/fill | 46 / 319 |
| `container.add(...)` | `set_child` / `append` / 各容器自己的方法 | 57 / 289 |
| `show_all()` | 删掉（GTK4 控件默认可见） | 39 / 83 |
| `set_border_width` | `set_margin_*` 或 CSS | 26 / 43 |
| Glade 2 + 自写加载器 | 在 Python 中直接建控件（与 `gtk3/` 新模块的写法一致） | 40 / 122 |
| `dialog.run()`（阻塞） | 异步：`Adw.AlertDialog` / `Gtk.FileDialog` + 回调 | 18 / 37 |
| `Gtk.Dialog` / `MessageDialog` | `Adw.AlertDialog`、`Adw.Dialog` | 12 / 23 |
| `Gtk.FileChooser*` | `Gtk.FileDialog`（GTK ≥ 4.10） | 4 / 8 |
| `Gtk.TreeView` / `ListStore` / `TreeStore` | `Gtk.ColumnView` / `Gtk.ListView` + `Gio.ListStore`（TreeView 自 4.10 起弃用，但还能用） | 10 / 36 |
| `Gtk.ComboBox*` | `Gtk.DropDown` | 11 / 20 |
| `Gtk.Menu*` / `MenuBar` | `Gio.Menu` + `Gtk.PopoverMenu` + `Gio.SimpleAction` | 3 / 12 |
| `Gtk.Toolbar` / `ToolButton` | 普通 `Gtk.Box` + `Gtk.Button`（工具栏类已删除） | 5 / 23 |
| `connect('draw', ...)` | `Gtk.DrawingArea.set_draw_func` | 4 / 4 |
| `button-press-event` 等事件信号 | `Gtk.GestureClick`、`GestureDrag`、`EventControllerMotion`、`EventControllerKey`、`EventControllerScroll` | 7 / 12 |
| `Gtk.Clipboard` | `Gdk.Display.get_clipboard()`（异步读取） | 8 / 8 |
| `get_window()`、`Gdk.pixbuf_get_from_window` | `Gtk.WidgetPaintable` / `Gtk.Snapshot` 渲染成图片；测试截图改用 `Gsk` 渲染 | 8 / 15、2 / 2 |
| `Gtk.main()` / `main_quit` | `Adw.Application.run()`、`app.quit()` | 2 / 3 |
| `Gtk.HBox` / `VBox` / `Table` / `Alignment` | `Gtk.Box` / `Gtk.Grid` / 对齐属性 | 1 / 5 |
| `gi.require_version('Gtk', '3.0')` | `'4.0'`，加 `'Adw', '1'` | 7 / 13 |

不用改的部分：科学计算和文件读写（`Structure`、`ODPdom`、`SystemPM`、`dos_analysis`、`mp_import`、AI 接口等）不依赖 GTK，两边共用。Cairo 绘图代码（`gtk3/mode_view.py`、`structure_view.py`、`GraphCanvas`、`piddleGTK3`、`welcome.py`）大多可以原样搬进 `set_draw_func`，只改取得 Cairo context 的那一层。

## 2. 总体做法

1. **新代码放新包**：`lib/p4vasp/gtk4/`（界面模块）。GTK3 和 GTK4 不能在同一个进程里加载，所以 GTK4 代码不得 import `p4vasp.gtk3`、`p4vasp.applet` 或任何 `gi.require_version('Gtk', '3.0')` 的模块。需要共用的非 GTK 逻辑先从 `gtk3/` 拆到不依赖 GTK 的模块里（例如 `community.py` 的二维码数据、`welcome.py` 的名言、`help_page.py` 的条目表）。
2. **两套界面并存到功能对齐为止**：`gtk4` 分支上 `p4v.py` 默认仍启动 GTK3 界面；`p4v.py --v2` 启动新界面（在加载任何 GTK3 模块之前分流）。不新增顶层脚本（`AGENTS.md`）。全部功能搬完、用户确认后，再把默认改成 V2，删除 `gtk3/`、`applet/`、`data/glade2/` 和 FLTK。
3. **不再用 Glade**：新界面在 Python 中直接建控件。旧 `.glade` 只作为布局参考，每搬一个面板就核对它原来有哪些控件和初始状态。
4. **一个面板一个提交**：每搬完一个面板，加对应的 GTK4 测试，在本文打勾，更新记录写清楚在哪台设备、用什么显示后端验证。
5. **旧功能不默认全搬**（用户 2026-12-13 同意）：阶段 2 每搬一组之前，先列出这组的旧面板，由用户逐个决定“搬 / 合并 / 不要”。可能已无人使用的候选：旧 SQL 数据库导入（`DBApplet`、`SQLSystemPM`）、子 Z 矩阵编辑（`EditSubZMatApplet`）、提交（`CommitApplet`）。决定写进本文第 4 节对应条目。
6. **测试不打扰桌面**：GTK4 可用 Broadway（`gtk4-broadwayd :7`，`GDK_BACKEND=broadway BROADWAY_DISPLAY=:7`）或 Xvfb；GLArea 在 Xvfb + Mesa llvmpipe 下可以渲染。macOS 上没有无头后端时，先征得用户同意或给命令让用户在方便时运行。

## 2.1 替换什么、保留什么

替换的是界面层，V1 的计算和功能保留，两个版本共用。

- **替换 / 最终删除**：`lib/p4vasp/gtk3/`、`lib/p4vasp/applet/`、`data/glade2/` 与 `gtk3/glade.py`；兼容壳 `lib/gtk/`、`lib/pygtk.py`、`lib/gobject.py`、`lib/pango.py`；`piddle/piddleGTK3/`、`GraphCanvas_gtk1.py`、`AppletTree_old.py`；C++ 中的 FLTK 窗口部分（`VisFLWindow`、`VisWindow` 等）和 GLUT K 点程序；V2 定型后的 `deprecated/`。
- **保留共用**：VASP 文件与结构读写（`Structure`、`ODPdom`、`SystemPM`、`cmatrix`、`_cp4vasp` 中与 FLTK 无关的部分），DOS / d-band / 振动 / 热化学 / 建模逻辑，Materials Project 导入，model worker，命令行 `p4v`（`p4v.exe`），`render_recipe`，元素数据、名言、二维码图片，AI 接口 `lib/p4vasp/ai/`。

## 3. 依赖

| 平台 | GTK4 / libadwaita | 备注 |
|---|---|---|
| Linux（Ubuntu 24.04） | `gir1.2-gtk-4.0`（4.14）、`gir1.2-adw-1`（1.5） | 云端容器 apt 可装，尚未安装验证 |
| macOS（Homebrew） | `gtk4`、`libadwaita`、`pygobject3` | 未核验 |
| Windows（MSYS2 UCRT64） | `mingw-w64-ucrt-x86_64-gtk4`、`-libadwaita`、`-python-gobject` | 未核验；PyInstaller spec 要加 GTK4/Adw typelib |

最低版本暂定 GTK 4.14、libadwaita 1.5（用到 `Gtk.FileDialog`、`Adw.AlertDialog`、`Adw.NavigationSplitView`）。确定后写入 `doc/dependencies/catalog.json` 和 `doc/dependencies/README.md`，按 `AGENTS.md` 的依赖规则运行 `test/testDependencySnapshot.py`。GLArea 的 OpenGL 调用方式见第 4 节阶段 3，选定后再加依赖。

## 4. 分阶段清单

### 阶段 0：环境与骨架

- [x] 在云端 Linux 安装 GTK4 + libadwaita，确认 `gi.require_version('Gtk','4.0')`、`('Adw','1')` 可用，记录版本（GTK 4.14.5、libadwaita 1.5.0，PyGObject 3.48.2，Python 3.12）。
- [x] 依赖目录加 GTK4 / libadwaita 条目（`native` 中 `gtk4-libadwaita`，仅 V2）。
- [x] 建 `lib/p4vasp/gtk4/__init__.py`（统一 `require_version`、最低版本检查）和 `lib/p4vasp/gtk4/app.py`（`Adw.Application`，应用 ID `io.github.p4vasp.P4vasp`，暂用 NON_UNIQUE，测试不需要 D-Bus）。
- [x] `p4v.py --v2` 启动空主窗口；`p4v.py --v2 --check` 打开窗口、报告版本后退出（可在其他电脑上自检）；GTK3 默认启动不受影响。
- [x] GTK4 测试辅助：`test/gtk4_harness.py`（无 GTK4 时 SKIP、事件泵、不阻塞地启动应用、用 `Gtk.WidgetPaintable` 截图）。
- [x] 测试：`test/testV2Shell.py`（窗口、标题、主菜单、Ctrl+Q/Ctrl+W、退出关闭窗口、`--v2 --check` 子进程不加载 GTK3）。
- [ ] 用户在 Mac（Homebrew）和 Windows（MSYS2）上运行 `p4v.py --v2 --check`，确认 GTK4 能装能开。Windows 已通过（用户 2026-12-13：GTK 4.24.1、libadwaita 1.10.0，OK）；Mac 待运行。

### 阶段 1：主窗口、菜单、打开文件、显示结构

- [x] 主窗口框架按草图：`Adw.HeaderBar`（打开＋最近打开、Ctrl+K 搜索框、主菜单）、文档标签 `Adw.TabView`（欢迎页固定为图标标签，不能关）、左侧五组导航（结构 / 建模 / 输入文件 / 分析 / AI 助手）、中间视图、右侧面板、底部状态行、出错用 Toast。未搬的组显示“阶段 N 搬入，现在请用 1.x”。
- [x] 主菜单（`Gio.Menu`）：打开、关闭标签、帮助与社区、使用教程、关于、退出；快捷键 Ctrl+O / Ctrl+W（关标签）/ Ctrl+K / Ctrl+Q。“设置”放到阶段 2（随 `general_settings` 一起搬）；外观（浅色 / 深色 / 跟随系统）已按 1.x 设置应用到 `Adw.StyleManager`。
- [x] 打开文件：`Gtk.FileDialog`（多选）、拖放（`Gtk.DropTarget` + `Gdk.FileList`）、最近打开（`~/.p4vasp/v2_recent.json`，最多 8 个）；读取在后台线程，用与 1.x 相同的 `getSystem` 与文件夹规则（`dropped_paths.resolve`），显示初始结构（同 1.x 启动预览）。`p4v.py --v2 文件或文件夹…` 启动时打开。已打开的文件再打开只切换标签。
- [x] 欢迎页：名言、三个二维码（QQ群、公众号、大师兄科研群），点击放大，QQ 群可复制群号；画法与 1.x 共用（`p4vasp/welcome_art.py`）。
- [x] 结构显示（Cairo 后备视图）：1.x 绘图拆到 `p4vasp/mode_render.py`（`ModeRenderer`，1.x `gtk3/mode_view.py` 继承它），V2 `gtk4/structure_view.py` 用 `set_draw_func` + `GestureDrag` / `EventControllerScroll`；俯视 / 侧视 / 正视 / 适合窗口；显示晶胞、显示化学键开关。
- [x] 结构信息面板（文件、原子数、元素、晶格长度、体积、固定原子数）。
- [x] Ctrl+K 功能搜索：按名称或关键词匹配，回车执行第一项，Esc 清空；包括各组、视图按钮、帮助，以及尚未搬入的工具（跳到对应组并标明阶段）。
- [x] 测试：`test/testV2MainWindow.py`（欢迎页、二维码点击与复制、打开文件夹和文件、重复打开、拖放坏文件、视图按钮与鼠标、开关、搜索、社区 / 教程 / 关于对话框、关标签、未加载 GTK3），`test/testV2Shell.py` 更新菜单与快捷键。
- [ ] 未做 / 未验证：搜索结果弹出层不在窗口截图里（测试只检查结果列表）；文件对话框只在代码中调用，未实际点选；Mac 未运行；大文件（大 vasprun.xml）读取速度未测。

共用模块（2026-12-13 从 `gtk3/` 拆出，1.x 行为不变）：`p4vasp/mode_render.py`（绘图、`structure_data`）、`p4vasp/community_data.py`（联系方式、二维码、中文字体、教程网址）、`p4vasp/welcome_art.py`（欢迎页画法）；`gtk3/` 里原模块保留同名导入。**合并提醒**：`p4vasp-py3` 上对 `gtk3/mode_view.py`、`gtk3/community.py`、`gtk3/welcome.py` 的修复合并进 `gtk4` 时会冲突，要改到对应的共用模块里。`general_settings.dark_mode_active` 在 V2 进程中改用 `Adw.StyleManager`，不加载 GTK3。

### 阶段 2：逐组搬面板

每组开始前先列出旧面板，请用户逐个决定“搬 / 合并 / 不要”（第 2 节第 5 条）。

每项对应旧 applet 或 `gtk3/` 模块；括号里是旧文件名。搬时核对旧控件的初始状态和相邻控件。

**结构**（用户 2026-12-13 决定：全部按助手建议；顺序 显示与选择 → 编辑与保存 → 测量 / 旋转 / 移动 → 导出图片）

| # | 旧面板 | 决定 | 状态 |
|---|---|---|---|
| 1 | Show（嵌入结构视图 `StructurePreviewApplet`、`structure_window`） | 搬 | 第 1 批完成：视图、初始 / 最终 / 轨迹帧、单步与播放 |
| 2 | Control（`StructureWindowControlApplet`） | 合并进“显示” | 第 1 批完成：视角、适合窗口（Home）、球大小、晶胞复制、透视、帧；导出按钮见 14 |
| 3 | Show/hide atoms（`ShowHideControlApplet`） | 合并进“显示” | 第 1 批完成：显示选中 / 隐藏选中 / 只显示 / 只隐藏 / 全部显示 |
| 4 | 选择（`SelectionApplet` + 视图 Space / Shift 框选 / Esc） | 搬 | 第 1 批完成：每个标签页各自的选择、表达式（从 0 起）、选中摘要 |
| 5 | Build（`BuilderApplet`、`atom_input`、视图 Delete / 方向键 / Ctrl 拖动 / 撤销） | 搬，作为“编辑” | 第 2 批完成：“编辑”页（原子表格 / POSCAR 文本、选择性动力学、添加 / 删除、整理）、视图 Delete / 方向键 / Shift+方向键 / Ctrl 拖动、撤销重做 5 步 |
| 9 | Multiply cell（`MultiplyCellApplet`） | 合并进“编辑” | 第 2 批完成：N1×N2×N3 与整数矩阵 |
| 10 | Lattice（`LatticeApplet`） | 合并进“编辑”晶格部分 | 第 2 批完成：晶系约束、a b c α β γ → 晶格矢量、应用 |
| 15 | Save system as | 搬 | 第 2 批完成：当前帧另存为 POSCAR（Ctrl+S），标签“●”标记未保存，关标签 / 退出前询问 |
| 13 | Export（`ExportApplet`，POSCAR / 序列） | 合并进“另存为” | 第 2 批完成：改为导出 XDATCAR（VASP 5，ASE / OVITO / VESTA 可读），不再用 1.x 自定义序列格式 |
| 6 | Measure（`MeasureApplet`） | 搬，作为“测量” | 第 3 批完成：“测量”页，按选择先后顺序给 Z-矩阵 / 距离表，按圈出的周期性副本算，任意帧可测，可复制表格 |
| 7 | Rotate atoms（`RotateApplet`） | 搬，作为“旋转” | 第 3 批完成：“旋转”页，组、中心 / 轴上另一点（第一个 / 最后一个 / 平均 / 质心）、轴 x y z a b c、角度 |
| 8 | Move atoms（`MoveApplet`） | 搬，作为“移动” | 第 3 批完成：“移动”页，起点 / 终点、位移、移动与复制（副本自动选中） |
| 14 | Export PNG+Script（`export_image`、`render_recipe`） | 搬，放进“显示” | 第 4 批完成：“显示”页按钮、主菜单、Ctrl+K 打开“导出图片”对话框（模型、材质、宽度、质量、亮度、预览）；PNG 旁另存结构快照、视角、重放脚本 |
| 11 | Info（`InfoApplet`） | 不要 | — |
| 12 | Edit sub-Z-matrix（`EditSubZMatApplet`） | 不要 | — |
| 16 | Show (old)（`StructureApplet`） | 不要 | — |
| 17 | Structure Window（FLTK） | 不要；等值面、透视窗口放阶段 3 GLArea | — |
| 18 | Commit（`CommitApplet`） | 不要 | — |
| 19 | Structures 列表（`system_list`） | 不要，已由标签页取代 | — |

第 1 批说明：选择的画圈与拾取规则拆到共用模块 `p4vasp/selection_render.py`（1.x `gtk3/structure_view.py` 也用它，行为不变）。原胞（Primitive cell）一帧未搬（1.x 菜单里有，少用）；vasprun.xml 的离子步在 V2 中显示为“离子步”，用合成 XDATCAR 测过轨迹，真实 vasprun.xml 未测。

第 2 批说明：编辑逻辑在不含 GTK 的 `p4vasp/structure_ops.py`（表格、元素、选择性标记、按元素添加原子、晶格参数与晶系约束、扩胞、写 POSCAR / XDATCAR），界面在 `gtk4/edit_panel.py`，撤销用 1.x 的 `StructureHistory`（每个标签 5 步），视图按键与 Ctrl 拖动用 1.x 的 `atom_movement`。同 1.x 只编辑初始结构（显示最终结构或轨迹步时编辑控件关闭，横幅可一键回到初始结构）。与 1.x 的差别：另存为只写 POSCAR，不再在选文件夹时附带写 INCAR / KPOINTS / DESCRIPTION（放到“输入文件”组）；导出轨迹写标准 XDATCAR，V2 打开 `XDATCAR_*` / `XDATCAR.*` 文件也当轨迹读；单斜不再把 b、c 设成 a，三方 R 锁定 α = β = γ；“添加原子”按元素符号加到已有种类或新种类（1.x 分 New atom / New specie，新种类元素名为空）。未验证：真实大结构（上千原子）表格速度、文件对话框实际点选、Mac / Windows。

第 3 批说明：逻辑在不含 GTK 的 `p4vasp/geometry_tools.py`，界面在 `gtk4/tool_pages.py`；视图新增 `selected_images()`（按选择顺序给出每个原子圈出的周期性副本）。坐标一律为笛卡尔 Å（已乘缩放系数）。与 1.x 的差别：二面角改为通常的带符号 IUPAC 角（-180°～180°，反式 180°；1.x Measure 显示的是 180° 减去无符号角，反式显示 0°）；旋转按右手定则（正角度逆时针，1.x Rotate atoms 方向相反）；旋转 / 移动不再把结构改成笛卡尔坐标，保留原坐标方式；“组”直接取当前选择（含圈出的副本），不再输入选择表达式；复制后自动选中新原子。距离表中 ≤ 3 Å 的数用强调色（1.x 用黄底）。未验证：真实大体系、Mac / Windows。

第 4 批说明：1.x 从 FLTK 窗口取相机（`export_image.snapshot`），V2 从 Cairo 视图取（新增不含 GTK 的 `p4vasp/view_export.py`），渲染、预设和重放沿用 1.x 的 `render_cli`、`render_studio`、`render_recipe`，文件格式不变，`p4v 结构 -o 图.png --preset 图.png.view.json` 照旧可用。相机按视图的旋转、中心、缩放、平移和透视换算，PNG 里原子位置与视图逐点一致（测试误差 < 1e-6 像素）；重放场景用 1.x 约定（原子折回晶胞、复制的晶胞以原胞为中心），相机中心随之平移。对话框在 `gtk4/export_dialog.py`。球模型的大小与视图相同，只是 H：视图把 H 放大 1.5 倍，导出图不放大（同 1.x）。未验证：Windows 上重放脚本（.ps1）、Mac、文件对话框实际点选。

**建模**（用户 2026-12-13 决定：全部按助手建议；顺序 单原子与分子 → 体相与表面 → 吸附 → NEB → AI 预优化）

整组做法：建好的结构开成新文档标签（● 未保存），用结构组的显示、编辑、测量、导出图片和另存为，各页不再有自己的 3D 预览和 Save POSCAR；页面切换用两排按钮（单原子 / 分子 / 体相 / 表面 / 吸附 / NEB / 预优化）；计算仍在单独进程里跑，可取消，缺依赖时显示安装命令。

| # | 旧面板 | 决定 | 状态 |
|---|---|---|---|
| 1 | single atom（`single_atom.py`、`atom_input.py`、`periodic_grid`） | 搬 | 第 1 批完成：元素符号或周期表对话框、NIST 参考、电荷 / ISPIN / MAGMOM（用原子 2S）/ NUPDOWN / ZVAL / 盒子、INCAR 预览、在新标签打开、生成计算文件夹 |
| 2 | gas phase（`gas_phase.py`） | 搬，作为“分子” | 第 1 批完成：XYZ 分子库（刷新、打开库文件夹）、SMILES（RDKit，可取消，失败时显示安装命令）、电荷 / 多重度 / 盒子、INCAR 预览、在新标签打开、生成计算文件夹 |
| 3 | bulk（`bulk.py`，含 Materials Project） | 搬，两部分都要；MP key 沿用 1.x 保存的 | 第 2 批完成：ASE 原型（按晶体只显示需要的晶格参数）、扩胞；MP 搜索、选晶胞与扩胞导入、key 状态说明；结果开成新标签，保存到新文件夹（POSCAR + 重放脚本 / mp_source.json） |
| 4 | surface（`surface.py`） | 搬；“用体相结果”改成“用当前标签的结构” | 第 2 批完成：来源 金属预设 / 当前标签（点击时快照）/ 打开文件；Miller 指数、层数、面内重复、真空、固定底层、层容差、居中 / 底部；结果开成新标签，保存到新文件夹（POSCAR、surface.json、重放脚本） |
| 5 | adsorption（`adsorption.py`） | 合并进标签：基底取标签，分子取分子库 / SMILES / 标签，锚定原子和吸附位用各标签的当前选择；不再嵌两个预览 | 第 3 批完成：基底 / 吸附物各选一个已打开的标签（“显示”切过去选原子），单点 / 双点吸附，“取选择”填序号，吸附位类型（顶位 / 桥位 / 三重 / 四重空位）即时显示，距离，放置结果开成新标签 |
| 6 | NEB（`neb.py`） | 搬；初态 / 终态取标签或文件，插值结果开成轨迹标签用“显示”页播放；保存文件夹及 INCAR / POTCAR 选项保留 | 第 4 批完成：初态 / 终态各选一个已打开的标签或文件（计算文件夹取 CONTCAR，否则 POSCAR），中间像数与 IDPP / 线性，插值后开成轨迹标签（初态 / 终态 / NEB 像各帧，“结构帧”播放），保存 00 … NN/POSCAR 及 INCAR / POTCAR |
| 7 | AI 预优化（1.x 只有命令行 `p4v relax`） | 新加“预优化”页：对当前标签后台跑 `p4v relax`，结果开成轨迹标签 | 第 5 批完成：选一个结构标签（默认当前标签）、模型（MACE-MP 各版本 / UMA+task / EMT 测试势）、设备、fmax、步数、优化器、同时优化晶胞、只算单点；后台运行可取消并显示已用时间；优化步开成轨迹标签（优化前 / 优化后 / 优化步）；保存到新文件夹。建模组 8 项全部处理完 |
| 8 | `ModelsApplet`、`model_panels.py`、`element_table`（设置里的元素编辑器） | 外壳不要，由新布局取代；元素编辑器随“其他 · 设置”搬 | — |

第 1 批说明：界面在 `gtk4/model_panel.py`（`ModelPanel`、`SingleAtomPage`、`MoleculePage`、`InputFolderDialog`、`PeriodicDialog`），INCAR / POSCAR、分子库和 SMILES worker 用 1.x 不含 GTK 的 `single_atom_inputs`、`gas_phase_inputs`、`smiles_builder`，生成的文件与 1.x 相同。新建结构的文档没有路径（`documents.new_document`），另存为后变成该文件的标签并记入最近打开；关闭未保存的新结构会询问。生成文件夹后 Toast 带“打开 POSCAR”。与 1.x 的差别：单原子设置不再另开对话框，直接在页面上；元素也可直接输入符号；SMILES 结果的电荷取 SMILES 的形式电荷、多重度默认 1（有自由基时留空要用户填），1.x 沿用生成前输入框里的值；RDKit 安装提示只在 SMILES 失败像是缺依赖时显示。云端用临时虚拟环境装 RDKit 实测过乙酸（8 个原子）。未验证：Mac / Windows、文件夹对话框实际点选、“打开库文件夹”实际启动文件管理器。

第 2 批说明：界面在 `gtk4/crystal_pages.py`（`BulkPage`、`SurfacePage`，共用 `WorkerPage`：后台任务、取消、缺依赖时的安装命令、结果摘要），ASE / pymatgen 仍在 1.x 的短命 worker 里跑（`ase_bulk`、`ase_surface`、`mp_import`），生成的文件与 1.x 相同。建模新标签改为整个晶胞适合窗口（1 倍，同 1.x 模型预览；打开文件仍为 2 倍）。与 1.x 的差别：没有 3D 预览窗口和右侧结构视图（结果直接开成标签）；Save POSCAR 改为“保存到新文件夹…”（仍写重放脚本 / 来源说明，保存的是建好时的结构，标签里改过的用另存为）；“用体相结果”改为“当前标签”，取点击时显示的那一帧；板的位置是普通设置，改了要重新建（1.x 对已有结果直接平移）；V2 还没有设置页，MP key 读 1.x 保存的或环境变量 MP_API_KEY。云端用临时虚拟环境装 ASE 实测建体相与表面（`P4VASP_TEST_REAL_ASE=1`）；Materials Project 未联网实测（无 key），只用替身 worker 测了界面。未验证：Mac / Windows、文件对话框实际点选。

第 3 批说明：界面在 `gtk4/adsorption_page.py`，几何沿用 1.x 不含 GTK 的 `p4vasp/adsorption.py`，结果与 1.x 相同。取的是各标签当前显示的那一帧；换了标签或标签关闭时，对应的序号清空。与 1.x 的差别：没有四格布局和嵌入的预览（选原子、编辑、撤销都在标签里做，标签本身就有这些功能）；分子不再“Use gas phase”，改为在“分子”页开成标签后选；XYZ 文件请先在“分子”页或用打开文件变成标签；“取选择”一次取全部选中原子（1.x 双点的 Get A1 会同时清空视图选择，V2 不清空）；结果用“另存为 POSCAR…”保存（1.x 是独立的 Save POSCAR，且不覆盖已有文件）。未验证：真实表面 + 分子的大体系、Mac / Windows。

第 4 批说明：界面在 `gtk4/neb_page.py`（`NebPage`，沿用第 2 批的 `WorkerPage`），插值仍在 1.x 的短命 ASE worker 里跑（`ase_neb`），INCAR 合并、POTCAR 规划和写文件夹也沿用 1.x，生成的文件与 1.x 相同。新增内存轨迹文档 `documents.new_trajectory` 与 `window.open_trajectory`：没有文件，帧为初态、终态和全部像，打开时直接显示“NEB 像”第 0 帧；另存为保存当前帧。INCAR 取初态（否则终态）文件夹旁的 INCAR；端点取自标签时，用该标签文件所在的文件夹，新建（未保存）的标签没有文件夹，就用 INCAR 预设。保存位置默认在两端的共同上级文件夹。与 1.x 的差别：没有右侧的独立播放器（结果开成轨迹标签，用“显示”页的“结构帧”逐帧看或播放，标签里也能测量和导出图片）；端点可直接取已打开的标签，此时写的是该标签当前帧（1.x 只能填文件路径，端点按原样复制，V2 取文件时仍按原样复制）；不再拖文件到输入框（用“文件…”）；“Open in p4vasp”改为保存后 Toast 的“打开 01/POSCAR”。云端用临时虚拟环境装 ASE 实测 IDPP 插值（`P4VASP_TEST_REAL_ASE=1`）。未验证：真实反应体系、有 POTCAR 库时写 POTCAR、Mac / Windows、文件对话框实际点选。

第 5 批说明：界面在 `gtk4/relax_page.py`（`RelaxPage`），后台任务在不含 GTK 的 `p4vasp/mlip_task.py`：把标签当前帧写成临时文件夹里的 POSCAR，用模型自己环境的 Python（`mlip_launcher.find_python`）隔离（`-I`）运行 1.x 的 `bin/mlip_relax.py --json`，再用同一个 Python 把 ASE 轨迹转成 POSCAR 文本（超过 300 帧均匀取帧，含首末帧），GUI 进程不需要 ASE；结果与命令行 `p4v relax` 相同。取消即终止进程，没有时间上限。保存到新文件夹写 POSCAR（优化后，可直接给 VASP）、POSCAR_initial、relax_mlip.traj、relax_mlip.json（命令行默认写在输入旁边，叫 POSCAR_mlip）；临时文件夹在结果作废或关窗时删除。缺模型环境时显示 `install-mlip.sh mace --cpu`（UMA 为 fairchem）。所有建模页都已搬入，“第 N 批”占位页已删除。云端用临时 ASE 环境以 EMT 测试势实测（`P4VASP_TEST_REAL_ASE=1`）。未验证：真实 MACE / UMA 模型（云端没有装 PyTorch 环境）、GPU、长时间优化、Mac / Windows。

**输入文件**（用户 2026-12-13 决定：第 4 项 KPOINTS 新加，第 5 项去掉 DESCRIPTION，其余按助手建议；分两批：INCAR 与 POTCAR → KPOINTS 与生成计算文件夹）

整组做法：三页（INCAR / KPOINTS / POTCAR）用切换按钮，都跟随当前标签的当前帧（元素、晶胞、名称）；保存单个文件用系统保存对话框（替换已有文件前询问），默认在标签文件旁。

| # | 1.x | 决定 | 状态 |
|---|---|---|---|
| 1 | INCAR 生成器（`IncarApplet`，Edit › INCAR generator 与工具栏） | 搬，作为“INCAR”页：预设按钮（互斥组同 1.x）、标准段落、自定义参数、预览、复制、保存；逻辑沿用 `incar_generator` | 第 1 批完成 |
| 2 | POTCAR 对话框（`gtk3/potcar.py` `PotcarDialog`） | 搬，作为“POTCAR”页：库（列表 + 浏览）、每个元素选势（显示 ZVAL / ENMAX）、设为默认、保存；库路径设置仍归“其他 · 设置” | 第 1 批完成 |
| 3 | 结构窗口一键 POTCAR（`generate_from_view` + `PotcarSummary`） | 合并进 POTCAR 页：“写到结构旁”，相同不重写、不同先问，报告显示在页上 | 第 1 批完成 |
| 4 | KPOINTS（1.x 没有生成器） | 新加“KPOINTS”页：总是 Gamma 中心（用户 2026-12-13 决定：不用 Monkhorst-Pack），手填 N1 N2 N3 或按 k 点间距由晶胞算，表面 k3 = 1，预览、保存 | 第 2 批完成：按 k 点间距（同 VASP KSPACING，含 2π）或手填，表面 N3 = 1，显示 k 点总数和实际间距 |
| 5 | 旧“另存为文件夹”（POSCAR + INCAR + KPOINTS + DESCRIPTION） | 合并：组底部“生成计算文件夹…”写当前帧 POSCAR 和三页的结果（可勾选，不覆盖已有文件夹）；不要 DESCRIPTION | 第 2 批完成：输入文件组底部勾选 INCAR / KPOINTS / POTCAR 再点“生成计算文件夹…” |
| 6 | New（`NewApplet`，Edit › New） | 不要：选帧用“显示”页，名字即 INCAR 的 SYSTEM，写文件夹由第 5 项完成；1.x 菜单项不动，与已删除的左侧工具栏 New 的区分见 `deprecated/README` | — |
| 7 | Info（Edit › Info） | 归“其他”组 | — |

第 1 批说明：界面在 `gtk4/input_panel.py`（`InputPanel`、`IncarPage`、`PotcarPage`），逻辑用 1.x 不含 GTK 的 `incar_generator`、`potcar`，生成的 INCAR / POTCAR 与 1.x 相同。与 1.x 的差别：元素和 SYSTEM 取当前标签当前显示的那一帧（1.x 取打开计算的初始结构）；POTCAR 不再“打开另一个 POSCAR 取元素”（先把它开成标签），输出路径改为保存对话框，“写到结构旁”取代结构窗口的一键按钮且用页上当前的选择（初始即默认）；新建未保存的结构没有文件夹，只能用“保存 POTCAR…”。云端用合成赝势库测试。未验证：真实赝势库、Mac / Windows、保存对话框实际点选。

第 2 批说明：KPOINTS 逻辑在不含 GTK 的 `p4vasp/kpoints_mesh.py`（N_i = max(1, ⌈|b_i| / 间距⌉)，|b_i| 含 2π，同 VASP KSPACING；网格上限 100），界面 `KpointsPage` 在 `gtk4/input_panel.py`：总是 Gamma 中心、不平移（用户 2026-12-13：不用 Monkhorst-Pack，页上没有该选项），按间距（默认 0.25 1/Å）或手填（切到手填时预填刚才算出的网格），表面开关使 N3 = 1，显示 k 点总数（未计对称约化）与实际间距，预览、复制、保存。生成计算文件夹：组底部勾选 INCAR / KPOINTS / POTCAR，POSCAR 总是写（当前标签当前帧），其余按各页当前设置（POTCAR 用页上的选择，切换标签后仍保留各元素的手动选择）；文件夹名默认“标签名_vasp”，位置默认在标签文件旁；不覆盖已有文件夹，不允许写进 POTCAR 库，不写 DESCRIPTION；出错时提示该改哪一页。输入文件组 7 项全部处理完。未验证：真实赝势库、Mac / Windows、对话框实际点选。

**分析**（用户 2026-12-13：“按建议”，13 项与两项总体决定全按助手建议；分 6 批：画图组件 + 入口列表 + 收敛 → DOS / 能带 / d 带 → 振动 + 热化学 → 局域势 + 介电 → STM 二维 → 声子色散 + VAC）

总体决定：A. 画图用 V2 自己的 Cairo 组件（`p4vasp/plot_model.py` 画图与导出，`gtk4/plot_view.py` 控件），不再用 piddle / `graph.py`，不加 matplotlib；导出 PNG / SVG / PDF 与 CSV，不再有 PS / EPS / FIG。B. 图开成中间的新“图标签”，设置留在右侧面板；每个（文件，分析）一个图标签，改设置时刷新该标签。

| # | 1.x | 决定 | 状态 |
|---|---|---|---|
| 1 | 分析总览（`AnalysisApplet`、`analysis_hub.py`） | 合并为右侧“分析”入口列表，按当前标签的文件夹提示所需文件在不在 | 第 1 批完成 |
| 2 | DOS / 能带（`ElectronicApplet`、`ElectronicControlApplet`、`dos_analysis.py`） | 搬；2a IPR 不搬 | 第 2 批完成 |
| 3 | 局域 DOS（选原子 / 轨道） | 合并进 DOS 曲线列表，原子取自结构标签的选择 | 第 2 批完成（同时画成胖能带） |
| 4 | d 带中心 | 搬 | 第 2 批完成 |
| 5 | 收敛：能量、力、选定力（`EnergyConvergenceApplet`、`ForcesConvergenceApplet`、`SelForcesConvergenceApplet`） | 合并为一页，曲线可选能量 / 力 / 可动自由度 / 选中原子 | 第 1 批完成 |
| 6 | 局域势（`LocalPotentialApplet`） | 搬 | 第 4 批完成 |
| 7 | 介电函数（`DielectricApplet`） | 搬 | 第 4 批完成 |
| 8 | 振动（`VibrationsApplet`、`vibrations.py`）与热化学（`thermo_result.py`） | 搬：动画在结构标签里放，位移结构开新标签，热化学在后台算 | 第 3 批完成 |
| 9 | 声子色散（`PhononDispersionApplet`） | 搬，路径用表格编辑；GLUT 路径窗口不搬；动手前先查 1.x 路径来源 | 第 6 批完成：路径来源查明为计算文件夹的 DYNA（1.x Phonon k-points path 编辑），V2 在页上用表格编辑并存回 DYNA |
| 10 | VAC（`VACApplet`） | 搬，放最后一批 | 第 6 批完成；分析组 13 项全部处理完 |
| 11 | STM（`STMWindowApplet`、`STMWindowControlApplet`、`stm_view.py`） | 先做二维图；三维放阶段 3 | 第 5 批完成（二维） |
| 12 | K 点查看器（独立 GLUT 程序） | 放阶段 3 | 阶段 3 第 4 批完成（“k 点与布里渊区”） |
| 13 | 命令行分析工具 | 不变 | — |

第 1 批说明：画图组件 `p4vasp/plot_model.py`（不含 GTK）：`Series` / `Plot`、整齐刻度、`draw()` 画到任意 Cairo 上下文（白底、网格、曲线裁在图框内、坐标轴、标题、注释、两条以上时显示图例，文字用 PangoCairo 以显示中文），`export()` 按扩展名写 PNG（2 倍像素）/ SVG / PDF / CSV。`gtk4/plot_view.py`：`PlotView`（滚轮缩放，Shift 只缩横轴、Ctrl 只缩纵轴；拖动平移；双击适合全部；指针下的数据点显示在标签底部）与 `PlotTab`（适合全部、导出图片…、导出 CSV…；属性 `source` 而不是 `document`，窗口不把它当结构标签）。`window.open_plot / plot_tab / analysis_document / structure_view_of`。入口列表与收敛页在 `gtk4/analysis_panel.py`，收敛数据在不含 GTK 的 `p4vasp/convergence_data.py`（后台线程读）。收敛数据只在 vasprun.xml 里：打开同一文件夹的 POSCAR / CONTCAR 时读旁边的 vasprun.xml。曲线定义与 1.x 相同：能量为每个离子步的 TOTEN（`FREE_ENERGY_SEQUENCE`）；“力（全部原子）”为每个原子合力 |F| 的平均和最大（1.x Forces convergence）；“可动自由度的力分量”为选择性动力学未固定坐标上 |Fx|、|Fy|、|Fz| 的平均和最大，没有选择性动力学时用全部坐标——这就是 1.x 的 Selected forces convergence，它与选中原子无关（助手 2026-12-13 读源码发现，名称易误解）；新增“选中原子的力”，原子取自该文件结构标签的选择。“重新读取”读计算中最新的离子步。未验证：真实大体系 vasprun.xml 的读取速度、Mac / Windows、导出对话框实际点选。用户 2026-12-13 要求坐标轴标签与刻度字体要大：刻度 13 pt、轴标签与标题 15 pt、图例 13 pt（`plot_model.SIZES`），边距相应加大。

第 2 批说明：数据在不含 GTK 的 `p4vasp/electronic_data.py`（后台线程读，投影 DOS 与 1.x 一样按需读），界面在 `gtk4/electronic_page.py`（`DosBandsPage`、`DbandPage`）；收敛页与两页共用 `analysis_panel.AnalysisPage`（读数据、缓存、图标签）。与 1.x 相同：总 DOS 相对 E_F，两自旋时自旋下画成负值；投影曲线是所选原子、轨道列、自旋通道上 |投影 DOS| 之和乘倍数；k 路径长度为笛卡尔长度（1/Å，不含 2π），line mode 各段之间不加长度；胖能带权重为所选原子与轨道的 |投影| 之和；d 带中心仍用 1.x 的 pymatgen 短命 worker（`dos_analysis`，结果与 1.x、`p4v dos` 相同），可复制、导出 CSV、导出重放脚本。一个图标签四种画法：DOS、DOS（能量竖放）、能带、能带 + DOS 并排（`plot_model` 新增固定范围、侧面板、k 点标签、虚线参考线、圆点权重）。与 1.x 的差别：曲线列表取代 Local DOS + bands control（原子可填编号、元素或取结构标签的选择）；自旋新增“上下分开（下为负）”，默认仍是 1.x 的“上 + 下合计”；非共线计算只用总通道（1.x 把第 0 与第 3 通道相加）；胖能带圆点按所有曲线的最大权重统一缩放、颜色跟曲线，不能选符号和单独颜色，也不再有每条曲线的起止能带；高对称点标签从计算文件夹里 line mode 的 KPOINTS 读（1.x 只画分段竖线）；能量范围默认 −6 到 6 eV；d 带分析一次选一种轨道（1.x 可多选分量）；d 带中心标在 DOS 图上；IPR 不搬；DOS 页只读 vasprun.xml（1.x 缺 vasprun 时读 DOSCAR，V2 的 d 带页仍接受 DOSCAR）。云端用合成 Fe-Ni（自旋极化、两段 Γ–X–M 路径、投影）测试，pymatgen 在临时环境实测 d 带中心 −0.500 eV（合成数据的期望值）。未验证：真实大体系的读取速度与内存、非共线计算、Mac / Windows、导出对话框实际点选。

第 3 批说明：界面在 `gtk4/vibration_page.py`（`VibrationPage`），读 OUTCAR、读另一个 OUTCAR 的能量和热化学都仍由 1.x 的 ASE worker（`p4vasp/vibrations.py`）在单独进程里做，模式、位移和热化学数值与 1.x 相同，结果与重放脚本用 1.x 的 `thermo_replay` 保存（不覆盖已有文件）。用当前标签的 OUTCAR，或当前标签文件旁边的 OUTCAR。动画：点一个模式就开（或换掉）一个“振动”结构标签，内容是一个周期 24 帧（位置 + 振幅 × sin × 模式矢量，与 1.x 相同），按 1.5 s 一个周期循环播放；它是轨迹标签，暂停后可在“显示”里逐帧看、导出轨迹，没有要保存的内容（无 ●）；该标签和位移结构标签都算这个计算的，切过去分析页不换数据（`analysis_source`）。位移结构：只对虚频，比例 −1 到 1，开成未保存的新标签（名字同 1.x 的文件名 `POSCAR_mode001_s-0.5`），用 Ctrl+S 保存。热化学：谐振子用全部实频；理想气体在页上直接填压强、几何、自旋 S、对称数，并在模式列表里勾选，切到理想气体或改几何时自动勾选最高的 N 个实频（同 1.x 气体对话框的建议），数量不对时不算；后台计算可取消，结果表同时给 eV 与 kJ/mol，算完自动滚到结果。与 1.x 的差别：没有页内预览窗口和周期设置（周期固定 1.5 s，晶胞、重复用“显示”页）；位移结构不直接存文件而开新标签；理想气体不再弹对话框；不再有“打开频率 OUTCAR”按钮（把 OUTCAR 或同文件夹的结构文件开成标签）。云端默认用替身 worker（同样的 JSON）测试；临时 ASE 环境下 `P4VASP_TEST_REAL_ASE=1` 用真实 worker 读合成 CO OUTCAR 并算谐振子热化学。未验证：真实频率计算、大体系动画流畅度、Mac / Windows、文件对话框实际点选。

第 4 批说明：界面在 `gtk4/potential_page.py`（`LocpotPage`、`DielectricPage`），数据在不含 GTK 的 `p4vasp/locpot_data.py` 与 `p4vasp/dielectric_data.py`。局域势：用当前标签旁边（或标签本身）的 LOCPOT，用 numpy 读（不需要原生扩展 cp4vasp），每个网格平面的最小、平均、最大值与 1.x 的 `calculatePlaneStatistics` 定义相同，横轴 x = i·|a|/n（Å），只用第一块数据（自旋极化的第二块忽略）；方向 a / b / c 用下拉选，默认 c（1.x 默认 X，平板的法向通常是 c），三条曲线可分别开关。新增：E_F（旁边 vasprun.xml 最后一个 efermi，否则 OUTCAR 最后一个 E-fermi）、真空能级估计（平均势最大值及位置）与功函数 = 真空能级 − E_F，图上用虚线标出（可关）；页上说明只适合有真空层的平板、偶极修正后两侧不同要看图。介电函数：vasprun.xml 的全部 `<dielectricfunction>`（与 1.x 的 DIELECTRIC_FUNCTIONS 相同），下拉选哪个函数（没有 comment 时叫“介电函数 N”），“实部和虚部 / 只画虚部 / 只画实部”，分量 xx yy zz xy yz zx 用按钮切换（默认 xx yy zz，同 1.x）；同一分量同色，虚部用虚线（1.x 每条线一种颜色）；新增摘要：能量点数、范围和最低能量处的 ε₁（能量从 0 开始时即静态介电常数）。画图组件同时改了三处（所有分析图都受益）：坐标范围包含参考虚线（E_F 等在曲线外也看得到）、水平参考线的文字移到左边（不再被右上角图例挡住）、虚线曲线的图例样本也画成虚线。未验证：真实 LOCPOT / 光学计算、大网格 LOCPOT 的读取时间与内存、Mac / Windows。

第 5 批说明：界面在 `gtk4/stm_page.py`（`StmPage`），算法在不含 GTK 的 `p4vasp/stm_data.py`，读文件用新的共用模块 `p4vasp/volumetric_data.py`（numpy 读 CHGCAR 格式，局域势也改用它，不需要 cp4vasp）。恒高取针尖方向上一个网格平面（同 1.x `getPlaneX/Y/Z`）；恒流从平均值最低的平面（真空）往下找第一个 ≥ 等值密度的点，线性或三次插值高度，与 1.x `STMSearchProcess` 相同（测试里与逐点照搬的 1.x 算法比较，误差 < 1e-9；找不到时高度为 0，同 1.x，V2 会在摘要里说有多少点找不到）。等值密度滑块同 1.x：σ·exp(−0.15·s)，也可直接填数。图开在中间的图标签里（画图组件新增 `plot_model.Image`：真实斜晶胞上的周期灰度图、等比例坐标轴、色条、指针处数值、CSV 导出网格），灰度、上下限、四种对比度函数（线性截断 / 余弦 / 反正切 / 费米）和反色同 1.x；只改颜色时保留缩放。与 1.x 的差别：只有二维图，三维视图、视角按钮和透视放到阶段 3；默认恒流（1.x 默认恒高）、重复 2 × 2（1.x 为 1 × 1）；恒高默认在最高原子上方 2 Å（1.x 从第 0 个平面开始），针尖高度用滑块选平面，不再输入 “#n / 百分比”；文件可在文件夹里的 PARCHG、PARCHG.* 之间选（1.x 只读 PARCHG，或 Smooth 生成的 PARCHG_SMOOTH，它也会列出来）；1.x 的三维高斯平滑（写 PARCHG_SMOOTH）没有搬，改为在图的平面内平滑，σ 以 Å 为单位（1.x 后处理的 smear 实际用 exp(−l²/2σ)，σ 相当于 Å²）；插值倍数用周期三次插值（1.x 用双三次小块，数值略有不同）；新增表层原子叠加（最高原子以下一定厚度内的原子，按元素着色，按分数坐标放在图上，倾斜的针尖轴不会让原子偏离网格）。未验证：真实 PARCHG、大网格的速度与内存、Mac / Windows。

第 6 批说明：界面在 `gtk4/dynamics_page.py`（`PhononPage`、`VacPage`），算法在不含 GTK 的 `p4vasp/phonon_data.py` 与 `p4vasp/vac_data.py`。声子：数据同 1.x（vasprun.xml 的 `primitive_cell`、初始结构作超胞、`force_constants`），动力学矩阵、最短周期矢量（相等的取平均）、本征值和按 1.x 方式跟踪各支都照搬，只是用 numpy 组矩阵；测试里与 1.x `PhononsCalculation` 比较，频率相同（< 1e-7），3×3×3 超胞时各支顺序也相同；2×2×2 有相等最短矢量时数值相同，交叉处支的编号可能不同（跟踪算法依赖本征值的原始顺序）；单原子弹簧链与解析式一致。路径：1.x 读计算文件夹的 DYNA（Phonon k-points path 面板编辑，GLUT 窗口只用来看），V2 在页上用表格编辑（起点、kx ky kz、终点、kx ky kz，添加 / 删除段，每段点数），可“保存 DYNA…”写回 1.x 格式，没有 DYNA 时默认 Γ → X。与 1.x 的差别：横轴用笛卡尔倒空间距离（1/Å，不含 2π，同 V2 能带；1.x 用倒格子分数坐标的长度，非立方晶胞会变形），段与段不相连时不加距离、标签写成“X|U”（1.x 会把跳跃也算进距离）；纵轴换算成 THz（假定 VASP 的 eV/Å² 与 amu），可选 cm⁻¹、meV 或 1.x 原值 √λ；摘要给出最低频率并标出虚频。VAC：与 1.x 相同（中心差分速度、各原子 cos 平均并归一、窗函数矩形 / Bartlett / Hann / Welch、Savitzky–Golay 平滑、ν = i/(N·c·Δt)、强度 2/W·|F|·0.7；测试里在单独的 GTK3 进程调用 1.x 的函数比较，误差 < 1e-12）；可只算结构标签里选中的原子。与 1.x 的差别：新增“穿过晶胞边界时取最近像”（默认开，1.x 直接用折回的坐标，原子穿过晶胞面时会出现假的速度尖峰，关掉即同 1.x）；VAC 与谱分开显示（1.x 还有上下两图同时显示）；只用当前标签的 vasprun.xml（1.x 默认把已打开的全部计算接起来）；谱的横轴上限可改（1.x 固定 5000 cm⁻¹）。画图组件的上边距加大一点，图注不再碰到标题。未验证：真实 VASP 声子计算（`force_constants` 的符号与单位按 1.x 的假定）、真实 MD、长轨迹的读取时间、Mac / Windows、文件对话框实际点选。

**其他**（用户 2026-12-14 决定：全部按助手建议；顺序 设置 → 帮助与快捷键、致谢、资源 → 重新读取、AI 结构摘要）

| # | 旧面板 | 决定 | 状态 |
|---|---|---|---|
| 1 | 设置 › General（`gtk3/general_settings.py`：POTCAR 库、默认球大小、MP key、主题、强调色） | 搬，作“设置”窗口（主菜单、Ctrl+,） | 第 1 批完成：“常规”页，改了立即生效，不用保存按钮 |
| 2 | 设置 › Elements（`gtk3/element_table.py`、`gtk3/potcar.ElementPotential`） | 搬，作设置窗口第二页 | 第 1 批完成：“元素”页周期表与元素编辑（质量、显示半径、颜色、默认 MAGMOM / U / J、默认 POTCAR） |
| 3 | 侧栏 Help（`HelpApplet`、`gtk3/help_page.py`：鼠标、键盘、命令行） | 搬，作“帮助与快捷键”窗口，内容按 V2 操作重写 | 第 2 批完成：主菜单、F1、Ctrl+K |
| 4 | About › About / License / Acknowledgment / Community、使用教程（`acknowledgment.py`、`community.py`） | 合并：关于（含 GPL）、社区、教程阶段 1 已有，致谢表放进“关于” | 第 2 批完成：“关于”加作者、原项目版权、致谢 |
| 5 | Database › Databases / Useful tools / Useful links（`ResourceHubApplet`） | 合并成一个“资源”窗口三页；点卡片用浏览器打开，保留复制网址与编辑列表 | 第 2 批完成 |
| 6 | 旧 SQL 数据库（`LegacyDBApplet`、`CommitApplet`，1.x 已无入口） | 不要 | — |
| 7 | 打开的计算列表（`system_list`）、状态栏 System / Selection | 不要（V2 用标签页与选中摘要） | — |
| 8 | 底部每日一句与任务 / 错误提示（`daily_status`） | 不要（每日一句在欢迎页，提示用提示条） | — |
| 9 | File › Reload data | 搬：标签菜单“重新读取”（F5） | 第 3 批完成：主菜单、F5、Ctrl+K |
| 10 | AI chat（`ChatContextApplet`、`chat_context.py`） | 先搬简单版：“复制给 AI 的结构摘要”菜单项，沿用 1.x 格式；阶段 4 并进 AI 面板 | 第 3 批完成：主菜单、Ctrl+K、“AI 助手”页按钮；其他组处理完 |
| 11 | macOS 专门处理（`gtk3/macos.py`，GTK3 + FLTK 用） | 不搬；阶段 5 在 Mac 实测时再看要不要启动时切到前台 | 阶段 5 |

（Info 已在结构组定为不要；K 点查看器放阶段 3；`GraphWindowApplet` 是 1.x 的测试面板，不在菜单里，不搬。）

第 1 批说明：界面在 `gtk4/settings_dialog.py`（`SettingsDialog` = `Adw.PreferencesDialog`，`GeneralPage`、`ElementsPage`、`ElementEditor`、`PotcarChoice`），文件与 1.x 相同（`~/.p4vasp/resources` 个人覆盖、`~/.p4vasp/mp_api_key`、`~/.p4vasp/backups`），两版互相读得到。与 1.x 的差别：“常规”页改了立即保存（1.x 要点 Save）；球大小停 0.6 秒或关窗口时才写一次，免得每步都留备份；POTCAR 库选了没有势的文件夹时不保存并提示；MP key 按回车或 ✓ 保存，清空再保存即删除。强调色：1.x 用自己的 GTK3 CSS，V2 改 libadwaita 的强调色（≥ 1.6 用 CSS 变量，1.5 用 `@define-color`；蓝色 = libadwaita 默认，不覆盖），结构视图背景色调同 1.x；“跟随系统”时系统切深浅色后强调色与结构视图跟着重画。元素编辑保存后不用重启：清掉元素表缓存，新打开的结构和已打开的标签都用新颜色和半径（标签保留视角、重复、隐藏和选择）；1.x 要重启。元素编辑里的默认 POTCAR 用“常规”页的库，保存时不改库设置（1.x 编辑器有自己的库选择，保存时会把它记成默认库）。“显示”页球大小滑块范围改为与设置相同的 0.5–5（原 1–3，设置里的大值会被截断）。未验证：真实 POTCAR 库、Mac / Windows 上的强调色（libadwaita 1.6+ 的 CSS 变量路径只在代码里按版本选择，本机是 1.5）、文件对话框实际点选。

第 2 批说明：界面在 `gtk4/help_dialog.py`（`HelpDialog`、`ResourcesDialog`、`ListEditor`）与 `gtk4/community.py`（`about_dialog`、`acknowledgments`）。帮助：按 V2 重写（开始、全局快捷键、结构视图鼠标与键盘、图、终端打开文件、命令行工具、脚本、更多），命令行工具与脚本同 1.x，测试检查每个快捷键都列出、每个工具与脚本都存在、文字与 1.x 帮助页一致；命令旁有复制按钮。资源：三页（数据库 = 共用的 `data/resources/websites.json`，工具、链接 = 1.x 的两个列表，测试按 1.x 源码核对相同）；点卡片用默认浏览器打开并复制网址（1.x 只显示并复制）。编辑列表：1.x 有编辑器代码但界面上已没有入口，V2 在数据库页放“编辑列表…”，保存前检查格式、留备份，改的是程序自带文件（更新时可能冲突，窗口里写明）；关窗前有未保存修改会问。关于：加作者、原项目与新贡献版权（`p4vasp.about`，同 1.x）、原项目与 Python 3 移植名单、致谢表（`data/acknowledgments.json`，按日期）、“故障排查”里写主目录与源码地址。libadwaita 自带的按钮文字（Details、Credits……）随系统语言，云端英文环境截图里是英文。

第 3 批说明：重新读取在 `gtk4/window.py`（`reload_document`、`_reread_done`），AI 摘要在 `gtk4/chat_dialog.py`（`ChatContextDialog`）。重新读取：后台线程重读当前标签的文件（当前是图标签时重读它的计算），原地换掉文档内容（同一个字典，图标签与分析生成的标签仍连着它），保留标签、当前帧（新文件里没有这一帧时回到初始结构，步数截到最后一步）、视角、重复、隐藏和选择；状态栏与提示写出多了几帧；分析页的数据标为过期，开着的图马上按新数据重画；有未保存的编辑先问（取消则不动）；读不出时保留原来的内容并提示；新建的结构没有文件，提示不能重读。1.x 的 Reload data 重读当前系统，V2 不会丢掉视角和帧。AI 摘要：文字用 1.x 的 `chat_context.format_context`（英文，给 AI 看），来源写成当前标签显示的帧（初始 / 最终 / 轨迹第 n 帧），可选完整 POSCAR 与 INCAR（`system.INCAR`，勾选时才读），复制到剪贴板，不上传。1.x 是侧栏一页，V2 是主菜单打开的窗口，“AI 助手”占位页也放了按钮。

### 阶段 3：GLArea 3D 视图

- [x] OpenGL 调用方式（用户 2026-12-13 接受助手建议）：Python 端用 PyOpenGL + numpy 写核心模式（着色器、缓冲、实例化绘制），不用 FLTK；Cairo 视图保留作后备。理由：`src/Vis*.cpp`（约 5300 行）是 OpenGL 1.x 固定管线（`glBegin`、display list、`gluSphere`、`glLight`，无着色器），GLArea 默认给核心模式（macOS 只有核心模式），C++ 画图部分无论哪条路都要重写；Python 端不需另编译，与 V2 其他代码一致、便于测试。PyOpenGL 已是 1.x 的 gui 依赖（K 点查看器），不新增依赖。读 CHGCAR 等计算继续用 `cp4vasp`（`Chgcar.cpp` 不依赖 GL）；等值面三角形现在由 `VisIsosurfaceDrawer` 边算边 `glVertex`，要么小改 C++ 输出到数组（需重编译），要么用 numpy 重写，届时再定。各平台的 GLArea 上下文未实测。
用户 2026-12-13 决定：下表 11 项全部按助手建议；顺序 GL 结构视图与鼠标、自动退回 → 箭头 → 等值面。

| # | 1.x 功能 | 决定 | 状态 |
|---|---|---|---|
| 1 | 结构 3D 显示：原子、键、晶胞、选择圈、隐藏原子、晶胞复制、透视（FLTK Structure Window） | 搬；GL 视图与 Cairo 视图功能相同，结构组各页照用 | 第 1 批完成 |
| 2 | 鼠标：旋转、缩放、平移、拾取（`VisNavDrawer`） | 合并：与 Cairo 视图同一套手势 | 第 1 批完成 |
| 3 | 默认视图 | 显卡可用时默认 GL，不可用（无驱动、远程桌面）自动退回 Cairo 并提示；“显示”页可手动切换 | 第 1 批完成 |
| 4 | 等值面：CHG / CHGCAR / ELFCAR / LOCPOT / PARCHG，减去文件、等值 min / avg / max、降采样、111 / 222、画成点、正负面 | 搬，放进“显示”页；三角形用 numpy 重写或小改 C++，做时再定 | 第 3 批完成 |
| 5 | 箭头：Forces、Step − Initial、Final − Step、长短 | 搬，GL 与 Cairo 都画 | 第 2 批完成 |
| 6 | 轨迹播放 | 不另做，GL 视图沿用已有帧控制 | 随第 1 批完成 |
| 7 | 多个 3D 窗口、固定 / 嵌入切换 | 不要，已由标签页取代 | — |
| 8 | STM 窗口（`VisSlideDrawer`） | 搬“分析”组 STM 时再定，可能用 2D 图 | 分析组 |
| 9 | K 点查看器（独立 GLUT 程序） | 用户 2026-12-14 定：合并为 GL 视图的一种显示（布里渊区 + K 点），从“分析”打开 | 第 4 批完成 |
| 10 | 振动动画 | 1.x 本来不用 OpenGL，搬“分析”组振动时一起做 | 分析组第 3 批已做（结构标签里用 Cairo 播放） |
| 11 | 删除 FLTK、GLUT 与旧 C++ 画图代码 | V2 成为默认版本后再删 | 以后 |

云端只有 Xvfb + Mesa 软件渲染：能测功能和截图，测不了真显卡速度与 Mac / Windows 的 GL 环境，需要用户本机 `--v2` 验证。

第 1 批说明（2026-12-14）：`gtk4/structure_view.StructureView` 改为 `Gtk.Overlay`，主子控件是 GL 区域（`gtk4/gl_view.GLStructureArea`）或 Cairo 画布；相机、选择、拾取、编辑和帧都还在视图里，两种画法共用，所以结构组各页、导出图片和测试不用改。GL 画法：不含 GTK 的 `p4vasp/gl_scene.py` 用与 Cairo 相同的投影（`ModeRenderer.project`）算出每个球、键、晶胞线的屏幕位置和像素大小，着色器把每个画成一个实例化的方片（impostor），按 Cairo 球的渐变上色并写逐像素深度，所以球与球、键、晶胞线按真实深度相交；4× 多重采样加 alpha-to-coverage 让边缘平滑；固定原子的叉画在球的着色器里。选择圈、Shift 框、图例和底部信息仍由叠在上面的透明 Cairo 画布画。支持桌面 GL 3.2+ 核心模式（macOS 4.1）和 OpenGL ES 3.0（GTK 在 Mesa / X11 上选的就是 ES 3.2）；PyOpenGL 按 GTK 上下文类型选 EGL / GLX 平台。缺 PyOpenGL、建不了上下文、着色器或驱动出错时，该标签自动换成 Cairo，Toast 说明原因一次，此后新标签都用 Cairo，“显示”页的“OpenGL 视图”开关变灰并写明原因（Broadway 后端没有 GL，测试里实际走这条路）。开关对所有标签生效，选择存到设置 `structure_renderer`（`gl` / `cairo`）；环境变量 `P4VASP_V2_RENDERER=cairo` 可临时强制 Cairo。与 Cairo 的差别：Cairo 按中点深度从后往前画，键会画在球上、晶胞线总在最后面；GL 按真实深度，埋在球里的键看不见，朝向观察者的晶胞边会从球前面穿出。`ModeRenderer.on_draw` 末尾的图例与信息行拆成 `draw_annotations`（1.x `gtk3/mode_view` 画面不变）。未验证：真显卡速度、Mac（Homebrew GTK4）、Windows（MSYS2）的 GL 上下文、Wayland、高分屏（缩放 2）下的线宽。

第 2 批说明（2026-12-14）：“显示”页“结构帧”下新增一行“箭头”：无 / 力 / 步 - 初态 / 末态 - 步（沿用 1.x 的名称与译名，只列出该文件有的）和长度倍数（0.1–20，默认 1，同 1.x），下面一行写最长箭头的大小与原子序号（单位 eV/Å 或 Å，不计隐藏原子）。数据在不含 GTK 的 `p4vasp/arrow_data.py`：力取 vasprun.xml 当前离子步；位移按显示帧与初态 / 末态逐原子相减。箭头跟随帧切换和播放，每个周期性副本都画，隐藏原子不画；GL 与 Cairo 都由视图上的 Cairo 层画在场景上面（同 1.x Cairo Show，不被球挡住），浅色背景用深绿加白边，深色背景用 1.x 的浅绿。与 1.x 的差别：位移取最近的周期像（原子越过晶胞边界时不再出现横穿晶胞的长箭头）；最终结构的力取最后一个离子步（1.x 取第一个离子步，是 1.x 的错误，未在 1.x 修）；1.x FLTK 窗口的三维箭头（圆柱 + 圆锥）不再有。导出图片仍不含箭头（同 1.x）。顺带修复：从初始结构按播放时，“结构帧”下拉框现在会跟着显示“离子步”。

第 3 批说明（2026-12-14）：“显示”页新增“等值面”一节（`gtk4/iso_panel.IsoPanel`）：文件下拉框列出结构旁的 CHG / CHGCAR / ELFCAR / LOCPOT / PARCHG（及 `名字*`），“文件…”可开别处的文件；“减去文件…”显示两文件之差（如差分电荷密度，网格须相同）；等值输入框（回车应用）与 最小 / 平均 / 最大 按钮；三个方向的降采样（默认 2，自动降为网格数的约数）与 111 / 222；画成点；负等值面（−等值，红色，正面蓝色）开关；状态行给三角形数、网格与 min / avg / max。设置按标签页各自保存。三角形用 numpy 重写（不改 C++，不需在各设备重编译）：不含 GTK 的 `p4vasp/iso_mesh.py`，读文件用共用的 `volumetric_data`，按 1.x 的六面体拆 6 个四面体逐格插值，周期边界，法向取网格梯度，读与算在后台线程，新请求取代旧的。GL 视图用实例化绘制在每个显示的晶胞复制里各画一次（双面光照），Cairo 视图按深度画平涂三角形（拖动时不画面，松手再画）。与 1.x 的差别：降采样取合并格点的平均值（1.x 求和，数值随倍数变大，V2 的等值与原文件单位相同）；默认等值为（降采样后的）平均值；负面可关掉（1.x 总是画 ±）；1.x `isosurface.py`（导出图片用）不变；V2 导出图片还不含等值面。未验证：真实 CHGCAR（大网格的速度与内存）、真显卡、Mac / Windows、文件对话框实际点选。

第 4 批说明（2026-12-14，用户：K 点合并进 GL）：“分析”的“电子结构”组新增“k 点与布里渊区”（`gtk4/reciprocal_view.ReciprocalPage`），点“显示”在中间开一个三维标签（`ReciprocalTab`，属性 `source`，结构面板不把它当结构）。标签里是 GL 结构视图的子类 `ReciprocalView`：“原子”是 Γ、k 点（绿）、高对称点（橙）、可选倒格点（蓝），“晶胞线”是第一布里渊区的棱（红，同 1.x），“键”是路径，标签与 b1 b2 b3 箭头画在叠层上；鼠标与结构视图相同，空格选点在状态栏显示坐标与权重；GL 不可用时同样自动用 Cairo；可保存 PNG。计算在不含 GTK 的 `p4vasp/brillouin.py`：倒格矢含 2π（同 KSPACING），先约化基矢，取中点比其他格点都近 Γ 的倒格矢为面，三面求交得顶点、两面共有得棱；k 点依次取 vasprun.xml（计算用的列表与权重）、IBZKPT、KPOINTS（显式列表、line 模式、Γ / Monkhorst-Pack 网格展开为全部点；全自动长度方式和笛卡尔坐标不显示并说明）；默认把 k 点平移进第一布里渊区；路径为 line 模式 KPOINTS 的能带路径或 DYNA 的声子路径（原胞坐标，需要 vasprun.xml 的原胞）。与 1.x 的差别：不再是单独的 GLUT 窗口；1.x 只在 supercell 模式画 k 点并且总用 supercell 的倒格矢，V2 总按计算晶胞的倒格矢换成笛卡尔坐标，再画在所选晶胞（结构晶胞或原胞）的布里渊区里；新增 IBZKPT / KPOINTS 来源、能带路径与高对称点标签、平移进第一布里渊区、选点看坐标、保存 PNG；倒格点只画 Γ 的 26 个近邻。测过的晶格：简单立方、fcc、bcc、六方、三斜（面数、顶点数、体积、欧拉公式）。未验证：真实 vasprun.xml（含原胞与 DYNA）、真显卡、Mac / Windows、保存对话框实际点选。

### 阶段 4：AI 助手面板

- [x] 侧栏 AI 助手页：云端 / 本地切换、对话、发送；后台线程调用 `Assistant.ask`，用 `GLib.idle_add` 回到界面。
- [x] “待确认的修改”卡片实现 `confirm(tool, arguments)`：显示要改的内容和理由，确认 / 忽略。
- [x] 设置页：模型、effort、Ollama 地址；API key 走 `~/.p4vasp/anthropic_api_key` 或环境变量，界面不显示 key。
- [x] 默认关闭；未安装 `anthropic` 时云端选项给出安装提示。
- [x] 测试用假 provider（`test/testAIAssistant.py` 已有）；真实 API / Ollama 由用户在自己电脑上验证。

阶段 4 说明（2026-12-14）：面板在 `gtk4/ai_panel.py`（`AiPanel`，替换原来的占位页），设置在 `gtk4/settings_dialog.AiPage`（“设置 › AI 助手”，面板的齿轮按钮直接打开）；开关与云端 / 本地在面板和设置页都能改，写同一个 `~/.p4vasp/ai_settings.json`。每个计算文件夹一段对话，切换标签即切换；提问在后台线程，`confirm` 在后台线程里等界面卡片的“应用修改 / 忽略”，关窗时按忽略处理；设置改了以后下一个问题开始新对话。云端可选 Opus 5.5（默认）、Sonnet 5.5、Haiku 5.5、Fable 5.2，effort 五档（默认中）；服务端拒答 fallback 默认开启，Haiku 5.5 没有这个功能所以不发。密钥只说明来源（环境变量 / 文件 / `ant auth login`），从不显示。原“复制给 AI 的结构摘要”按钮留在面板底部。新文字 58 条（含后端错误提示，11 种语言）。测试 `testV2Ai`（假的本地 provider，不联网）。未验证：真实 Claude API（本机未装 `anthropic`）、真实 Ollama、Mac / Windows。

### 阶段 5：打包、文档、发布 2.0.0

- [ ] Windows：PyInstaller spec 改 GTK4 / Adw typelib 与 DLL（2026-12-14 已改，待用户 Windows 实测），`p4vasp.exe`（界面）和 `p4v.exe`（命令行）保持；按 `doc/windows-update-workflow-zh.md` 在用户 Windows 电脑构建验证。
- [x] macOS / Linux 安装说明（`install/install.md`、`install/install.sh`）加 GTK4 依赖（2026-12-14，第 2 批）。
- [ ] 用户界面指南：V2 版另写为 `doc/interface-guide-V2-zh.md`（2026-12-14 草稿，用户：先写、不急发表；发布前不在网站或 README 链接）；`doc/interface-guide-zh.md` 继续作为 1.x 指南（两版并行，且它随 p4vasp-py3 合并进来）。`doc/GTK3-migration.md` 标为 1.x 历史待做。
- [ ] gtk4 分支删除 V1 专用代码（用户 2026-12-14 同意）。第 1 批（2026-12-14 完成，见下方说明）：GTK3 界面、Glade、旧 applet、piddle / GraphCanvas、GLUT k 点查看器，`p4v.py` 在 gtk4 分支直接启动 V2。第 2 批（2026-12-14 完成 Linux 部分，见下方说明）：C++ 扩展 `cp4vasp` 去掉 FLTK / OpenGL 部分（V2 仍用它读文件），改安装脚本，Mac / Windows 由用户重编译验证。
- [ ] 2.0.0：版本号、CHANGELOG、tag，何时发布由用户决定（`AGENTS.md` 禁止未经指示打 2.x tag）。用户 2026-12-14 决定：V1（`p4vasp-py3`，1.x）与 V2（`gtk4`，2.x）作为两个并行版本长期保留，功能相同，不计划合并，用户自选；默认安装仍是 V1。


阶段 5 删除第 1 批说明（2026-12-14）：删了 `lib/p4vasp/gtk3/`、`lib/p4vasp/applet/`（含 GLUT k 点查看器）、`data/glade2/`、`data/applettree.xml`、`deprecated/`、PyGTK 兼容层（`lib/gtk/`、`lib/gobject.py`、`lib/pango.py`、`lib/pygtk.py`）、GTK 画图（`GraphCanvas*.py`、`graph.py`、`GraphPM.py`、piddle 的 GTK 后端）、FLTK 窗口包装（`StructureWindow.py`、`export_image.py`）、1.x 的 Windows 自检（`windows_check.py`、`windows_model_check.py`、`windows_dos_check.py`）、`setupstore.py`、`gui_environment.py`、`install/makeappletlist.py`，以及 62 个只测 1.x 界面的测试（含 testGraphTickLabels）（`testI18n`、`testGeneralSettings` 留下不含界面的部分）。共用模块去掉了对 applet 的引用：`Selection` 改为自己的监听列表，`atom_movement.handle_event`（FLTK 键盘事件）、`structure_history` 中给 applet 用的撤销函数、`util.loadGlade` 删除，`general_settings.dark_mode` 不再找 GTK3。`p4v.py` 的命令行功能不变，图形界面直接启动 V2（`--v2` 仍可用，`--check` 自检）；帮助里的命令改为 `p4v.py …`。留给第 2 批：C++ 扩展的 FLTK / OpenGL 部分、安装脚本与 `install/diagnostic.py` 仍检查 GTK3、Windows 打包（`p4vasp.spec`、`update_build.py` 用的 `--check-runtime` 等）。piddle 的 PDF / PS / SVG 等非 GTK 后端和 `paint3d`、`db.py` 等不含界面的旧模块保留（`utils/` 脚本还在用）。

阶段 5 删除第 2 批说明（2026-12-14）：C++ 扩展去掉 FLTK / OpenGL 窗口（`src/Vis*.cpp`、对应头文件、`viewer*.cpp`、`fltk-config.py`、`ext/build-fltk.sh`、macOS 的 GLU 兼容头文件、未使用的 `cp4vasp_noODP.i`），`cp4vasp.i` 不再包含 Vis 类，SWIG 包装（`cp4vasp_wrap.cpp`、`cp4vasp.py`）用 SWIG 4.2.0 重新生成；V2 用到的 Structure、AtomInfo、FArray、Chgcar、ODP DOM 不变。`install/build-unix-py3.sh` 不再找 fltk-config、不链接 GL / GLU，最后检查 GTK4 + libadwaita。Linux 编译 6 秒，生成的扩展不再链接 FLTK / GL / X11。安装：Ubuntu 包改为 `gir1.2-gtk-4.0 gir1.2-adw-1`（去掉 FLTK、freeglut、GL / GLU / X11 开发包；需 Ubuntu 24.04 或更新），macOS Homebrew 改为 `gtk4 libadwaita`，`install/install.sh` 帮助、`install/diagnostic.py`（另修了脚本里 Python 2 字符串函数导致的启动错误）、`install/install.md` 同步；安装后的 2 秒启动检查（`P4VASP_INSTALL_PREVIEW=1`）由 V2 的 `app.py` 处理（窗口显示后按 `--check` 检查并退出）。Windows：新 `lib/p4vasp/release_check.py` 取代 1.x 的三项打包自检（`p4v.exe --check-runtime`、`p4vasp.exe --check-gui`、`p4v.exe --check-models`，报告格式不变），`p4vasp.spec` 改为 Gtk 4.0 / Adw 1、隐藏导入 V2 全部页面、11 种语言，`update_build.py` 要求 `gtk4` 分支、包名以 `p4vasp-V2-` 开头，包内 README 改为 V2。未验证：Mac 与 Windows 上的编译、打包和自检（需用户在自己电脑上运行）。

## 5. 风险与待定

- **GLArea 的 OpenGL 绑定**（阶段 3）：PyOpenGL 增加依赖但纯 Python 易维护；复用 C++ 代码保留现有画法但要改动原生扩展，并在每台设备重编译。
- **TreeView 弃用**：GTK 4.10 起弃用但仍可用；先求能用，阶段 2 中逐个换成 ColumnView。
- **Windows / macOS 的 GTK4 包体积和 GL 驱动**：未核验，阶段 0 之后尽早在用户设备上试一个最小窗口。
- **测试截图**：GTK4 没有 `get_window()` 截图，测试辅助需要改成 `WidgetPaintable` 渲染。
- **1.x 修复同步**：bug 修复先进 `p4vasp-py3` 再合并进 `gtk4`；合并时若改到已搬走的 GTK3 模块，要同时检查 V2 对应面板是否需要同样的修复。

## 6. 进度记录

| 日期 | 内容 | 证据 |
|---|---|---|
| 2026-12-14 | 阶段 5 删除第 2 批：C++ 扩展去掉 FLTK / OpenGL，安装脚本与 Windows 打包改为 GTK4 + libadwaita，新打包自检 `release_check` | 云端 Linux：无 FLTK 的扩展编译链接通过（不链接 FLTK / GL / X11）；27 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；testSwigOwnership、testDependencySnapshot、testWindowsUpdater 通过；`--check-runtime`、`--check-gui`（GL 与 Cairo）通过，`--check-models` 用临时 ASE / RDKit 环境通过；`P4VASP_INSTALL_PREVIEW=1 bin/p4v.sh` 与 `install/diagnostic.py` 正常。Mac / Windows 未验证 |
| 2026-12-14 | 阶段 5 删除第 1 批：gtk4 分支去掉 1.x 的 GTK3 界面、Glade、applet、GLUT 查看器、PyGTK 兼容层和对应测试；`p4v.py` 直接启动 V2 | 云端 Linux：27 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --check` 与 `--v2 --check` OK；其余不含界面的测试与删除前结果相同（缺 ase / rdkit 等的失败删除前就有）；testI18n、testDependencySnapshot 通过 |
| 2026-12-14 | 阶段 4（AI 助手面板、待确认修改卡片、设置 › AI 助手）完成 | 云端 Linux：testV2Ai（新，脚本化的本地 provider）及其余 26 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；testAIAssistant 通过（2 跳过：未装 anthropic）；testI18n 通过；截图核对面板、卡片、设置页。真实 Claude API、真实 Ollama、Mac / Windows 未验证 |
| 2026-12-14 | 阶段 3 第 4 批（K 点查看器合并进 GL 视图：分析 › k 点与布里渊区）完成 | 云端 Linux：testV2Kpoints（新：五种晶格的布里渊区、折回、KPOINTS 三种格式、fcc 的 IBZKPT 与 line 模式路径、窗口、选点、开关、GL / Cairo 像素、保存 PNG）在 Xvfb（GL）与 gtk4-broadwayd（Cairo）下通过，全部 26 个 V2 测试两种后端通过，1.x testI18n 通过；截图核对。真实 vasprun.xml、真显卡、Mac / Windows 未验证 |
| 2026-12-14 | 阶段 3 第 3 批（等值面：文件 / 减去文件 / 等值 / 降采样 / 点 / 正负面）完成，阶段 3 的 GL 视图、箭头、等值面三批做完 | 云端 Linux：testV2Isosurface（新，合成 POSCAR / CHGCAR / LOCPOT）在 Xvfb（GL）与 gtk4-broadwayd（Cairo）下通过，其余 24 个 V2 测试、testV2Language（en / ar）、1.x testIsosurface、testI18n 通过；高斯球面半径与面积与解析值相差 < 0.1%；截图核对 GL / Cairo / LOCPOT 正负面 / 点。真实 CHGCAR、真显卡、Mac / Windows 未验证 |
| 2026-12-14 | 阶段 3 第 2 批（箭头：力、步 - 初态、末态 - 步、长度）完成 | 云端 Linux：testV2Arrows（新，合成 6 步 vasprun.xml）在 Xvfb（GL）与 gtk4-broadwayd（Cairo）下通过，其余 V2 测试同样两种后端通过；截图核对箭头与面板。真实 vasprun.xml、Mac / Windows 未验证 |
| 2026-12-14 | 阶段 3 第 1 批（GL 结构视图、鼠标、自动退回 Cairo、“显示”页开关）完成 | 云端 Linux、Mesa llvmpipe（GTK 选 OpenGL ES 3.2，4× 采样）：testV2GlView（新）及其余 22 个 V2 测试在 Xvfb（默认 GL）与 gtk4-broadwayd（无 GL，自动退回）下全部通过；原子中心颜色 GL 与 Cairo 最大相差 3/255；1728 原子 / 4752 键时场景数组 4 ms、软件渲染一帧约 26 ms（Cairo 34 ms）；截图核对。1.x testModernLook、testStructureViewSelection、testCairoShowGtk 通过。真显卡、Mac、Windows、Wayland 未验证 |
| 2026-12-14 | V2 多语言（用户决定与 1.x 相同的 11 种语言）：合并 1.1.0／1.1.1 后分 9 批把 V2 界面文字改为英文原文加 `tr()`，方法见 `doc/GTK3-migration.md`「V2 (GTK4)」；另修两处偶发崩溃（1.1.1 SWIG 所有权；V2 只在 GTK 主线程做垃圾回收） | 云端 Linux、Xvfb：22 个 V2 测试（含新 testV2Language：英文窗口无中文残留、阿拉伯语自右向左）与 testI18n 通过；英文、阿拉伯语截图人工核对；Mac／Windows 未验证 |
| 2026-12-13 | 写本清单；用户确认草图布局 | 助手只读普查（第 1 节）；未改任何 GTK 代码 |
| 2026-12-13 | 加“旧功能不默认全搬”与“替换什么、保留什么”；阶段 0 完成（云端 Linux） | 云端 Linux、系统 Python 3.12：testV2Shell 在 Xvfb 和 gtk4-broadwayd 下通过，截图核对；无 GTK4 的 Python 3.13 正确 SKIP；testWelcomeGtk（GTK3）、`p4v.py --version`、依赖目录检查、testDependencySnapshot 通过。Mac/Windows 未验证 |
| 2026-12-13 | Windows 上 `p4v.py --v2 --check` | 用户报告：MSYS2 UCRT64，worktree `~/p4vasp-gtk4`（gtk4 分支），GTK 4.24.1、libadwaita 1.10.0，输出 OK。未打包 |
| 2026-12-13 | 阶段 1 完成（云端 Linux） | 云端 Linux、系统 Python 3.12、GTK 4.14.5 / libadwaita 1.5.0：testV2MainWindow、testV2Shell 在 Xvfb 和 gtk4-broadwayd 下通过；截图核对欢迎页、结构标签、社区对话框；1.x 回归 testWelcomeGtk、testCommunityGtk、testModernLook、testStructureViewSelection 通过，拖动结果与改动前逐值相同（合成事件对比）；testAIAssistant 通过（2 跳过）。Mac、Windows 未运行阶段 1 |
| 2026-12-14 | 阶段 2 其他组第 3 批（重新读取 F5、复制给 AI 的结构摘要）完成，其他组处理完；阶段 2 全部完成 | 云端 Linux：testV2Reload（新）及其余 20 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过（testV2Help 发现帮助缺 F5，已补）；`p4v.py --v2 --check` OK；截图核对 AI 摘要与重读后的图。未改 1.x 文件 |
| 2026-12-14 | 阶段 2 其他组第 2 批（帮助与快捷键、资源、关于加致谢）完成；用户同意此后按助手推荐逐批做下去，不必每批说“开始” | 云端 Linux：testV2Help（新）及其余 19 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --v2 --check` OK；截图核对帮助、资源、关于。未改 1.x 文件 |
| 2026-12-14 | 阶段 2 其他组：用户按建议定 11 项（3 批）；第 1 批“设置”（常规、元素）完成 | 云端 Linux：testV2Settings（新，HOME 指向临时文件夹）及其余 18 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --v2 --check` OK；截图核对浅色 / 深色、强调色、周期表与元素编辑。未改 1.x 文件 |
| 2026-12-14 | 阶段 2 分析组第 6 批（声子色散 + k 点路径表格、VAC）完成，分析组全部处理完 | 云端 Linux：testV2Dynamics（新：弹簧模型声子与 1.x `PhononsCalculation` 一致、合成 MD 的 VAC 与 1.x 函数一致）及其余 17 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --v2 --check` OK；截图核对声子色散与振动谱。未改 1.x 文件 |
| 2026-12-14 | 阶段 2 分析组第 5 批（STM 二维）完成 | 云端 Linux：testV2Stm（新，合成 PARCHG；恒流与逐点照搬的 1.x 算法一致）及其余 16 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --v2 --check` OK；截图核对恒流与恒高图。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 分析组第 4 批（局域势、介电函数）完成 | 云端 Linux：testV2Potential（新，合成 LOCPOT 与两个介电函数）及其余 15 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --v2 --check` OK；截图核对两张图。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 分析组第 3 批（振动模式、动画、位移结构、热化学）完成 | 云端 Linux：testV2Vibrations（新）及其余 14 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；临时环境 ASE 真实 worker 通过；`p4v.py --v2 --check` OK；截图核对动画标签与热化学结果。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 分析组第 2 批（DOS、能带、投影曲线与胖能带、d 带中心）完成 | 云端 Linux：testV2Electronic（新）及其余 13 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；临时环境 pymatgen 实测 d 带中心；`p4v.py --v2 --check` OK；截图核对四种画法与 d 带页。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 分析组：用户按建议定 13 项与画图 / 图标签两项总体决定；第 1 批（画图组件、入口列表、收敛）完成 | 云端 Linux：testV2Analysis（新）及其余 12 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --v2 --check` OK；截图核对入口列表、能量与可动自由度曲线。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 输入文件组第 2 批（KPOINTS、生成计算文件夹）完成，输入文件组处理完 | 云端 Linux：testV2Input（扩充）及其余 11 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --v2 --check` OK；截图核对 KPOINTS 页。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 输入文件组：用户定 7 项；第 1 批（INCAR、POTCAR）完成 | 云端 Linux：testV2Input（新，合成赝势库与临时设置）及其余 11 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；1.x testPotcar、testIncarGenerator OK；`p4v.py --v2 --check` OK；截图核对 INCAR、POTCAR 页。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 建模组第 5 批（AI 预优化）完成，建模组 8 项处理完 | 云端 Linux：testV2Relax（新，替身脚本；另用临时 ASE 环境以 EMT 真实跑通 `bin/mlip_relax.py`）及其余 10 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --v2 --check` OK；1.x testMlipRelax OK；截图核对预优化页。MACE / UMA 未实测。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 建模组第 4 批（NEB）完成 | 云端 Linux：testV2Neb（新，替身 worker；另用临时 ASE 环境真实 IDPP 跑通）及其余 9 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下全部通过；`p4v.py --v2 --check` OK；截图核对 NEB 页。本机无 POTCAR 库，写 POTCAR 只测了缺库时的提示。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 建模组第 3 批（吸附）完成 | 云端 Linux：testV2Adsorption（新）及其余 V2 测试在 Xvfb 与 gtk4-broadwayd 下通过；`p4v.py --v2 --check` OK；截图核对吸附页。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 建模组第 2 批（体相、表面，含 MP 导入）完成 | 云端 Linux：testV2Crystal（新，替身 worker；另用临时 ASE 环境真实跑通）及其余 V2 测试在 Xvfb 与 gtk4-broadwayd 下通过；testV2Display 在 Broadway 下原本时好时坏（改动前同样），已让测试等视图尺寸稳定，5 次连跑通过；截图核对体相页、表面页。MP 未联网实测。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 建模组：用户按建议定 8 项；第 1 批（单原子、分子）完成 | 云端 Linux：testV2Model（新）及其余 6 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下通过；`p4v.py --v2 --check` OK；临时虚拟环境装 RDKit 实测 SMILES；截图核对单原子页、周期表、分子页。未改 1.x 文件 |
| 2026-12-13 | 1.0.9 修 1.x 二面角；阶段 2 结构组第 4 批（导出 PNG + 脚本）完成，结构组全部完成 | 云端 Linux：testV2Export（新）及其余 5 个 V2 测试在 Xvfb 与 gtk4-broadwayd 下通过；导出 PNG 与用 view.json 重放（进程内和真实 `command_for_*.sh`）逐字节相同；截图核对对话框和视图对比。1.0.9：testDihedral（新）、testMeasureGtk 通过 |
| 2026-12-13 | 阶段 2 结构组第 3 批（测量 / 旋转 / 移动）完成 | 云端 Linux：testV2Tools（新）、testV2Edit、testV2Display、testV2MainWindow、testV2Shell 在 Xvfb 与 gtk4-broadwayd 下通过；`p4v.py --v2 --check` OK；截图核对测量页、移动页。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 结构组第 2 批（编辑与保存）完成 | 云端 Linux：testV2Edit（新）、testV2Display、testV2MainWindow、testV2Shell 在 Xvfb 与 gtk4-broadwayd 下通过；`p4v.py --v2 --check` OK；截图核对编辑页、晶格与扩胞、轨迹步横幅、关标签询问。未改 1.x 文件 |
| 2026-12-13 | 阶段 2 结构组：用户按建议定 19 项；第 1 批（显示与选择）完成 | 云端 Linux：testV2Display（新）、testV2MainWindow、testV2Shell 在 Xvfb 与 gtk4-broadwayd 下通过；截图核对选择、帧与面板；1.x Space / 框选 / Esc 与画圈在改动前后结果和渲染像素相同（合成事件对比）；testStructureViewSelection、testWelcomeGtk、testCommunityGtk、testModernLook 通过 |
