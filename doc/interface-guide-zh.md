# p4vasp 界面操作指南

适用范围：本项目 `p4vasp-py3` 分支，截至 2026-10-17 的界面与交互。其他版本的按钮和快捷键可能不同。本文根据当前代码和更新记录整理，未在本次编写过程中重新执行全部 GUI 操作。

## 1. 启动与认识窗口

**About → Acknowledgment** 打开只读致谢表，列为 Who、QQ号、Donate、Suggestion、Date，按 Date 从早到晚排列，记录捐款支持和问题／建议贡献；没有提供的项目留空，Close 关闭。名单保存在 `data/acknowledgments.json`，本次按用户提供的信息录入。

从当前项目目录启动：

```bash
cd ~/opt/p4vasp
bash bin/p4v.sh
```

在 WSL 中运行时，需要可用的图形显示连接。程序包含两个常用窗口：

- **主窗口**：包含 Open、Show、Control、Build、INCAR 等按钮，用于打开文件、设置显示、编辑结构和生成输入文件。
- **模型窗口**：独立显示三维原子结构，鼠标旋转、Space 和 Shift 框选在这里操作。使用键盘快捷键前，先让模型窗口获得焦点。

更新 Python 界面代码后需要重启程序。涉及 C++ 结构显示功能时，需要先重新编译原生扩展；仅重新启动不会自动编译。

### macOS 窗口与输入（2026-11-03）

macOS 原生 GTK Quartz 主窗口会在启动完成时主动置前。之后仍按正常窗口焦点切换，
不持续抢占前台。GTK 输入框（包括 Models → gas phase → SMILES）与 FLTK 三维窗口
共用由 GTK 管理的 Cocoa 事件队列，避免 FLTK 轮询吞掉文字按键。
本次修复同时涉及 Python 与 C++；其他 Mac 更新源码后需执行
`bash install/install.sh --build-only`，再 `bash bin/p4v.sh`。本次维护 Mac 已重新编译。

### WSL 结构窗口鼠标大小（2026-10-29 补充）

主窗口采用 GTK，结构窗口采用 FLTK/X11。WSL 中启动三维窗口前，程序会把 GTK 光标主题和尺寸
传给本进程的原生后端；若 GTK 未提供尺寸，使用 24。已有 `XCURSOR_SIZE`、`XCURSOR_THEME` 环境设置保留。
Linux 结构窗口在显示或鼠标进入时明确使用普通箭头，不修改系统光标配置或个人配置文件。

本次包含原生代码调整，更新后需要重新编译并重启。当前维护设备已重编译；其他 Linux 副本可用
`bash install/install.sh --build-only` 后再 `bash bin/p4v.sh`。WSLg 最终合成的物理光标大小仍需实际显示确认；
不能仅凭 X11 报告的像素尺寸认定视觉问题已经解决。

### 用 ASE 打开其他结构格式（2026-11-07）

除原来的 VASP 文件外，命令行和 File／Open 现在也支持 `.xyz`、`.extxyz`、`.cif`、`.pdb`、`.mol`、`.sdf`、`.xsf`、`.traj`。例如已设置 p4v 别名后：

```bash
p4v test.xyz
p4v crystal.cif
```

也可以从仓库运行 `bash bin/p4v.sh /path/to/test.xyz`。载入后点击 **Show** 显示结构，后续可按原来的 Build／保存方式操作；不会修改原始文件或自动写出 POSCAR。

- 没有晶胞时，按笛卡尔坐标计算各方向跨度，盒长分别为 `跨度 + 20 Å`，平移后各方向最外侧原子距离两侧盒壁各 10 Å；单原子使用 20×20×20 Å 的盒子。
- 已有完整晶胞（包括 extended XYZ 的 Lattice）则保留晶胞和坐标，不再加空白。仅有一维／二维晶胞时会明确报错，请提供完整三维晶胞或无晶胞结构。
- 保留原子顺序。支持多帧的格式（如 XYZ／trajectory）读取最后一帧，不导入整条轨迹；MOL／SDF 使用 ASE 的单结构读取器。
- 这是几何结构导入：原始周期边界标志保留在导入信息中，p4vasp 的晶胞／重复显示仍沿用原有规则；键级、电荷、速度、计算结果和任意扩展属性不会完整转换为 VASP 输入。自动盒子是显示／建模起点，正式计算前需核对参数。

Linux／macOS 源码版需要可用的 ASE 环境；若缺失，在仓库目录运行下面的命令，再启动 p4vasp：

```bash
bash install/install-science.sh
```

也可通过 `P4VASP_ASE_PYTHON` 指定已有 ASE 解释器。读取在独立进程中进行，60 秒超时；File／Open 失败时保留原系统。新版 Windows 构建脚本已接入随包 ASE 读取器及格式模块，但本次未生成／核验新 Windows 包，11 月 6 日旧 EXE 尚不包含此功能。

### 频率分析入口（2026-11-07）

频率文件名可为`OUTCAR`、`OUTCAR_*`或`OUTCAR-*`（如`OUTCAR_freq`、`OUTCAR-freq`、`OUTCAR-frequency`，不区分大小写），
可用`p4v OUTCAR_freq`、File/Open或振动页的Open frequency OUTCAR打开。
仅扩展文件名识别，仍校验完整振动模式；普通优化OUTCAR不会被当作有效频率数据。


左侧新增 **Vibrations**（2026-12-11 起在 **Analysis** 页）：可打开频率计算的 OUTCAR，左侧结构、右侧波数列表，点击模式播放；虚频可用 −1～1、步长 0.1 的无量纲 Scale 生成新 POSCAR，并通过 ASE 计算谐振子／气相热力学矫正。详细数据约定、固定标记与虚频处理见[频率分析操作指南](vibrations-zh.md)。本次为源码功能，未重新打包 Windows。


#### 振动预览的鼠标导航（2026-11-17）

打开OUTCAR后，结构预览采用Show相同的主要导航手势：

| 鼠标操作 | 效果 |
|---|---|
| 左键拖动 | 旋转视角 |
| Ctrl＋左键拖动 | 绕屏幕法线旋转 |
| 中键拖动 | 平移视图 |
| 右键向右／向左拖动 | 放大／缩小，垂直拖动不改变缩放 |
| 滚轮／触控板上下滚动 | 保留振动预览原有的便捷缩放 |

播放或切换振动模式时保留视角、平移和缩放。改变Cell扩展或晶胞显示时仍重新适配视图。
这些操作只改变相机，不修改振动数据、Scale位移或导出的POSCAR；预览保持只读。
Show的Shift＋左键框选属于结构编辑功能，振动预览不增加框选，也不把该手势解释为旋转。
两个窗口仍使用不同绘图后端，光照、投影和缩放极限不要求像素完全一致。

### 空目录启动与初始结构提示

从没有vasprun.xml的目录启动时，程序正常创建New structure空白建模系统；可直接使用Models，或Open已有POSCAR。已经通过启动参数／会话打开的系统保留，不再额外追加当前目录的vasprun.xml；没有可选setup.xml时也不尝试读取。

如果实际打开的vasprun.xml本身缺少初始结构，仍会显示“no initial structure available”。这时需要核对文件是否完整、是否为目标计算文件，不能仅隐藏提示当作读取成功。

### 启动界面二维码（1.0.8）

没有打开结构时，启动界面在每日一句下方并排显示三个二维码：QQ群（p4vasp，1131610080）、公众号、大师兄科研群（VI，1140206432），下方注明名称和群号。点击二维码弹出放大窗口（与菜单栏相同，可看原图）。深色模式下二维码底色保持白色，便于扫码。打开结构后与每日一句一起从启动界面消失。图片在 `figures/`。

### 底部每日一句与运行提示

底部文字区从左侧Models按钮右边开始，与上方主内容区同宽。空闲时按本机日期离线显示每日一句与作者。首批排期为 2026-11-25 至 2029-08-20，每天一条；持续打开跨日期后会自动更新。文字可换行、选中复制，悬停可查看排期日期、出处和思考问题。没有排期的日期使用原有中英文轮换。

读取文件或计算时优先显示运行状态，进度条在文字区上方按需出现；实际错误仍显示ERROR，不会被每日刷新覆盖。程序恢复OK／空闲状态后再显示名句。排期和来源见[每日一句词库](../data/quotes/README.md)，修改后重启生效。

## 2. 主界面常用入口

| 入口 | 用途 |
| --- | --- |
| Open / File → Load system | 打开结构或计算结果 |
| Show | 显示结构及相关结构信息 |
| Control | 调整模型视角、显示复制、球半径等 |
| Build / Edit → Builder | 编辑晶格、原子坐标和选择性动力学标记 |
| INCAR / Edit → INCAR generator | 按预设和自定义参数生成 INCAR。最上面的 **Standard sections (VASP basics)** 是 VASP 基本参数，每项后列出全部 tag：Start-up（PREC、ISTART、ICHARG、GGA）、**Electronic steps**（ISPIN、ENCUT、NELM、EDIFF、LREAL、ALGO）、Ionic steps（EDIFFG、NSW、IBRION、POTIM、ISIF、ISYM）、Smearing（ISMEAR、SIGMA）；Electronic steps 和 Smearing 默认勾选（1.14.2 起），**Refresh** 恢复这一默认；要改数值（如 `ALGO = Normal`、`NELM = 200`）写在右侧 Custom parameters，自定义值优先 |
| Models | 单原子、气相、体相、表面、吸附建模和 NEB 图像插值（见 [neb-zh.md](neb-zh.md)） |
| Help（左侧最下） | 使用说明：鼠标与键盘操作、从终端打开文件、命令行工具（p4v energy 等，可一键 Copy）、bin/ 与 install/ 脚本 |
| Analysis（左侧按钮 / 顶部菜单） | 结果分析统一入口：DOS+bands、收敛、Vibrations、STM 等（见下） |
| Settings → General / Elements | General：POTCAR 库文件夹、默认球大小、晶胞线宽 Cell line width（1.14.0 起，默认 2 px）、外观主题（Light／Dark／Follow system）与强调色 Accent color（Blue、Pink、Purple、Green、Orange、Teal，改变按钮高亮、侧栏底色、工具栏图标、选中原子与 3D 背景色调；侧栏彩色方块图标不变）、图标风格 Icons（1.10.0 起：Modern 现代版为现在的图标，Classic 怀旧版为 p4vasp 原来的图片，AI chat 与 Help 两个原版没有的按钮用同风格新画的图（1.13.2）；保存后左侧栏立即更换，工具栏在页面或窗口再次打开时更换）、建议标记 Suggestion marks（1.13.0 起，默认打开：根据用户建议开发的功能旁显示 ⓘ）、界面语言 Language（English、简体中文、繁體中文、Español、हिन्दी、العربية、Français、Português、Русский、日本語、Deutsch，重启 p4vasp 后生效，阿拉伯语为自右向左布局；环境变量 `P4VASP_LANGUAGE=zh_CN`、`zh_TW`、`ja` 等或 `en` 可临时覆盖；译文在 `data/i18n/<代码>.json`）；Elements：周期表及个人元素／赝势默认设置 |
| Database → Databases／Useful tools／Useful links | 在线数据库导航、常用工具、常用链接（交流二维码见 Community 菜单） |
| File → Save system as | 保存当前系统的初始／Build 结构等内容 |

左侧 **Analysis** 按钮（2026-12-11 起取代左侧的 DOS+bands、Vibrations、STM 三个按钮）在主窗口显示分组卡片，每张卡片有简短说明和当前计算目录的文件提示（绿色 “✓ vasprun.xml found”，灰色 “Needs LOCPOT” 等），点卡片进入对应分析；缺文件的卡片仍可点击。顶部 **Analysis 菜单**列出同样的工具、同样的分组（2026-12-11 起取代原 Electronic、Convergence、Mechanics 三个菜单），熟练时可一步直达：
- 电子结构：DOS + bands、Local DOS+bands control、Local potential、Dielectric function
- 收敛：Energy convergence、Forces convergence、Selected forces convergence
- 振动与动力学：Vibrations、Phonon dispersion、VAC
- STM
- 独立窗口：View k-points、Phonon k-points path（需要系统 freeglut，Ubuntu 安装脚本已包含 `freeglut3-dev`）

原生 FLTK 的旧 “STM Window” 已从菜单移除，STM 用 Analysis → STM。

顶部 **System** 用于识别／切换当前系统。打开多个结构时，编辑和保存前先核对当前系统。

打开两个及以上结构时，左侧工具栏右边显示 **Structures** 列表，按打开顺序列出各文件（相对启动目录的路径，悬停显示完整路径），单击即切换为当前系统，与顶部 System 下拉框保持同步；拖动列表与面板之间的分隔条可调宽度。Models 和 Database 资源页隐藏 System／Selection 时，该列表一并隐藏。

左侧工具栏已经移除了 New 快捷按钮；新建功能仍在 **Edit → New**。

## 3. 打开结构

1. 点击 **Open**。
2. 进入文件所在目录，选择 POSCAR、CONTCAR 或需要读取的计算结果文件，例如 `vasprun.xml`。
3. 确认后查看顶部 System，核对打开的是目标系统。
4. 点击 **Show** 显示三维结构；新窗口会按可见原子范围自动居中并适配大小，通过 **Control** 调整显示。

只有 POSCAR 时，通常只有结构信息，不会因此获得 DOS、能带或完整轨迹。较大的计算结果可能需要解析时间。

也可以从 Finder／资源管理器把文件或文件夹直接拖到主窗口。文件按 Open 的方式打开；计算文件夹与在该目录启动 `p4v` 相同（vasprun.xml，否则 DOSCAR，结构取 POSCAR／CONTCAR），再依次为 POSCAR、CONTCAR、XDATCAR；含多个计算的文件夹（如 NEB 的 00…NN）逐个打开子文件夹。可一次拖入多个，均加入 Structures 列表；已打开的只切换不重复。

### DOS与能带文件的打开和切换

可通过 `p4v DOSCAR`、`p4v vasprun.xml`，或主界面Open／File → Load system载入文件，再点击 Analysis → DOS + bands。从其他面板切换回来会重新绘制图像；载入另一份文件后显示其当前数据。空参数启动优先读取当前目录实际存在的vasprun.xml，没有XML但有DOSCAR时读取DOSCAR；两者均无时正常建立空白建模系统。

DOSCAR按独立总DOS文件读取，可没有POSCAR／INCAR；费米能从DOSCAR头部读取，图中能量按E−E_Fermi显示，自旋上下总DOS分别显示，下通道按现有约定绘为负值。只读取头部NEDOS指定的总DOS行，不将后续投影块混入总DOS。只有DOSCAR不等于有能带／投影DOS，能带显示仍需要相应的vasprun.xml本征值与k点数据。损坏或截断的DOSCAR仍报读取失败，不生成假曲线。

图形缩放后的X／Y刻度采用自适应有效数字，避免浮点尾差显示成长小数；细微缩放时按步长增加必要精度。仅改变刻度文字，不修改能量、DOS数值或刻度位置。

## 4. 调整视角与显示

鼠标与键盘操作说明（X 标记、Space、Shift 拖框、旋转／平移／缩放、方向键移动等）在左侧 **Help** 页。2026-12-11 起结构视图上不再弹出黑色说明框。

以下鼠标操作在独立模型窗口内进行：

| 操作 | 结果 |
| --- | --- |
| 左键拖动 | 旋转结构 |
| Ctrl + 左键拖动 | 可编辑的 Cairo 结构中平移已选原子，无选择时绕屏幕法线旋转 |
| 中键拖动 | 平移视图 |
| 右键拖动 | 缩放视图 |
| Shift + 左键拖动 | 框选并反转框内原子的选择状态 |

在 Control 中可以使用 **Top、Side** 等预设视角。Side 对应沿 x 方向观察的侧视方向，选层前应结合实际晶胞朝向确认显示结果。

- **Sphere size**：改变显示球半径，不改变原子的坐标。
- **Cell replication**：显示周期复制，用于观察相邻晶胞；这不等于已经生成并保存了一个含更多原子的超胞。
- **模型上方工具栏**（1.14.0 起）：晶胞复制图标（2×2 小格子，左下一格加粗）弹出 a、b、c 三个方向的复制数（1–10）和 **1 × 1 × 1** 恢复按钮；● 球大小按钮的弹出框同时有 **Arrows size** 和 **Arrows type**（只列出当前计算有的类型，如 Forces）。这些设置与 Control 右栏双向同步。启动预览只显示单个晶胞，不提供这两项。
- **Isosurface › Downsample 与 1x1x1／2x2x2**：只影响等值面，不复制晶胞。Downsample X/Y/Z 表示沿该方向每隔 n 个电荷密度格点取一个来生成等值面；**1x1x1** 用全部格点（最精细、最慢），**2x2x2** 每个方向隔一个点取（约快 8 倍、较粗糙）。
- **晶胞线宽**：Settings › General › Structure display › **Cell line width (px)**，0.5–6 px，默认 2 px（1.14.0 之前约 1.2 px 且颜色较淡），保存后已打开的结构视图立即重绘；复制晶胞时边界更容易分辨。
- 初始、最终或轨迹步结构选项：用于切换查看的结构。查看某一帧不代表 File → Save system as 自动改为保存该帧。

## 5. 选择与取消选择原子

### 单原子：光标 + Space

将光标放到原子上，按 **Space**：未选中的原子变为选中，已选中的原子取消。选中原子周围会出现标记。

### 区域：Shift + 左键拖动

1. 先用 Side、Top 或手动旋转调整到容易区分目标区域的角度。
2. 按住 **Shift**，按住鼠标左键拖出矩形。
3. 松开鼠标，反转矩形内各原子的选择状态。

具体规则：

- 框内未选中的原子 → 选中。
- 框内已选中的原子 → 取消选中。
- 框外原子 → 保持原状态。
- 框内既有已选又有未选原子时，逐个反转，并非统一设为选中。
- 以原子中心在屏幕上的投影判断是否入框，包括后方被遮挡的原子；主动隐藏的原子不参与框选。
- 重复框同一区域会切换回来。想把新区域加入现有选择时，注意避免与已选区域重叠。

### Esc 的两种含义

| 当前状态 | 按 Esc 后 |
| --- | --- |
| 正在拖动矩形 | 取消本次框选，保留拖动前的选择 |
| 没有拖动 | 清空全部原子选择，模型窗口保持打开 |

主界面 Selection 旁的 **0** 也用于清空选择。拖动中窗口失去焦点或改变大小，会取消本次框选。

### 文本选择

Selection 支持原子序号、范围或元素名称，例如：

| 表达式 | 含义 |
| --- | --- |
| `all` | 全部原子 |
| `0 2 4` | 第 1、3、5 个原子 |
| `0-9` | 第 1 至第 10 个原子 |
| `Cu` | Cu 原子，需要结构中有正确的元素信息 |

主窗口 Selection、Build、Measure 和 Local DOS 的原子索引从 0 开始；Build 物种编号也从 0 开始。Control 中的 **Put** 将选择表达式应用到模型，**Get** 将模型中的选择读回输入框。

## 6. Build：编辑结构

### table 表格模式

- **direct**：分数坐标，以晶格矢量为基底。
- **cartesian**：笛卡尔坐标。
- 晶格输入区显示三个晶格矢量；修改数值后按 Enter 提交。
- 原子表格可编辑坐标，编辑完成后按 Enter 提交并核对模型。
- 切换坐标模式会转换表示，避免把分数坐标数值直接当作笛卡尔坐标填写。

### text 文本模式

点击 **text** 可查看／编辑 POSCAR 格式文本，点击 **table** 回到表格。

文本内容涉及标题、缩放、晶格、元素、原子数、坐标模式、坐标及可选的选择性动力学标记。当前文本编辑有尚未解决的实时解析问题：编辑过程中内容暂时不完整可能触发异常。操作前保留原文件；修改后核对原子数、元素顺序、晶格和坐标。

### Selective dynamics：设置运动自由度

开启 **Selective dynamics** 后，表格显示 SX、SY、SZ 等标记。勾选对应允许该自由度（T），不勾选对应固定（F）；其实际方向含义按 VASP 的选择性动力学规则理解，不要只凭 SX/SY/SZ 标签判断为屏幕方向。

这里有一组容易混淆的按钮：

| Build 按钮 | 当前作用 |
| --- | --- |
| Select | 将当前选中原子的三个选择性动力学标记设为 T T T |
| Unselect | 将当前选中原子的三个标记设为 F F F |
| Remove | 删除当前选择的原子 |

**Build 的 Unselect 不是清空鼠标选择。** 想清空选择，用模型窗口中的 Esc 或主界面的 0。

其他常用操作：

- **New Specie**：新增元素分组。
- **New Atom**：向指定分组增加原子，之后检查其元素和坐标。
- **To unit cell / Centered unit cell**：调整原子在周期晶胞中的表示。
- **Remove duplicate**：清理重复原子；执行前保存副本，执行后核对原子数。

## 7. 移动和复制原子

打开 **Edit → Move atoms**：

1. 在 Group 中核对目标原子，必要时用该面板的 Get 读取当前选择。
2. 在 Vector 中填写平移向量三个分量。当前实现按笛卡尔坐标进行平移，不是分数坐标位移。
3. **Move** 移动目标原子；**Copy** 保留原原子，并生成平移后的副本。
4. 在 Build 中核对坐标、元素和原子总数。

如果结构已启用选择性动力学，新复制原子默认采用 **T T T**，原有原子的标记保持不变。需要固定新原子时，再单独设置。

### 结构窗口原子统计与 Delete 删除（2026-11-01）

普通 **Show** 和启动结构预览的底栏显示当前结构的元素计数。选中原子后，`Selected` 按元素列出当前结构的零起始原子行索引，例如 `Selected: Cu: 34, 35 | Cr: 41`。每组按索引升序排列，选中同一原子的多个周期副本只列一次，无选择时显示 `Selected: 0`。专用 OpenGL 视图仍显示选中数量。

在初始／Build 结构窗口选好原子，直接按 **Delete** 删除选中原子，不弹确认框。选择同一原子的多个周期副本只删除原结构原子一次，删除后清空选择并刷新关联面板。无选择或带 Ctrl／Alt／Shift 等修饰键时不执行该快捷删除；最终结构、轨迹、原胞、STM 和气相预览保持只读。

Build 原有删除按钮保持不变。键盘删除保留晶胞、坐标模式／比例和剩余原子的选择性动力学标记；改变的是内存中的初始结构，需按原保存流程保存 POSCAR。连续排队的旧原子数快照不会再次误删其他原子。

本功能修改原生窗口代码，当前 Linux checkout 已重新编译，重启后使用；其他源码副本更新后需要重新编译，不能只同步 Python 文件。

### 按当前视角用方向键移动（2026-10-31 新增）

原来的向量 Move／Copy 操作继续保留。还可以直接在模型窗口操作：

1. 显示初始／Build 结构，选中要移动的原子。
2. 用鼠标把模型转到合适角度，让模型窗口获得键盘焦点。
3. 按 **←／→** 沿屏幕水平移动，按 **↑／↓** 沿屏幕竖直移动。旋转视角后，移动方向随当前相机改变。

无需先打开 Move 面板。默认每次 **0.1 Å**，按实际长度计算，不随缩放改变。
需要调整时，打开 **Edit → Move atoms**，修改 **Arrow-key step (Å)**；该步长在本次程序会话中共享，
不会改变原来的 Vector。普通方向键用于平移，Shift 组合用于下述旋转。

在启动结构、Build 或显示初始结构的 Cairo Show 中，选中一个或多个原子后，按住 **Ctrl**，在模型区按住左键拖动。选中的原子沿屏幕平面一起移动，松开左键提交为一次编辑，可用 **Ctrl+Z** 撤销。拖动中按 **Esc** 可取消。

选中同一原子的多个周期副本时，原胞原子只移动一次，显示副本一起更新。移动保留坐标表示、晶胞、
比例因子和原有选择性动力学标记；修改写回该窗口所属系统的初始结构，可在 Build 核对并通过原保存流程保存。
最终结构、轨迹、原胞及 STM 视图不执行此编辑，需先切回初始结构。模型相机和原子选择保持不变。

本次包含原生代码和绑定更新，其他 checkout 需重新编译后重启；本机 Linux 已重编译。
Windows 打包仍按此前要求暂停，已有便携 EXE 不自动获得此功能。

### Shift＋方向键：绕所选原子质心旋转（2026-10-31）

选中原子并调整观察角度后，在模型窗口按 **Shift＋方向键**，每次旋转 **5°**：

| 快捷键 | 当前视角下的旋转轴与角度 |
| --- | --- |
| Shift＋↑ | 穿过质心、平行屏幕水平 X 轴，−5° |
| Shift＋↓ | 同一 X 轴，＋5° |
| Shift＋← | 穿过质心、平行屏幕竖直 Y 轴，−5° |
| Shift＋→ | 同一 Y 轴，＋5° |

角度采用右手规则，轴随观察角度变化；不是固定晶格轴。原 Rotate atoms 面板的旋转约定不变。
每次按键重新按原子质量计算质心（质量加权，非几何中心），状态栏显示本次质心坐标，单位 Å。
优先用结构中的有效质量，缺失时查项目元素表；质量不可用时提示并保留原结构，不用等质量假设代替。

所选原子刚体旋转，质心和内部距离保持不变，未选原子不动。单个原子绕自身质心旋转时位置不变。
沿用初始／Build 结构限定、原坐标和选择性动力学标记保留，以及相机不动的规则。
重复选中的周期副本按原胞编号去重；质心使用原胞当前坐标，不自动按周期最短距离重构跨边界分子。
角度固定为 5°，Move 面板的 Arrow-key step 只调整普通方向键的平移距离。

## 8. 旋转操作：选择旋转轴与旋转中心

### 先区分：转动视角，还是改变原子坐标

- **仅换一个观察方向**：在模型窗口左键拖动，或使用 Top、Side 等按钮。这不会改变 POSCAR 中的原子坐标。
- **实际转动分子或某组原子**：打开 **Edit → Rotate atoms**。该功能修改初始／Build 结构中指定原子的坐标，保存后会体现在 POSCAR 中；晶格矢量不会随之一起旋转。

因此，想绕指定的 X、Y、Z、晶格方向或某根键旋转原子时，应使用 Rotate atoms，而不是鼠标拖动视图。

### 面板各项的含义

| 控件 | 含义与用法 |
| --- | --- |
| Rotate group | 实际要旋转的原子，例如 `1-12`；只修改这个列表中的原子 |
| Get group | 将当前模型选择写入 Rotate group，同时把 Center 设为该选择中的第一个原子位置 |
| Center | 旋转轴经过的一点，填写三个笛卡尔坐标分量 |
| Second point | 旋转轴上的另一点，用于通过两点计算方向 |
| Axis | 实际使用的旋转轴方向向量，三个笛卡尔分量；不要求长度为 1，但不能为零向量 |
| X / Y / Z | 将 Axis 设为 `(1,0,0)`、`(0,1,0)` 或 `(0,0,1)` |
| a1 / a2 / a3 | 将 Axis 设为当前结构对应的晶格矢量方向 |
| Angle | 旋转角度，单位为度，例如 `30`、`90`、`-30` |
| Rotate | 按当前参数执行一次旋转 |

**旋转轴是一条“通过 Center、沿 Axis 方向”的直线。** 只点 Z 并不意味着一定绕全局原点的 Z 轴：如果 Center 是某个原子的位置，就绕经过该原子、平行于 Z 的直线旋转。

### 方法一：绕 X、Y、Z 或晶格方向旋转

1. 选中需要旋转的原子，打开 **Edit → Rotate atoms**。
2. 点击 **Get group**，核对 Rotate group 的原子列表。
3. 设置 **Center**：可以填写坐标，也可以使用 Center 行的辅助按钮。
4. 最后点击 **X、Y、Z** 或 **a1、a2、a3** 设置方向，检查 Axis 的三个分量。
5. 填写 Angle，然后点击 **Rotate** 一次。
6. 在模型和 Build 中核对位置，再保存结构。

X/Y/Z 是笛卡尔坐标轴，a1/a2/a3 是晶格方向；在斜晶胞中它们一般不重合。它们都不是屏幕的水平／竖直方向，转动观察视角不会改变其物理方向。

建议先设置 Center，再点方向按钮：编辑 Center 或 Second point 并按 Enter，会按“两点之差”重新计算 Axis，可能覆盖之前选好的 X/Y/Z 方向。

### 旋转中心怎样选

Center 行的按钮依据 **Rotate group 中的原子列表**计算：

- **1st**：列表中第一个原子的位置，适合固定某个连接点。
- **last**：列表中最后一个原子的位置。
- **AVG**：所列原子坐标的算术平均值，即几何中心。
- **CMS**：按质量加权的质心，需要有效的元素／质量信息；无法计算时程序会尝试退回几何中心。

先确保 Rotate group 有有效原子，再用这些按钮。几何中心和质心不一定相同。跨越周期边界的分子还应先检查坐标是否连续，避免平均位置落在意外的位置。

**Get group 会重设 Center，但不会保证同步重算 Axis。** 每次重新 Get group 后，都应重新核对中心和轴方向。

### 方法二：用两个点定义旋转轴，例如绕一根键旋转

设轴上的两点为 A 和 B：

```text
Center       = A
Second point = B
Axis         = B − A
```

例如 A 为 `(2,3,4)`，B 为 `(2,3,6)`，则 Axis 为 `(0,0,2)`，即通过 A、沿正 Z 方向的轴。A 和 B 不能相同。

操作步骤：

1. 将需要旋转的分子／片段写入 **Rotate group**。
2. 从 Build 的笛卡尔坐标中读取 A、B 的位置，分别填写 Center 和 Second point。
3. 在 Center 或 Second point 的输入框中按 Enter，计算 Axis，并核对结果。
4. 输入角度，点击 Rotate。

也可以利用 Second point 行的 **1st、last、AVG、CMS** 从模型当前选择中取点。注意两行按钮的数据来源不同：**Center 行读取 Rotate group，Second point 行读取当前全局选择**。设置好目标分组后，可以重新选择 B 原子并点击 Second point 的 1st；此时不要再点 Get group，否则旋转对象也会被改成 B。

轴上的原子理论上保持原位；框选或输入列表中没有包含的其他原子也不会旋转。程序不会自动沿化学键识别“这一侧的整个分子”，需要自行把目标片段完整列入 Rotate group。

### 角度方向与连续操作

当前实现使用的正角方向与常用的右手正角约定相反。例如：Center 为 `(0,0,0)`，Axis 为正 Z，原子从 `(1,0,0)` 出发，输入 **+90°** 后转到约 `(0,-1,0)`；输入 **−90°** 则转到约 `(0,1,0)`。将 Axis 反向也会反转旋转方向。需要精确定向时，先用小角度检查结果。

**在 Angle 输入框按 Enter 会立即执行旋转。** 不要按 Enter 后又点 Rotate，除非希望再转一次。每次执行都是在当前坐标基础上继续旋转，不是设置一个绝对角度。

输入相反角度可以在中心、轴和目标分组保持不变时反向转回，但不等同于通用撤销功能。复杂编辑前先另存结构副本。

### 示例：让一个分子绕自身中心、平行于 Z 的轴转动 30°

1. 在模型中选中整个分子。
2. 打开 Rotate atoms，点 Get group。
3. 在 Center 行点击 **AVG**，将几何中心作为轴上的点。
4. 点击 **Z**，确认 Axis 是 `(0,0,1)`。
5. 在 Angle 填写 `30`，不按 Enter，再点击 Rotate 一次。
6. 检查分子朝向；若想相反方向，使用负角度。保存为新文件名并核对。

本节依据 `RotateApplet.py` 与 `rotateapplet.glade` 的现有实现编写；此次仅更新说明，未修改旋转功能或重新执行其完整 GUI 测试。

## 9. 测量距离、角度和二面角

从主窗口选择 **Structure → Measure**。左边直接使用 Show 的模型和工具栏，保留当前帧、视角、缩放、平移、显示设置及原子选择，右边显示测量表。可拖动中间分隔线调整宽度，也可在左侧用 Space 继续选取，表格会同步更新。点击 **Back to model** 回到全宽 Show。右侧 **Z-matrix** 显示距离、角度和二面角，**distances** 显示两两距离。表格的原子索引从 0 开始，括号内是周期平移量。

- 两个原子：关注距离。
- 三个原子：可查看角度。
- 四个原子：可查看二面角。

需要明确测量顺序时，先按 Esc 清空选择，再用 Space 逐个选择。点 **Back to model** 返回普通结构预览并保留选择。测量视图只读。

## 10. INCAR 生成与保存

1. 点击 **INCAR**。面板初始不勾选预设。
2. 在 Functional、Correction、Model、System、Tasks 等区域选择所需项目。
3. 查看 **INCAR preview**。
4. 在 **Custom parameters** 中按“一行一个 `TAG = value`”修改参数；自定义值覆盖预设。
5. 点击 **Save INCAR…**，填写 Filename 和 Folder；使用 **Browse…** 选择目录。
6. 已有同名文件时确认是否覆盖。

例如：

```text
ENCUT = 520
ISPIN = 2
MAGMOM = 4*5.0 8*0.0
```

上述值只是输入格式示例，应按实际结构和计算目的设置，MAGMOM 的原子数和顺序必须与结构对应。

- **Refresh 会清空预设选择、标准区选择和自定义参数**，不是仅刷新预览。
- MAGMOM 是独立选项，选中 ISPIN 不会自动选中 MAGMOM。
- 预设和元素默认值配置位于 `data/incar/presets.json`；修改后重新打开面板加载。
- **当前代码自动生成 MAGMOM 时仍把各元素分组磁矩设为零**。如需其他初始磁矩，显式填写 Custom parameters。不要仅凭面板中关于 presets.json 的简短提示判断实际磁矩。
- DFT+U 辅助参数依据初始／Build 结构的元素信息及配置生成，保存前检查元素顺序和 U/J 参数。
- 生成器负责输出文件，不会启动 VASP 计算。

## 11. 保存 POSCAR：核对目标与保存对象

使用 **File → Save system as**：

1. 确认顶部当前 System 正确。
2. 真正进入目标目录，核对路径，而不只看文件名输入框中的 POSCAR。
3. 填写 `POSCAR` 或新的文件名，例如 `POSCAR_edit`。
4. 点击 OK 后，检查目标文件的内容和修改时间；必要时重新打开保存后的文件确认。

当前保存处理写的是系统的 **INITIAL_STRUCTURE（初始／Build 结构）**，并非自动导出模型窗口当前显示的最终结构或某个轨迹帧。

保存处理如果收到目录路径，还可能尝试写入 INCAR、KPOINTS、DESCRIPTION 等系统文件。只保存结构时，应明确指定完整的目标文件路径。

**尚未确认的覆盖问题：** 曾报告保存到另一个已有 POSCAR 的目录时，文件看似没有覆盖。临时文件测试能够正常覆盖，尚未复现用户的实际失败路径，因此不能认定已修好或已经找到原因。当前写入错误可能关闭对话框，并提示检查已禁用的日志文件。重要编辑可先另存为新文件名并核对；再次出现问题时，记录目标完整路径、点击过程、提示和文件前后内容。

INCAR 专用保存窗口的覆盖确认，不代表 POSCAR 的 Save system as 使用相同的保存逻辑。

## 12. 示例：选中并固定底层原子

1. Open 打开结构，Show 显示模型。
2. Control 切换到 Side，调整缩放与角度，使层间关系清楚。
3. 在模型窗口按 Esc 清空原有选择。
4. Shift + 左键框住底层原子；观察选中标记。
5. 多选或少选时，用 Space 修正单个原子；也可再次框选一个区域来反转该区域。
6. 打开 Build，启用 Selective dynamics，对当前选中的底层原子点击 **Unselect**，设置为 F F F。
7. 检查其他原子的标记是否符合预期；不要假定它们已自动全部设为 T。
8. 另存为 `POSCAR_fixed`，重新打开并核对标记后再用于计算。

## 13. 常见误区速查

| 现象／疑问 | 应检查的内容 |
| --- | --- |
| 第二次框选后原子反而不选了 | 这是切换逻辑，重复入框会反转状态 |
| 后面的原子也被选中 | 框选按屏幕投影判断，包含遮挡原子；先调整视角 |
| 想清空选择却固定了原子 | Build 的 Unselect 设置 F F F；清空用 Esc 或 0 |
| 看到了多份晶胞，保存后原子数未增加 | Cell replication 是显示复制，不是构建超胞 |
| 保存的结构不是当前显示的那一帧 | Save system as 保存 INITIAL_STRUCTURE |
| 点 Refresh 后自定义 INCAR 参数没了 | Refresh 的设计就是清空并重置 |
| 找不到新生成的 p4vasp.log | 自动文件日志已经禁用；先查看界面和启动终端信息 |
| 更新后快捷键仍旧不对 | 确认原生扩展已编译，并完全重启当前 checkout 的程序 |

相关资料：[更新记录](../agent/update_history/)、[维护记忆](../agent/memory.md)、[GTK3 架构与验证说明](GTK3-migration.md)、[INCAR 生成器说明](../data/incar/README.md)。旧文档与当前实现不一致时，以当前代码和较新的更新记录为准。

## 按当前模型视角导出透明图片

在结构窗口用鼠标调整角度、缩放和位置后，打开 **Control** 面板，点击相机图标 **Export PNG+Script**。导出面板提供预览、模型、材质、图片宽度、质量和亮度；默认宽度 800 px，哑光、透明背景。球体大小基于元素库共价半径，缺失时使用显示半径。

点击 **Export PNG+Script** 选择保存位置即可。无需再选择 Top/Side 或填写旋转角度；导出读取当前窗口的旋转、平移和缩放，并保持窗口宽高比。打开面板后若继续调整视角，可用 **Refresh preview** 刷新；保存始终使用最新视角。

当前显示的结构帧、隐藏原子和晶胞复制会被保留；箭头、等值面和选中标记暂不导出。图片默认采用 studio 表面光照和逐像素深度渲染，并非窗口截图。交互建模继续采用轻量显示，只有预览/导出才调用精细渲染；预览降低分辨率和采样，保存使用所选质量。详见 [导出指南](render-cli.md)。

### 保存当前角度的复现命令

每次导出 PNG 都同时保存重放脚本、视图预设及结构快照。图片保存后，点击 **Copy command**，下次可在终端直接运行，复现同一视角和渲染设置，无需重新打开 GUI。

PNG 旁会保存 `.POSCAR` 几何快照、`.view.json` 配置和 `command_for_图片名.sh` 命令脚本。批量导出时替换命令中的输入结构和输出图片，保留 `--preset` 配置。其他结构应使用一致的坐标方向与位置；隐藏原子通过编号重放，需要相同的原子顺序。详见 [批量导出指南](render-cli.md)。

### 初始居中与 Home

新建或重新打开结构窗口、切换到新的数据系统时，按可见原子球体的范围自动居中并缩放，保留少量边距。晶胞真空层不参与确定原子模型中心；原子坐标不变。

Top/Side 等视图与缩放围绕模型中心进行。手动旋转后，普通结构刷新或轨迹换帧不会自动重置相机；需要重新居中适配时，点击 Control 的 **Home**。Home 同时恢复默认朝向。

本次包含原生接口更新。此电脑已重编译；其他电脑更新代码后需运行 `bash install/install.sh --build-only` 并重启。

## 数据库导航与内部资料编辑

左侧 **Models** 打开模型与元素资料；顶部菜单 **Database** 下有 Databases、Useful tools、Useful links 三项，各自打开一页。两页均隐藏顶部 System／Selection，切回 Build 等结构编辑面板恢复。
**Databases** 提供 23 个网站（包括 NIST-JANAF、剑桥团簇数据库、VTST Tools、ASE、Pymatgen 和 RDKit），按四列排列并自动换行，点击后在网格下方显示网址并自动复制到剪贴板，用户可粘贴到浏览器；剪贴板不可用时选中网址按 Ctrl+C 手动复制。悬停查看用途与网址；卡片只显示数据库名称，不重复显示缩写。
顶部 **Settings** 菜单直接列出 **General** 和 **Elements** 两项，分别打开同一设置窗口（标题 Settings）的对应页。General 设置 POTCAR 库文件夹（留空或点 Auto 时自动在 `database/` 中查找，下方显示实际使用的库、版本和赝势数，不可用的文件夹不保存）和结构视图默认球大小（0.5–5×，默认 2.0×，新打开的预览、Show、Control 使用；Sphere 滑块仍调整当前视图），以及 Materials Project API key（供 Models → bulk 导入，见[体相指南](ase-bulk-zh.md)；key 单独存于仅本人可读的 `~/.p4vasp/mp_api_key`，Show 可显示明文）。个人设置存于 `~/.p4vasp/resources`，Git 更新不覆盖。Elements 页以周期表显示 H 到 Og 共 118 个元素，镧系/锕系分行显示。元素格颜色来自默认资料及已保存的个人覆盖；缺少颜色时仅用中性灰显示，不补写参考值。点击元素打开属性窗口：质量 (u)、显示半径 (Å)、RGB (0–255)、Magmom (μB)、U/J (eV)，元素符号及原子序数只读。可通过颜色选择器或RGB输入修改颜色，点击窗口中的 **Save** 保存并立即更新元素格颜色；Cancel或关闭窗口放弃本次修改。周期表随面板大小自动调整格子与字体，初次打开、缩放和最大化/还原时均完整显示；窗口很小时文字也会变小，可悬停查看元素信息。

补充数据参考 ASE 3.29.0：质量、范德华显示半径、Jmol 颜色及共价半径；已有 36 元素设置原值保留。目前质量 118 项、显示半径 62 项、颜色 109 套。没有的数据留空，空白不等于零，可自行补填或清空；RGB 为 0–255 整数。radii 为显示半径，共价半径单独保留，不混作同一字段。

个人修改保存到 `~/.p4vasp/resources/periodic.json`（质量、半径和颜色）以及 `~/.p4vasp/resources/incar.json`（Magmom／U／J），不再改仓库默认文件，因此 `git pull` 或替换程序不会覆盖。只保存与程序默认值不同的字段，未修改的字段仍跟随新版默认值。备份在 `~/.p4vasp/backups/`。点击元素修改后在弹窗点Save，然后重启应用到结构默认值；Reload重新读取已保存设置。保存有校验、外部修改检查和第二文件失败回滚。明确保存的字段优先于旧的个人／当前目录 `atomtypes.xml`；半径用于显示球体，共价半径仍用于成键，H 的已有显示倍率继续保留。恢复某一项可填回当前程序默认值并保存；恢复全部可退出程序后备份并移走上述两个个人文件。旧版已经丢失的修改无法自动恢复，可从原有备份找回；仍在旧程序文件中的修改不会被本次代码主动清除。

运行时为未知半径／颜色使用绘图回退，但不填回表格；未知质量不能用于质量中心计算。详细来源、同位素质量说明、回退行为、覆盖优先级及恢复方法见 [数据库资料说明](../data/resources/README.md)。修改资料不自动重写当前计算输入。

### 模型库框架

从左侧 **Models** 打开模型库。此页也隐藏 System／Selection，切回编辑面板恢复。顶部横向排列五个标签页，与其他标签页样式一致：
**single atom**、**gas phase**、**bulk**、**surface**、**adsorption**。点击切换，默认打开 single atom；gas phase 支持本地分子库与SMILES，bulk使用ASE生成体相，surface使用ASE生成金属模板或按输入晶胞切面。
Models 独立为左侧按钮，Database 菜单为 Databases、Useful tools、Useful links（2026-12-11 起）；元素资料表通过顶部 Settings → Elements 独立打开，Commit 快捷入口已移除。
首次打开Models只创建默认单原子页；气相、bulk、surface 和 adsorption 在首次点击对应标签时创建，之后复用，切换标签保留建模输入；元素资料改由 Settings 独立窗口编辑。气相页再次进入时仍刷新本地XYZ文件列表；首次进入不重复扫描。首次访问各页仍需完成该页自身加载，不代表全部计算在后台执行。

### 单原子输入生成

1. 打开 **Models → single atom**。周期表包含 118 个元素，格子与字号自动适应面板大小，无需最大化或滚动即可完整显示；点击后高亮并弹出中性原子参考与计算设置窗口，显示电子组态/基态能级/S和多重度；可设Charge、ISPIN、MAGMOM、可选NUPDOWN、POTCAR ZVAL及盒子，查看INCAR preview后点击弹窗Generate inputs。
2. 接着在目录弹窗中填写 **Folder name**（新文件夹名称）及 **Save in**（保存的父目录，可 Browse 选择），再点 **Generate inputs**。默认名称为 `Fe_single_atom` 等；可以改名。页面底部不再显示默认 INCAR 参数提示，生成成功后仍显示输出路径。
3. 新目录中生成 `INCAR`、`KPOINTS`、`POSCAR`。同名目录已存在时不会覆盖，需另选名称；取消不生成文件。状态栏显示实际输出路径。

POSCAR 为 13×14×15 Å 正交晶胞，只有所选的一个原子，Direct 坐标 `(0.5, 0.5, 0.5)`，对应笛卡尔 `(6.5, 7, 7.5)` Å。KPOINTS 为 Γ 中心的 `1 1 1` 网格、零偏移。

INCAR 复用当前 **INCAR generator** 的全部 Standard 基础预设，覆盖 `ISPIN=2`、`ALGO=ALL`、`NELM=500`，不输出 `MAGMOM`，不自动套用元素磁矩或 U/J。SYSTEM 标注所选元素；其他参数按当前基础预设保留，不自动启用额外 Task。生成时读取程序预设及上述个人覆盖值，不依赖外部 in.py。界面选择不会修改当前加载的结构、元素资料或 INCAR 预设；这里只生成上述三个文件。

详细参考来源、自旋含义、带电模板及导出流程见[单原子设置说明](single-atom-zh.md)。

### ASE体相建模

在 **Models → bulk** 选择化学式和晶体原型，填写晶格参数、晶胞形式与超胞重复数，点击 **Build bulk**。完成后可查看原子数／晶胞／体积，使用 **Preview 3D** 预览，或 **Save POSCAR** 将 `POSCAR`、独立 Python 脚本 `rebuild_bulk.py` 和含 `p4v bulk` 命令的 `rebuild_bulk.sh` 写入新文件夹。保存后Open打开POSCAR可继续编辑。

首次使用在项目目录执行 `bash install/install-science.sh`；当前维护设备已安装独立ASE环境。参数变化后必须重新生成；surface首版现可切面、加真空、固定底层并保存。详细范围、示例、晶胞选择和限制见 [ASE体相建模说明](ase-bulk-zh.md)。本轮未更新Windows便携包。

### 气相 XYZ 本地分子库

把单构型 `.xyz` 文件放到仓库的 **`data/models/gas_phase/`**，然后打开 **Models → gas phase**。进入页面会自动扫描，页面已打开时点击 **Refresh**。**Open library folder** 可打开实际目录；页面也显示其完整路径。内置 water、oxygen_triplet 两个格式示例，可复制后修改。

统一格式示例：

```xyz
3
name="Water" charge=0 multiplicity=1 units=angstrom
O   0.000000   0.000000   0.000000
H   0.758602   0.000000   0.504284
H  -0.758602   0.000000   0.504284
```

每个文件只放一个构型，坐标为 Å 单位笛卡尔坐标。电荷／多重度缺失时不猜值，需在界面填写；错误文件显示文件名和行号，不阻止其他文件。盐、多片段、金属配合物均可按此格式提交全部原子坐标，程序不加氢、不重新摆放片段或重建配位。

选择分子后核对 **Charge、Multiplicity、Lx／Ly／Lz**，点击 **Preview 3D** 查看独立三维预览。气相预览采用 0.5 倍共价半径的球棍样式，避免范德华球遮挡；不修改全局元素半径或输出坐标。预览不替换当前加载系统或修改其选择；显示的键只是距离推断，不能代替输入中未保存的配位／键级资料。晶胞默认至少 13×14×15 Å，且每边留至少 6 Å 的包围盒边距，可自行调整。

点击 **Generate inputs**，填写新文件夹名称与父目录，生成 INCAR、Gamma 1×1×1 KPOINTS、按元素分组且整体居中的 POSCAR。保留原子间距离，不改源文件，不覆盖既有目录；源文件几何或元数据已变化时要求刷新后重新确认。

INCAR 以内部 Standard 预设为基础，设置 `ISPIN=2`、`ISMEAR=0`、`SIGMA=0.01`、`NUPDOWN=multiplicity−1`，不设置 MAGMOM；其他基础参数保留。界面只填写 **Charge**（如 -1、+1、0），不再输入 NELECT，也不要求已有 POTCAR。中性体系不写 NELECT；带电 INCAR 写入 `NELECT = SET_AFTER_POTCAR` 和公式注释，保存后需按实际 POTCAR 的 ZVAL 总和减 Charge 补成数值才能运行。Charge=-1 加一个电子，+1 减一个电子；程序不猜电子数。保存弹窗及成功状态均提醒待补全。NUPDOWN 固定自旋电子数差，不保证得到特定自旋本征态／基态。赝势、带电气相有限尺寸修正和收敛性仍需核对，生成文件不等于完成计算。

格式、缺失值、保存及参数细节见 [本地分子库说明](../data/models/gas_phase/README.md)。名称查询尚未加入；SMILES 三维生成见下节。

### SMILES 生成与初步优化

在 gas phase 的 **SMILES** 栏输入例如 `CCO`，点击 **Build 3D + optimize**。生成时补氢，用 ETKDGv3 生成候选、MMFF94s／UFF 初步优化并选已收敛候选中力场能量最低的一份，自动打开三维预览。列表显示 `[SMILES]`；随后继续用 Preview 3D／Generate inputs，输出文件沿用现有气相流程。

Build 3D 的计算Charge默认0，Multiplicity默认1；留空时也使用0/1，用户可修改，重新构建保留已填值。这是可编辑的计算初值，不由RDKit推断自旋，也不自动用SMILES形式电荷覆盖用户设置。结构只是力场初始几何，不是 DFT 结果；盐、多片段及金属等继续导入 XYZ。生成结构只暂存当前页面，离开 Models 前需导出 POSCAR；不会自动写入原 XYZ 库。

本机可选依赖已装入独立 `.venv-science`；其他设备需执行 `bash install/install-science.sh`，或设置 P4VASP_SMILES_PYTHON 指向装有 RDKit 的 Python。生成任务可取消、60 秒超时终止，不启动常驻计算进程。完整方法、支持范围、依赖与测试说明见 [SMILES 气相建模](smiles-gas-phase-zh.md)。

### Useful tools／Useful links

顶部 **Database** 菜单有三项：Databases、Useful tools、Useful links，各自打开一页（不再是一个带标签页的 Resources 页）；General 和 Elements 设置位于顶部 Settings 菜单。Useful tools 包含 [ASE](https://docs.ase-lib.org/)、[Pymatgen](https://pymatgen.org/)、[phonopy](https://phonopy.github.io/phonopy/) 和 [Cantera](https://cantera.org/)；Useful links 包含 [VASPwiki](https://vasp.at/wiki/Main_page) 和[大师兄网站](https://www.bigbrosci.com/zh-cn/latest/)。点击卡片后，下方显示网址并自动复制到剪贴板，与 Databases 相同；剪贴板不可用时可选中网址按 Ctrl+C。

## 关于与贡献署名

About → About p4vasp 分别列出原作者 Orest Dubay、Python 2→3 移植的主要贡献者 Bigbrosci／Whitehare2023，以及 p4vasp-py3 后续维护与新功能开发者 Bigbrosci。保留原版权、既有GPL许可及无担保声明；详见 [版权与贡献说明](../AUTHORS.md)。关于窗口内容可选中复制、滚动，较长路径也会折行。

### 建议标记 ⓘ（1.13.0）

根据用户建议开发的功能旁有一个蓝色小圆圈 ⓘ，鼠标停在上面会显示“根据 XXX 的建议开发（日期）：建议内容”。目前有：更新窗口（龙龙龙）、About p4vasp 中的 Windows 安装包一行（wikidog）、Analysis 页的 DOS + bands 卡片（岁月静好）、启动界面每日名言（wikidog）、Settings › General › Icons（钢琴的独奏）、Settings › General › Language（岁月静好）。只显示昵称，不显示 QQ 号。Settings › General › Suggestion marks 可以关掉。数据在 `data/acknowledgments.json`：一条建议的 `features` 写对应功能（`update_check`、`windows_package`、`dos_plot`、`english_quotes`、`classic_icons`、`language`，说明见 `lib/p4vasp/suggestions.py`），About › Acknowledgment 也列出全部赞赏与建议。

### 检查更新（About 菜单，1.6.0）

p4vasp 每天一次（启动几秒后）在 GitHub 查最新版本 tag。有新版本时菜单栏最右侧出现带红点的 **更新 X.Y.Z**，并弹出窗口显示更新内容；同一版本只自动弹一次，之后点该菜单项再打开。按钮：**立即更新**（Git 源码安装：只快进地拉取 p4vasp-py3 分支，完成后点 **重启 p4vasp**；原生部分有改动时会给出需要先运行的命令；Windows 安装包：下载新版本 ZIP 并显示进度、校验 SHA-256、解压到程序文件夹旁边，完成后点 **重启 p4vasp**，程序关闭、新版本替换原文件夹并自动打开，旧版本保留为 `<文件夹>.previous-<旧版本>`；失败时说明原因并提供 **打开下载页面**；其他安装方式打开下载页）、**稍后**、**跳过此版本**、**立即检查**。窗口底部可关闭“自动检查新版本（每天一次）”。Windows 安装包只提示 GitHub Release 已附 Windows ZIP 的版本。**About → 检查更新…** 随时打开此窗口。设置保存在 `~/.p4vasp/update.json`。

### Community（About 右侧的菜单）

顶部菜单栏 About 右侧是 **Community** 菜单（2026-12-15 起从 About 中移出）：**QQ群**、**微信群** 点击后直接弹出对应二维码（QQ群 并排显示 p4vasp 群 1131610080、大师兄科研群-VI 1140206432 和大师兄科研群-I 217821116，各带“复制群号”；微信群为作者微信），**All QR codes** 显示全部二维码。Community 右侧的 **公众号** 直接弹出微信公众号二维码。最右侧 **使用教程** 弹出作者网站链接 www.bigbrosci.com 和 www.bigbrosci.cn（国内访问），点击用默认浏览器打开 p4vasp 使用教程。打开 **Community → All QR codes**（2026-12-11 前位于 Database → Resources → Help and Support，2026-12-15 前位于 About → Community），可查看p4vasp QQ群、大师兄科研群-VI、大师兄科研群-I、微信和微信公众号二维码。点击二维码打开大图，可选择适应窗口、100%、缩放或查看原图；大图可滚动，关闭按钮在底部。QQ群号1131610080可直接复制，微信显示的是昵称BigBroSci。

Linux/Windows 使用程序自带的开源中文字体，仅在本程序内加载；macOS 使用系统中文字体，避免调用不兼容的 Fontconfig 后端。无需手动安装字体。图片在 `figures/`，更换方法见该目录 README。图片来源为维护者提供，手机扫码及二维码有效期需实际确认。

### 可选建模依赖的安装提示

Models → bulk 和 gas phase 底部分别提供ASE、RDKit安装命令，使用当前项目完整路径；可直接选中复制或点击Copy command，再粘贴到终端运行。窗口较矮时向下滚动。不自动执行安装，也不替换当前GTK解释器；Windows冻结包没有相应安装器时只显示说明。

## 频率晶胞与显示重复（2026-11-07）

Vibrations预览下方新增Cell及X/Y/Z加减控件：Cell显示晶胞线，三个数值沿晶胞基矢设置1～5次显示重复；斜晶胞同样支持，最多12000个显示原子。跨边界的分子可通过相邻晶胞副本查看连接，副本播放相同模式位移。

重复和晶胞内映射仅用于显示；热化学、Scale及导出POSCAR继续使用原始体系，不能把显示扩展当成已生成计算超胞。完整用法见[频率分析指南](vibrations-zh.md)。Show与频率默认使用相同的元素颜色、共价球半径比例和成键样式；Show的原生球体细分提高至32，需要在目标设备重编译原生扩展，本机Linux已完成。Structure Control的大小调整仍可使用，原元素表参考半径不改写。

## Show 细线与抗锯齿（2026-11-08）

Show使用与频率预览相同的1像素晶胞细线，并增加线条透明覆盖抗锯齿；显卡支持时原生窗口启用多重采样，不支持则回退。柔和光照减少球体暗面和尖锐高光，原有选择、移动、旋转、删除和周期扩展保留。两个后端仍有光照差异。

本机Linux已重新编译，关闭旧进程后重新运行p4v即可生效。其他源码checkout更新后需要执行 `bash install/install.sh --build-only`，不能只同步Python文件；旧Windows EXE需要另行重新打包。本轮只验证本机Mesa/llvmpipe，其他显卡效果待验收。

## 左侧按钮尺寸（2026-11-09）

左侧九个快捷按钮统一宽高，图标使用32×32逻辑像素画布。自带PNG与系统主题图标均保持比例居中；Frequency／Vibrations图标不再使用较小的默认尺寸。标签、提示和按钮功能保留。频率页采用三行两列等宽网格：结构／波数、Cell和播放／Scale、热化学参数／结果；横纵分隔线区分各区，窄窗口控件在单元格内换行。

### VAC／FFT旧接口修复（2026-11-14）

Analysis → VAC读取具备结构序列的计算，点击Read VAC后再点击FFT；计算的频轴换算需要POTIM，缺失时仍沿用原有1 fs后备和警告，不能把后备结果视为正确时间标定。本次不增加XDATCAR对VAC的支持。

FFT现兼容Python3奇偶样本长度，沿用历史前半谱的整数截取方式；窗函数菜单和digital filter开关使用GTK3实际控件状态。左右滤波宽度可超过数据长度，会在两端裁剪，按真正的采样位置拟合；历史多项式参数按项数处理（3项为二次拟合），不足项数时按可用样本数限制。参数0保留跳过滤波行为，非法负值/非整数和不足2个VAC样本会提示，保留之前结果。

本轮保留原FFT频轴、窗函数和幅度归一化约定，不代表完成了谱密度物理定义或全部轨迹采样方法的科学审定。VAC旧控制列裁字及其他未迁移接口仍另行处理。

### PS／EPS／PDF图形文件导出（2026-11-14）

在DOS等图形面板打开原有Export Data窗口，填写文件路径并选择PS、EPS或PDF后点击Export。已修复Python3下把字符串直接写入二进制文件的错误，中文目录/文件名可用；图中任意中文字体、旧图片嵌入分支不在本轮支持验证范围，文件名支持不等于字体嵌入支持。

维护接口支持路径（含PathLike）或调用者管理的二进制流；StringIO仅为旧接口的内存文字视图，不应将其转成UTF-8文本文件来保存PDF。普通文本文件流会明确拒绝，避免字节偏移/换行损坏。编码/序列化先完成再打开目标路径；不保证磁盘故障时的原子写入。

### DATA／AGR／FIG／SVG导出检查（2026-11-14）

Export Data原有七种格式均可按扩展名选择。DATA为数值文本，AGR为Grace项目；本轮保留其原实现及数值格式，不承诺所有浮点位数无损保存。已验证数值回读与本程序的AGR回读，未用外部Grace阅读器验收。

FIG修复RGB颜色转十六进制时的Python3类型错误，并接受常用字体名大小写。SVG修复默认字体只读属性错误，输出统一UTF-8、正确XML命名空间，文字中的&、<、>会转义，去掉旧外部DTD依赖。支持中文文件名；SVG文本编码支持不等于任意设备都有对应字体，FIG复杂字体/图片仍需实际检查。已通过系统GdkPixbuf加载器渲染一份导出的DOS SVG并查看结果。


### DOS等曲线导出PNG（2026-11-27）

在 **DOS → Graph → Export** 的Type中选择 **Portable Network Graphics (.png)**，填写保存路径后点击Export；文件名以`.png`或`.PNG`结尾也会自动选中PNG。该公共导出入口同时用于其他曲线及独立图形窗口，原七种格式保留。
PNG用现有Cairo/Pango图形后端重新绘制当前曲线，白色背景，并给底部/右侧轴标签留边距；不是截取整个程序界面。支持中文文件名，不修改DOS数值。Windows EXE需重新打包后包含此功能。


### AI chat：复制结构摘要用于 ChatGPT／Claude 问答

点击左侧 **AI chat** 按钮（STM 与 Models 之间，也可从 **Edit → AI chat** 打开），主窗口显示当前体系的摘要文字；点击右下角 **Copy** 复制，再手动粘贴到 ChatGPT、Claude 等对话中写下问题。切换体系或在 Show 中换帧后，点 **Refresh** 重新读取。p4vasp 不联网、不上传，也不产生 API 费用（2026-12-10 起由原 Edit → Copy for ChatGPT... 对话框改为侧栏页面）。
默认只复制来源、原子总数、元素组成和晶胞矢量，不包含逐原子坐标；字符数不是精确token计数。
检查成键、局部结构或缺陷时，需要勾选 **Include full POSCAR**；计算参数可勾选 **Include INCAR**。
完整坐标更长，但摘要不能替代具体结构分析。

打开Show时，优先复制与当前体系一致的Show源轨迹帧，来自原始序列，不包含可视化居中/隐藏/晶胞复制；
未打开Show或Show固定在其他体系时，使用当前体系的INITIAL_STRUCTURE。预览显示来源与帧序号（从1开始）。
这是打开对话框时的结构快照，之后切帧/编辑不会自动更新它，需要重新打开对话框。
Models独立预览、频率位移预览和未保存到体系的文字编辑不自动作为当前体系结构。

此功能只生成本地文本并写入剪贴板，不联网、不上传、不需要API Key，也不会自行产生API调用费用。
它不包含KPOINTS/POTCAR或全部计算设置；粘贴后发送才由所用聊天服务处理并消耗对应额度。


### 氢原子的显示大小（2026-11-17）

Show、振动预览及使用同一分子样式的气相预览中，H球半径在原显示尺寸基础上乘以1.5，
其他元素和整体半径控制不变。此为绘图调整：不修改元素资料表的共价半径、成键阈值、质量、
原子坐标或POSCAR。振动预览将画球半径与成键半径分开，避免球变大后误增加键。


### Control／Show实时显示细节（2026-11-21）

为减轻交互绘制负担，原生Control／Show结构窗口的默认球体、圆柱等分段数从32降为22，
约为原来的69%。球面同时减少经纬分段，面片数约为原来的45%，不代表主观画质或帧率的固定比例。
1像素晶胞细线、抗锯齿、柔和光照、原子大小、键、相机及结构操作保持。
这是固定的实时显示默认值；重新打开窗口不会再次乘0.7。独立图片导出的Quality设置、
分辨率及渲染预设不变；原生窗口截图会反映当前实时细节。源码版重启生效，旧Windows EXE需重建后才包含。


### Surface表面建模（2026-11-22）

Models → surface顶部用Metal preset、Use bulk result、Open POSCAR / CIF三个按钮选择及读取来源；支持fcc/bcc常用金属面和hcp基面，也可从Bulk结果快照或POSCAR/CIF按(h k l)切面。取消选文件或无Bulk结果保留原来源。
设置层数、面内超胞、每侧真空和固定底层，Build后预览，Save POSCAR保存POSCAR、参数/层编号JSON及Python/Bash重建脚本。
Surface 预览、启动结构预览和普通 Show 都用 X 标记具有至少一个 F 的原子。全部 T 的原子保持原有外观。导出F/T按底部几何层生成。自定义指数以输入晶胞为准，不自动换成常规胞；
复杂终止面需另行处理。吸附物放置在独立的 adsorption 页。参数含义、示例和限制见[ASE表面建模](ase-surface-zh.md)。


Surface新增 **Center／Bottom**：Center几何居中，Bottom将最低原子笛卡尔z移到0.1 Å，
保持晶胞及总真空不变。可在生成前选择或对已有结果立即切换，预览和POSCAR/JSON同步。
侧视预览包含完整晶胞；底部0.1 Å是初始留边，不保证优化后绝不越界。参数细节见[表面建模说明](ase-surface-zh.md#5-center与bottom)。

### Adsorption 吸附建模（2026-11-29）

1. 打开 **Models → adsorption**。左上读入吸附物 POSCAR / XYZ，或点击 **Use gas phase**。左下读入基底 POSCAR，或点击 **Use surface result**。
2. 在右上填写从 0 开始的锚点与位点原子编号。也可将鼠标指向原子并按空格，或 Shift＋左键框选，再点对应的 **Use selection**。选择 1 个原子为顶位，2 个为桥位，3 个为三重空心位，4 个为四重空心位。界面自动显示类型，放置使用所选原子的几何中心。选择跨越周期边界的位点时，按预览中的实际坐标判断几何中心。
3. 填写距离（Å）并点击 **Place species**。程序沿基底 a×b 法线朝 +c 的一侧放置，保持吸附物的空间方向与基底晶胞。多个锚定原子使用几何中心。该距离是两个选定中心之间的法向距离。
4. 左上、左下和右下预览均可用鼠标旋转／平移／缩放，用 Ctrl＋左键拖动或方向键移动选中原子、Shift＋方向键旋转，或 Delete 删除。预览获得焦点时，Ctrl+Z／Ctrl+Shift+Z 撤销或重做该预览中的编辑。改变输入或放置参数后，重新点击 **Place species**。右下可将当前结果保存为 POSCAR。输出保留 selective dynamics；放置后需检查原子间距和真空，再进行科学计算。

右上 **Single binding** 使用上述单锚点／单个位点流程。选择 **Dual binding** 后，在吸附物预览中分别选一个原子并点击 **Get A1**、**Get B1**。在基底预览中分别选 1–4 个原子并点击 **Get A2**、**Get B2**。每次成功捕获后清除对应预览的选择。点击 **Place species** 后，吸附物刚性旋转，使 A1→B1 与 A2→B2 同向，并将两锚点的中点放在两位点中点上方指定距离。两组间距不同时，界面显示每端距目标的偏差。

### DOS的pymatgen分析（2026-11-22）

原DOS+bands和Local DOS绘图保留。DOS图在左，右侧d-band analysis默认直接显示，可拖动分隔线调整宽度、小窗口滚动；可按元素/原子及s/p/d/f轨道、自旋、相对EF窗口计算中心、标准差宽度、窗口填充度及Hilbert upper edge，复制/独占CSV导出。支持DOSCAR投影或vasprun.xml，缺投影/SOC等明确拒绝；缺pymatgen不影响旧绘图。计算通过统一科学环境独立进程，可取消，换源清理旧结果；详见[分析操作与科学定义](dos-analysis-zh.md)。

DOS分析顶部显示实际pymatgen版本；摘要只保留原子、轨道、自旋和范围，细节见悬浮提示/CSV。Energy Range (eV)下用Emin/Emax手填相对EF范围；Use last DOS line继续保留。Export scripts可同时导出独立Python快照脚本和重新读源文件的Bash命令行脚本；参数变化仍自动取消计算。脚本用法见[分析说明](dos-analysis-zh.md#导出python和bash脚本)。

Orbital分s/p、d、f三排按钮；各总壳层与自身分量互斥，分量及不同壳层可组合求和；Spin置于三排之后。新增无界面命令：`p4v DOSCAR 1-3 dxy,dyz both -6 0 result.csv`，完整参数说明见[常用命令](usage_commands.md)。


## 局域势与功函数

**Analysis → Local potential** 画 LOCPOT 每个格点平面上的最小、平均、最大值（菜单 Show 选 X / Y / Z 方向）。1.2.0 起同时给出：

- 真空能级估计：平均势的最大值及其位置；
- E_F：同一文件夹 vasprun.xml 的最后一个 efermi，没有则取 OUTCAR 的最后一个 E-fermi；
- 功函数 Φ = 真空能级 − E_F，写在图标题下方（`Φ ≈ … eV`），详细数值写在状态栏和消息里。

**Show → Mark E_F and the vacuum level** 开关图上的两条水平线（默认开）。真空能级取平均势最大值，只适合有真空层的表面模型；用了偶极校正（LDIPOL）时两侧真空能级不同，请看图判断。计算方法与 V2 分析 › 局域势相同（共用 `lib/p4vasp/locpot_data.py`）。

## k点查看窗口

从 **Analysis → View k-points** 打开独立窗口。点标题栏关闭按钮或按 **Esc** 仅关闭k点窗口，p4vasp主窗口继续运行，可再次打开。右键仍可切换Primitive cell/Supercell，拖动及滚轮操作保留。
能带路径（1.2.0 起）：计算文件夹里有 line mode 的 KPOINTS 时，窗口用洋红色线段和小球画出能带路径，并标出高对称点名（GLUT 字体只有 ASCII，Γ 写成 G）；状态栏写出路径，如 `Γ–X–M|R–Γ`。路径用计算晶胞的倒格子坐标，Primitive cell / Supercell 两种显示都画。右键菜单 **Band path (KPOINTS) on/off** 开关。
Linux/WSL的该窗口通过GLUT使用X11/GLX，需要有效DISPLAY及GLUT/GLU；不改变GTK或Show的显示后端。macOS/Windows本次未验收。


## 选中原子的受力曲线（1.3.0 起）

**Analysis → Forces convergence** 在全部原子的平均/最大受力之外，再画在结构视图（Show、启动预览、Control、Build）里选中的原子的受力：“average (selected atoms)” 与 “maximum (selected atoms)” 两条线，副标题写出原子编号（从 1 起，周期像只算一次）。选择改变时曲线随之更新；菜单 **Show → Forces on selected atoms** 开关这两条线（默认开），没有选中原子时只画原来的曲线。与 V2 分析 › 收敛 › 选中原子受力用同一算法（共用 `lib/p4vasp/convergence_data.py`）。

## 重新读取文件（Reload，F5）

**File → Reload** 或 **F5** 从磁盘重新读取所有打开的文件（计算还在跑时可看新增的离子步）。1.3.0 起：保留 Show 的视角、缩放、当前帧和原子选择；状态栏写出原子数及新增帧数，如 `Reloaded vasprun.xml (32 atoms, 2 new frames)`。若某个体系的初始结构有未保存的编辑（Delete、移动、Build 修改等），先弹出 **Discard changes and reload?**：**Cancel** 保留编辑不读取，**Reload file** 放弃编辑并重新读取。Reload 后撤销记录清空。

## AI 预优化（Models → AI pre-relax，1.3.0 起）

在本机用机器学习力场（MACE、Meta UMA；测试用 EMT）快速预优化结构，得到更好的 VASP 初始结构，与 V2 建模 › AI 预优化相同（共用 `lib/p4vasp/mlip_task.py` 和 `p4v relax`）。

1. **Structure** 选一个已打开的体系（**Refresh** 重新读取列表），**Frame** 选 Show 中显示的帧、初始结构或末态结构。
2. 选模型、设备（CPU / CUDA）、fmax、最大步数、优化器；UMA 需选 Task（oc20 表面+吸附物，omat 体相）。可勾选同时优化晶胞（仅体相）或只做单点。
3. 点 **Start pre-relax**，后台运行，可 **Cancel**；首次运行先下载模型。POSCAR 中固定的原子（F F F）不动。
4. 结束后右侧逐帧查看或播放优化轨迹（Before relaxation … After relaxation）。**Save to a new folder…** 写入 `POSCAR`（优化后）、`POSCAR_initial`、`relax_mlip.traj` 和 `relax_mlip.json`；**Open in p4vasp** 把保存的 POSCAR 加入 Structures 列表。

力场能量不是 VASP 能量，只用优化后的结构；补 INCAR、KPOINTS、POTCAR 后再用 VASP 继续优化。缺少力场环境时页面给出安装命令（`bash install/install-mlip.sh mace --cpu` 等，需 Linux/macOS 源码目录）；用 `P4VASP_SCIENCE_PYTHON` 指向装有 ASE 的 Python 也可运行 EMT。

## AI 助手（AI chat → AI assistant，1.3.0 起）

左侧 **AI chat** 现在有两个标签：**AI assistant** 和原来的 **Copy summary**（复制当前模型摘要粘贴到聊天工具）。AI 助手与 V2 的 AI 面板相同（共用 `lib/p4vasp/ai/`）：

- 默认关闭；勾选 **Use the AI assistant** 后才会发送内容。可选 **Cloud: Claude**（Linux/macOS 先运行 `bash install/install-ai.sh` 安装 anthropic 包，见[安装说明](../install/install.md#optional-ai-features-linuxmacos--可选-ai-功能)；用 `ant auth login` 登录或设置 ANTHROPIC_API_KEY）或 **Local: Ollama**（本机模型，数据不离开电脑）。**Settings…**（1.9.0 起是单独的小窗口，不再占对话区）中可改 Claude 模型、Effort、本地服务器地址和模型名，地址无效时不保存。1.11.0 起还可选 **Cloud: DeepSeek / Qwen (OpenAI-compatible)**：在 **Settings…** 中选 DeepSeek、通义千问或 **Other**（自填地址和模型名），粘贴 API 密钥后点 **Apply**，密钥保存在 `~/.p4vasp/api_keys.json`（仅本人可读，不再显示）；Claude 固定使用最便宜的 Haiku 并开启提示缓存。
- 1.12.0 起：你的消息在右边蓝底、助手回复在左边灰底；**Copy all** 复制整段对话，**Save conversation** 保存为 `p4vasp_ai/chat-日期-时间.md`；助手新建的文件都放在计算文件夹下的 `p4vasp_ai/`；助手可以直接切表面（如“Cu(111) 2×2、6 层、底部 3 层固定、10 Å 真空、slab 在底部”），也能打开左侧栏页面和 Models 标签页。
- 助手只读当前计算文件夹中的 INCAR、KPOINTS、POSCAR、CONTCAR、OUTCAR、OSZICAR 和 vasprun.xml，从不读 POTCAR。
- 助手建议修改 INCAR 时弹出卡片，**Apply change** 才写入（先备份为 `INCAR.before-ai`），**Ignore** 不改。
- 对话按计算文件夹保存，切换体系时切换对话。1.9.0 起每个文件夹可以有多段对话：**Conversation** 列表切换，**+** 开始新对话（之前的保留），垃圾桶按钮删除当前对话；切到左侧其他页面再回来，对话还在（p4vasp 运行期间保留，关闭程序后不保存）。
- 1.9.0 起，工具写了文件时，回答下方会列出“Saved in 文件夹: 文件名”。
- 1.4.0 起助手可以替你运行 p4vasp 功能：例如“把受力最小的一步存成 POSCAR”“做 2×2×1 超胞”“用 EMT 预优化”“打开 DOS 页面”。会写文件的操作先显示要运行的命令，点 **Run** 才执行，不覆盖已有文件。1.5.0 起说“生成输入文件”，助手会分析 POSCAR 并在一张卡片上预览 INCAR、KPOINTS 和 POTCAR，点 **Run** 后写入。1.8.0 起可以直接问计算结果：带隙、d 带中心、功函数、是否收敛、虚频和零点能、热力学修正，也可以让它把 DOS、能带、收敛曲线或平面平均势存成 PNG（先弹卡片确认）。工具清单和后续计划见 [AI 助手的工具](ai-tools-zh.md)。

## 启动结构预览

`p4v POSCAR`启动后，主区域直接显示可编辑的初始结构、晶胞和元素数量，采用Show共用样式及导航。鼠标进入结构区域后可使用键盘；左键拖动旋转，未选中原子时 Ctrl＋左键绕视线旋转，已选中原子时 Ctrl＋左键拖动沿屏幕平面移动原子，中键平移视图，右键水平拖动或滚轮缩放。

- **空格**：切换鼠标指向原子的选中状态；蓝色圆圈标记选中原子。
- **Shift＋左键拖动**：框内原子逐个切换选中状态，与Show一致；再次框选会取消这些原子的选择。缩放窗口、失去焦点或Esc会取消未完成的框选。
- **Esc**：无框选手势时清空选择。顶部Selection与底部Selected索引同步。
- **Delete**：直接删除选中原子。
- **方向键**：沿当前视角移动选中原子，默认每次0.1 Å；**Shift＋方向键**按Show规则绕所选原子质心旋转5°。
- **Ctrl+S** 打开 **File → Save system as** 对话框，可将当前体系的初始结构保存为 POSCAR。
- **Ctrl+Z** 撤销当前体系最近五次已提交的结构修改，**Ctrl+Shift+Z** 重做。启动预览、Show 和 Build 共用历史记录。撤销后提交新修改会清除重做记录。旋转视角和切换选择不会占用记录。
- 光标位于可编辑文本框时，撤销和重做作用于文本。Build 的 POSCAR 文本在离开编辑区、切换表格或保存时提交；解析失败会保留草稿并显示错误。
左侧工具栏的 **Show** 在主窗口全宽显示模型，从 Measure 返回时保留视角和原子选择。**Control** 和 **Build** 在左侧保留模型，在右侧显示原面板，可拖动分隔线。Build 沿用当前视角、缩放、平移和原子选择，显示并编辑体系的初始结构，结构修改即时反映在左侧。 在 Build 原子表中按住选中的行，拖到目标行上方或下方的插入线。多选可一起移动，移动后会重新按 0 开始编号。坐标和固定标志随原子移动，保存的 POSCAR 会根据连续的元素组重写元素行和数量行。拖动可用 Ctrl+Z 撤销。若将该 POSCAR 用于 VASP 计算，POTCAR 的数据集顺序需与保存后的元素组对应。**Structure → Window** 仍可显式打开独立模型窗口。**Edit → Info** 可查看和编辑原信息页。
空会话显示打开结构提示，当前系统切换会刷新仍在显示的预览。预览沿用最多12000显示原子的保护，超限或无效晶胞给出提示，可用Show继续查看；不自动生成晶胞或改写科学结构。POSCAR缩放因子只在显示副本中换算。


## Cairo 结构视图

结构视图工具栏末尾的 **POTCAR** 使用已保存默认值，在当前载入结构文件的目录直接生成并显示可复制的信息表，无需选文件或输出位置。File 中的生成入口已移除，INCAR 页保留高级生成窗口。**Settings → Elements → 元素属性 → POTCAR defaults** 继续保存每套库的默认种类；命令行仍为 `p4v pp`。详见 [POTCAR 指南](potcar-zh.md)。

工具栏 **Show** 与独立的 **Structure → Window** 共用GTK/Cairo球棍绘图组件，原子颜色、球半径、晶胞线和鼠标操作沿用共同设置。保留空格/Shift框选/Esc、Delete及方向键编辑；只有初始结构允许修改，最终结构和轨迹帧不作为初始结构编辑。File → Save仍保存当前体系的初始结构，不自动保存正在播放的轨迹帧。

原Control继续控制前后左右/上下视角、Home、缩放、晶胞重复（每轴1–10，显示上限12000原子）、原子大小、隐藏/显示、晶胞开关、箭头和轨迹播放。图片快照使用当前Cairo视角/重复/隐藏状态；这些显示状态不改变完整计算输入。

启动预览、Show、Control、Build 和独立结构窗口的模型上方共用视角、投影、缩放、晶胞、背景及图片导出图标。启动预览触发需要完整 Show 的操作时，在主窗口保留视角和选择继续操作。Measure 的模型上方也提供视角、缩放、晶胞显示和背景工具。结构背景默认为白色，点击 **Background color** 图标打开色块网格，可通过加号选择自定义色，确认后应用，晶胞线会选择黑色或白色以保持对比。 双球连线图标用于切换键线显示。默认显示，点击隐藏，再点击恢复。 **Sphere** 滑块可用鼠标在 1×–3× 内调整原子球大小，与 Control 中的球大小联动。读数显示当前大小，Control 可设置更宽的范围。 X、Y、Z 标签两侧各有一个旋转按钮。点击左侧按钮转动 +15°，点击右侧按钮转动 −15°，均绕穿过质量中心的对应笛卡尔轴，质量中心在屏幕上的位置保持不变。专用 OpenGL 等值面窗口打开时暂停这些按钮。模型区域宽时工具栏为单行，缩窄时按实际宽度自动排成两行、三行；极窄时继续换行。所有按钮直接显示，不使用箭头溢出菜单，X／Y／Z 各轴的标签和正反旋转按钮保持成组。Control 右栏保留轨迹、重复、等值面等参数和面板专用按钮。

这些结构视图首次载入默认以原适配比例的 2 倍显示。点击 **Home** 可重新适配完整结构和晶胞。

**Perspective** 与 **Orthographic** 在当前结构区切换投影，保留视角、平移和缩放。常规结构视图、Measure 和启动预览均可直接切换。体数据等值面仍使用专用 FLTK/OpenGL 窗口，选择 None 后返回结构区。原生后端的旧 STM Window 已于 2026-12-11 从菜单移除。

**Analysis → STM** 在主窗口左侧显示可旋转、缩放的 STM 表面，右侧保留原有的恒高／恒流、密度来源、颜色、重复、平滑及结构叠加设置。拖动分隔线调整两侧宽度。大网格在交互画布中采样显示，切面、统计和后处理仍由原有 PARCHG 实现生成。（旧的原生 STM Window 已于 2026-12-11 从菜单移除。）

关闭独立结构窗口后可重新打开，主程序保持运行。

Control 和 Build 的主窗口右栏采用紧凑排列：按钮随栏宽换行，空间不足时只需上下滚动，无需左右拖动滚动条。Control 将轨迹、等值面、晶胞重复和球大小分组显示；Build 将坐标模式、晶格和编辑按钮分组排列。可拖动模型与右栏之间的分隔线调整宽度。Build 的坐标表显示六位有效数字，进入编辑时显示完整存储精度，显示缩短不会改变结构数据。
