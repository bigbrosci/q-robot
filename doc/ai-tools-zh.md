# AI 助手的工具（1.4.0 起；V2 相同）

目标（用户 2026-12-15）：界面上有的功能，AI 助手都有对应的工具可以调用。这样用户用一句话（中文或英文）就能让本地模型（Ollama，如 `qwen3`）或云端 Claude 替自己操作 p4vasp。

工具定义在共用、无 GTK 的 `lib/p4vasp/ai/`，V1 和 V2 调用同一份代码。

## 规则

- 路径都相对于当前计算目录，不能跳出该目录。输入文件必须存在；输出必须是新名字，不会覆盖任何文件（从不传 `--force`，PNG 用 `--no-clobber`）。
- 会写文件的工具先在助手页面显示一张卡片，列出将运行的命令（例如 `p4v supercell POSCAR 2 2 2 -o POSCAR_222`）。用户点 **Run** 才执行，点 **Ignore** 则不执行，模型也不再重试。
- 打开界面功能等同于用户点击：不写磁盘，功能自己的对话框照常等用户操作。
- POTCAR 内容从不读取，也不会发给模型；`write_potcar` 只在本机拼装文件。
- 1.12.0 起，新文件归类到计算文件夹下的 `p4vasp_ai/`：模型只给文件名（不含文件夹）时自动放进去；`write_vasp_inputs` 未指定文件夹时写到 `p4vasp_ai/<结构名>_inputs/`（`.` 表示用户明确要求写在计算文件夹）；输入只给文件名且计算文件夹里没有时，到 `p4vasp_ai/` 找（`ToolBox.organize`）。
- 1.12.0 起，V1 的界面功能除菜单栏外，还包括左侧栏页面和 Models 标签页（id 如 `Sidebar › Models › surface`）。

## 第 1 批（1.4.0）

| 工具 | 作用 | 写文件 | 对应 |
|---|---|---|---|
| `list_calculation_files`、`read_vasp_file` | 列出、读取计算文件 | 否 | （1.3.0 起） |
| `set_incar_tag` | 改一个 INCAR 参数，保留 `INCAR.before-ai` | 是 | （1.3.0 起） |
| `energy_table` | 各目录的能量、最大力、步数、收敛 | 否 | `p4v energy` |
| `write_structure_step` | 把某一离子步存成 POSCAR/XYZ | 是 | `p4v structure` |
| `write_lowest_force_structure` | 受力最小的一步存成 POSCAR | 是 | `p4v minforce` |
| `extract_inputs` | 从 vasprun.xml 还原 POSCAR、INCAR、KPOINTS | 是 | `p4v extract` |
| `make_supercell` | 扩胞 | 是 | `p4v supercell` |
| `remove_selective_dynamics` | 去掉选择性动力学 | 是 | `p4v unselect` |
| `sort_atoms_by_z` | 按高度排序原子 | 是 | `p4v sortz` |
| `build_bulk` | 由原型和晶格常数建体相 | 是 | `p4v bulk` |
| `cleave_surface`（1.12.0） | 切表面：体相文件 + 晶面指数，或金属预设 + 晶格常数；扩胞、层数、底部固定层、总真空、slab 置底 | 是 | `p4v slab`（与 Models › surface 同一 ASE 代码） |
| `write_potcar` | 按 POSCAR 元素顺序拼 POTCAR | 是 | `p4v potcar` |
| `render_structure_png` | 结构导出 PNG（无窗口） | 是 | `p4v POSCAR -o x.png` |
| `force_field_energy` | 力场单点能和受力（不是 VASP 能量） | 否 | `p4v relax --single` |
| `pre_relax` | 力场预优化（默认 EMT） | 是 | `p4v relax` |
| `find_interface_functions` | 按关键词查找窗口里的功能 | 否 | V1 菜单栏全部项目；V2 的 Ctrl+K 功能表 |
| `open_interface_function` | 打开该功能（等同点击） | 否 | 同上 |
| `get_window_state` | 当前体系、原子数、Show 帧、选中原子 | 否 | 窗口状态 |

代码位置：
- `ai/cli_tools.py`：命令工具，每个 `SPECS` 条目对应一条 `p4v` 命令，带 `--json`，在子进程中运行。
- `ai/interface.py`：窗口工具的接口和 `in_main_thread`。
- `ai/tools.py`：`ToolBox` 汇总这些工具，`describe()` 给出确认卡片上显示的命令。
- V1 适配器：`gtk3/ai_window.py`（`MenuWindow`），id 是菜单的英文路径，如 `Settings › General`。
- V2 适配器：`gtk4/ai_window.py`（`CommandWindow`，Ctrl+K 功能表，id 为“分组 › 名称”）。

测试：`test/testAITools.py`（真实运行 p4v 命令，需 `P4VASP_SCIENCE_PYTHON`）、`test/testAiToolsGtk.py`（V1 窗口）、`test/testV2Ai.py`（V2 窗口）。

## 第 2 批（1.5.0）：生成输入文件

对助手说“生成输入文件”时，它会先分析 POSCAR，再在一张卡片上同时预览 INCAR、KPOINTS 和 POTCAR 顺序。点 **Run** 后一次写好。

| 工具 | 作用 | 写文件 |
|---|---|---|
| `analyze_structure` | 成分、晶胞、体相/表面/线/分子（真空方向，≥5 Å 空层）、固定原子、磁性和 DFT+U 候选元素、建议的 k 点网格和 INCAR 预设 | 否 |
| `list_incar_presets` | INCAR 生成器的全部预设及其参数（Settings 中可改） | 否 |
| `write_vasp_inputs` | INCAR（与 INCAR 页面同一生成器：标准段 + 预设 + 自定义参数）、Gamma 中心 KPOINTS、POTCAR（本机库），卡片先显示全部内容 | 是 |

- 代码：分析在共用的 `lib/p4vasp/input_advice.py`（纯 Python 读 POSCAR，不需要 ASE 或原生扩展），工具在 `ai/input_tools.py`。
- k 点：Gamma 中心，间距 0.25 Å⁻¹（VASP 约定，含 2π），真空方向取 1。选了 `MAGMOM` 预设时，按元素默认磁矩写入，不用生成器的 0 占位。
- 已有 INCAR/KPOINTS/POTCAR 时拒绝写入，并请模型换一个新文件夹，结构会复制过去作为 POSCAR。没有 POTCAR 库时，其余文件照常写，结果里注明 POTCAR 未生成。
- 所有写文件的工具都先检查路径、文件是否已存在和预设名，有问题直接报错，不弹卡片。
- 这些只是起始设置，ENCUT、k 点、磁性和 U 值都需要用户自己核对和收敛测试。

## 第 3 批（1.8.0）：分析与出图

对助手说“带隙多少”“Pt 的 d 带中心”“功函数”“收敛了吗”“有没有虚频”“300 K 的自由能修正”“把能带图存下来”时，它调用下面的工具，数值来自文件，不靠模型估计。

| 工具 | 返回 | 写文件 | 对应 |
|---|---|---|---|
| `band_gap` | 带隙、直接/间接、VBM/CBM 能量和 k 点，自旋分开 | 否 | `p4v analyze bands` |
| `dos_summary` | E_F、E_F 处 DOS；给出原子或元素时还有所选轨道的带中心、宽度、占据和上边缘（d 带中心） | 否 | `p4v analyze dos`（带中心同 DOS 页） |
| `work_function` | 真空能级、E_F、功函数，两侧真空不同时给出提醒 | 否 | `p4v analyze workfunction`（同 Local potential） |
| `convergence_summary` | 各步能量与最大力、可动自由度上的力、是否满足 EDIFFG，可单看指定原子 | 否 | `p4v analyze convergence` |
| `vibration_summary` | 全部频率（虚频为负）、虚频列表、零点能 | 否 | `p4v analyze vibrations`（同振动页） |
| `thermochemistry` | 谐振子（吸附物）或理想气体（分子）的 ZPE、U/H、S、F/G 修正 | 否 | `p4v analyze thermo` |
| `export_plot_png` | DOS、能带、收敛曲线、平面平均势的 PNG | 是（先弹卡片） | `p4v analyze plot` |

- 代码：命令 `lib/p4vasp/analysis_cli.py`；vasprun.xml 轻量读取 `lib/p4vasp/vasprun_light.py`（标准库，跳过 `<projected>`）；出图 `lib/p4vasp/plot_png.py`（只用 cairo）。工具定义在 `ai/cli_tools.py`，和前两批一样在子进程中运行 `p4v`，V1、V2 共用。
- 带中心需要科学环境中的 pymatgen，频率和热力学需要 ASE；Windows 安装包由自带的模型 worker 提供。其余只读 vasprun.xml、DOSCAR 或 LOCPOT。
- 系统提示要求模型凡是这些数值都调用工具，并说明单位和定义。
- 测试：`test/testAnalysisTools.py`（合成 vasprun.xml、DOSCAR、LOCPOT、OUTCAR；带中心和频率部分需要科学环境）。

## 第 4 批（1.17.0）：更聪明的助手

用户 2026-12-16 认为助手“很笨”，选择从系统提示和工具两方面改进（模型仍默认 Claude Haiku）。

- 系统提示移到 `ai/prompt.py`（三个 provider 共用）：工具规则、工作方法（先看文件；“结束了吗/收敛了吗/为什么报错”先调用 `check_calculation`；多步任务先列计划、逐步检查；数值都来自工具；物理上可疑的结果要指出）和 VASP 常识（能量比较、ENCUT、展宽、收敛标准、k 点、优化算法、表面与偶极修正、磁性、DFT+U/vdW、电子步不收敛、频率、NEB、常见报错）。约 1500 token，Claude 有提示缓存。

| 工具 | 作用 | 写文件 |
|---|---|---|
| `check_calculation` | 一次检查一个计算文件夹：是否结束、优化收敛或停在 NSW、达到 NELM 的离子步、最后能量和能量变化、最大力与 EDIFFG、OUTCAR 和作业输出中的 VASP 报错及建议；NEB 文件夹每个 image 一行 | 否 |
| `search_vasp_file` | 在文本文件中查找文字（不区分大小写），给出行号、每处之后 0–60 行、最前或最后 40 处 | 否 |
| `list_calculation_files`（改） | 列出全部文件和子文件夹，标出含 OUTCAR/OSZICAR 的子文件夹；POTCAR 只说明存在 | 否 |
| `read_vasp_file`（改） | 计算文件夹及子文件夹中的任意文本文件（如 `01/OUTCAR`、`slurm-*.out`），长文件读开头或结尾 2 万字符，不把整个文件读进内存；POTCAR 和二进制文件拒绝 | 否 |

- 代码：检查逻辑在 `ai/run_check.py`（标准库，逐行读取，不需 GTK/numpy；已知报错表 `KNOWN_ERRORS`）；文件工具在 `ai/tools.py`。界面不变（新工具在对话中显示为 “Used …”）。
- 测试：`test/testAIRunCheck.py`（合成 OUTCAR/OSZICAR/作业输出）。未用真实 VASP 输出和真实模型对话验证。

## 之后的批次（计划，按用户需要调整）

第 1 批让 AI 能打开任意功能，但还不能替用户在页面里填参数。之后把常用页面做成带参数的工具，逻辑放进共用模块，两版一起加：

1. 结构显示与选择：按元素/编号/表达式选原子、隐藏/只显示、视角（top/front/side）、切换帧、测距离和角度。
2. 建模：表面（Miller 指数、层数、真空、固定底层）、吸附（位点、分子）、NEB 插值、SMILES 分子、Materials Project 导入。
3. ~~分析~~：已在第 3 批完成（1.8.0）。
4. 输入文件：INCAR 模板、KPOINTS 生成、检查 INCAR/POSCAR/POTCAR 是否一致。
