# p4vasp 常用命令 / Usage commands

先安装并在当前终端加载命令：

```bash
bash install/install.sh
source ~/.zshrc    # macOS 默认 zsh；Bash 使用 source ~/.bashrc
```

查看版本号 / Show the version: `p4v --version`（规则见 [CHANGELOG](../CHANGELOG.md)）。

在计算文件所在目录运行，文件名可替换成实际路径。

```bash
p4v                 # 打开主界面
p4v POSCAR          # 查看 VASP 结构
p4v XDATCAR         # 打开轨迹，点击 Control 播放或逐帧查看
p4v test.xyz        # 通过 ASE 读取 XYZ 结构
p4v OUTCAR          # 打开频率计算 OUTCAR，再点击 Vibrations
p4v OUTCAR_freq     # 支持 OUTCAR_* 文件名（不区分大小写）
p4v OUTCAR-freq     # 同样支持 OUTCAR-*，如 OUTCAR-frequency
```

XYZ 导入和频率分析需要 ASE。普通优化 OUTCAR 不包含完整振动模式。

VASP 文件命令行工具（需要 `bash install/install-science.sh` 的科学环境；输出已存在时不覆盖，需加 `--force`）：

```bash
p4v tools                          # 列出全部命令；每个命令可加 --help
p4v energy                         # 当前目录下所有计算的能量／力表格；p4v energy 01 02 --csv e.csv
p4v structure .                    # 最后一步结构 → POSCAR_final（保留 selective dynamics）
p4v structure vasprun.xml --step initial --xyz   # 初始结构 → initial.xyz；--step 10 为第 10 步（从 0 计）
p4v minforce .                     # 力最小的一步 → POSCAR_minforce
p4v extract .                      # 由 vasprun.xml 重建 POSCAR/INCAR/KPOINTS → inputs_from_vasprun/
p4v supercell CONTCAR 2 2 1        # 超胞 → CONTCAR_2x2x1（元素分块及固定标记保留）
p4v unselect CONTCAR               # 去掉 selective dynamics → CONTCAR.notselective
p4v sortz CONTCAR                  # 各元素内按 z 排序 → CONTCAR.sorted
```

- 读取 `vasprun.xml`（无则 OUTCAR）。`fmax` 为可移动原子的最大力；VTST NEB 映像改为 OUTCAR 中 VTST 与 EDIFFG 比较的 NEB 力（标注 NEB force (VTST)），因为此时 vasprun.xml 中的力既非真实力也非 NEB 力。
- `extract` 只能还原 vasprun.xml 记录的 INCAR 参数；IMAGES、LCLIMB、NCORE 等可能缺失，请与原 INCAR 对照。不生成 POTCAR，可用 `p4v pp`。
- E_fermi 取自 vasprun.xml，可能与 OUTCAR 最后一行 E-fermi 略有不同。
- 实现为 `bin/vasp_tools.py`，也可直接运行：`.venv-science/bin/python bin/vasp_tools.py energy`。
- Windows EXE（1.0.0 起；1.0.7 前名为 `p4vasp-console.exe`）：命令行程序为 `p4v.exe`，如 `p4v.exe energy`、`p4v.exe supercell CONTCAR 2 2 1`；由内置科学 worker 执行，无需另装 Python。On Windows the command-line program is `p4v.exe`; with the p4vasp folder on PATH (optional step in the Windows README) plain `p4v` works in cmd and PowerShell. 把 p4vasp 文件夹加入 PATH（Windows README 中的可选步骤）后，可在任意目录直接输入 `p4v`。

生成 POTCAR（只用本地赝势，无需科学环境）：

```bash
p4v pp              # 按当前目录 POSCAR 和保存的默认种类生成
p4v pp Cu O H       # 手动指定物种顺序
p4v pp Cu_pv O H    # 明确指定赝势变体
```

`p4v potcar` 与 `p4v pp` 等价；已有 POTCAR 默认不覆盖，明确替换加 `--force`。
首次需将自己的赝势放入 `database/potpaw_PBE.64/`；多库时在生成窗口保存默认库。
图形界面可点击结构工具栏末尾的 POTCAR，直接在载入结构的目录生成并显示信息表。
参见 [POTCAR 指南](potcar-zh.md)。

从 POSCAR 导出俯视图和侧视图，无需打开图形窗口：

```bash
p4v POSCAR -o top.png --view top
p4v POSCAR -o side.png --view side
```

图片保存在当前目录；已有同名图片会被覆盖。更多参数见 [图片导出指南](render-cli.md)。

请以安装末尾打印的 source 路径为准：zsh 使用 `.zshrc`（尊重 `ZDOTDIR`），Bash 使用 `.bashrc`。新开的对应 shell 终端自动加载别名。

## 机器学习力场预优化 / ML force-field pre-relaxation

可选安装 `bash install/install-mlip.sh mace --cpu`（或 `fairchem`）后，用 MACE 或 Meta UMA 快速优化结构，作为 VASP 的初始结构：

```bash
p4v relax POSCAR                                 # mace-mp-medium → POSCAR_mlip、relax_mlip.traj、relax_mlip.json
p4v relax POSCAR --model uma-s-1p1 --task oc20   # 表面＋吸附物
```

力场能量不是 VASP 能量，不要混用。详见 [机器学习力场预优化](mlip-relax-zh.md)。

## JSON 输出（供脚本和 AI 助手使用）/ JSON output

以下命令加 `--json` 后，在标准输出只打印一个 JSON 对象，不打印表格或提示文字：`energy`、`structure`、`minforce`、`extract`、`supercell`、`unselect`、`sortz`、`pp`／`potcar`、`bulk`、`relax`、`analyze`，以及无界面 DOS 分析。

```bash
p4v energy . --json
p4v minforce . --json
p4v DOSCAR 1-4 d both -6 0 - --json      # DOS：输出文件写 - 表示不写 CSV，只打印 JSON
p4v pp Cu O H --json
```

统一格式（schema `p4vasp-cli/1`）：

```json
{"schema": "p4vasp-cli/1", "command": "energy", "ok": true,
 "result": {...}, "files": ["写出的文件绝对路径"], "warnings": ["..."]}
```

- 失败时 `ok` 为 `false`、`result` 为 `null`，并给出 `error`，退出码为 1；命令行参数写错时仍由 argparse 在标准错误输出用法并以 2 退出。
- 数值保持为数字，单位写在键名中（如 `e0_eV`、`toten_eV`、`fmax_eV_per_A`、`efermi_eV`、`volume_A3`）；缺失值为 `null`。`energy` 的 `fmax_kind` 为 `stored` 或 `NEB (VTST)`。
- 原来需要提示的说明（如 `extract` 缺失的 INCAR 标签）放在 `warnings`。
- 不加 `--json` 时输出与以前相同。

## 计算结果分析与出图 / Analysis and plots（1.8.0）

不打开界面，直接从算完的结果读出数值或保存图片；加 `--json` 输出一个 JSON 对象。SOURCE 可写文件或其所在文件夹。

```bash
p4v analyze bands .                         # 带隙、直接/间接、VBM/CBM 及所在 k 点（vasprun.xml）
p4v analyze dos . --elements Pt --orbitals d   # E_F、E_F 处 DOS；Pt 的 d 带中心、宽度、占据
p4v analyze dos DOSCAR --atoms 1-4 --emin -8 --emax 2
p4v analyze workfunction LOCPOT --axis Z    # 真空能级、E_F、功函数
p4v analyze convergence . --atoms 12        # 各步能量和最大力、是否满足 INCAR 的 EDIFFG
p4v analyze vibrations OUTCAR               # 频率（虚频记为负数）、零点能
p4v analyze thermo OUTCAR --model harmonic --temperature 300
p4v analyze thermo OUTCAR --model gas --geometry linear --temperature 300 --pressure 101325 --outcar-energy
p4v analyze plot dos . -o dos.png --emin -8 --emax 4 --orbitals d
p4v analyze plot bands . -o bands.png       # 按 line-mode KPOINTS 标出 Γ、X 等高对称点
p4v analyze plot convergence . -o conv.png
p4v analyze plot workfunction LOCPOT -o wf.png
```

- 定义与界面相同：带隙按占据数 > 1e-8 判断（与 pymatgen 一致），自旋极化时分别给出；d 带中心等用 DOS 页同一套计算（需要科学环境中的 pymatgen，`bash install/install-science.sh`）；真空能级取平面平均势的最大值（Analysis › Local potential），E_F 取同一文件夹的 vasprun.xml 或 OUTCAR；可动自由度上的力与收敛页一致，EDIFFG<0 时按力判断，>0 时按能量变化判断。
- 频率和热力学用振动页的 ASE worker：虚频一律排除；理想气体按 3N−5/3N−6 取最高的实频，其余视为平动/转动并在 warnings 中说明。
- 只读 vasprun.xml 的部分（带隙、DOS 总览、收敛、出图）不需要原生扩展或 ASE；出图用 cairo，已有同名文件时拒绝，不覆盖。

## XDATCAR轨迹播放

运行`p4v XDATCAR`后点击Control，Structure step默认选择`XDATCAR trajectory`。播放按Speed设定的帧步长前进，每200毫秒更新一次，到末帧自动停止；再次播放可从头开始。首帧、末帧和前后单步按钮均可用，序号从0开始；停止后保留当前帧。

下拉菜单的Initial positions和Final positions分别显示XDATCAR首帧和末帧；即使停留在这两个单帧选项，点击播放或步进也会自动回到完整轨迹。File/Open选择XDATCAR同样适用，不需要ASE。文件必须保留在原位置以便按索引读取，播放中不要替换或追加文件；新增帧请重新打开。

读取支持Direct／Cartesian坐标、VASP4／5头及重复完整头的变晶胞轨迹；不完整帧会报错，不会伪造缺失原子。轨迹只反映文件实际保存的帧，不推断是优化还是分子动力学，也不插值未保存过程或补充能量／力。此改动需新源码，旧Windows EXE须另行打包。

## 无界面DOS分析

需先安装统一科学环境：`bash install/install-science.sh`。下面命令不打开GUI，直接输出CSV：

```bash
p4v DOSCAR 1-3 dxy,dyz both -6 0 result.csv
p4v vasprun.xml all d both full full all-d.csv
p4v --dos-analysis --help
```

参数顺序为：文件、原子编号/范围、轨道、自旋、Emin、Emax、输出CSV。
多个原子或轨道用逗号，各轨道总壳层与自身分量不能混用；能量相对EF=0，已有CSV不覆盖。
单参数`p4v DOSCAR`仍打开界面。Export scripts生成Python快照脚本和调用该入口的Bash脚本，详见[分析与脚本说明](dos-analysis-zh.md)。


## 无界面 Bulk 生成与重建

```bash
p4v bulk Cu fcc cubic --a 3.615 -o POSCAR
p4v bulk Ti hcp primitive --a 2.95 --c 4.68 --repeat 2 2 1 -o POSCAR.Ti
p4v bulk --help
```

Cut a surface slab (1.12.0; same ASE code as Models › surface). `--vacuum-total` is the whole
vacuum between the slab and its periodic image; `--bottom` puts the slab at the bottom.
切表面（1.12.0）：`--vacuum-total` 是总真空厚度，`--bottom` 让 slab 位于晶胞底部。

```bash
p4v slab --preset fcc111 --symbol Cu --a 3.456 --repeat 2 2 --layers 6 --fixed 3 --vacuum-total 10 --bottom -o Cu111.vasp
p4v slab POSCAR_bulk --miller 1 1 0 --repeat 2 1 --layers 5 --fixed 2 -o slab110.vasp
p4v slab --help
```

Bulk 的 **Save POSCAR** 同时保存 `rebuild_bulk.py` 和 `rebuild_bulk.sh`。可运行
`python rebuild_bulk.py -o POSCAR.python` 或 `bash rebuild_bulk.sh POSCAR.command`。
已有输出文件不会被覆盖。用法与依赖见 [Bulk 保存与重建](ase-bulk-zh.md#4-保存与重建-poscar)。

## 重建已保存的Surface

Surface保存时自动生成两个脚本和surface.json；以下命令不打开GUI，输出目录必须不存在：

```bash
python rebuild_surface.py --output rebuilt_python
bash rebuild_surface.sh rebuilt_bash
p4v --surface-replay surface.json rebuilt_cli
```

Python需要ASE，可脱离p4vasp及原始体相文件；Bash/CLI需要p4vasp的ASE环境。
记录最终切面、超胞、真空、固定层和摆放参数，不包含完整VASP计算输入。
详见[Surface保存与重建](ase-surface-zh.md#4-文件与依赖)。

DOS分析还支持s/p/d/f：`p4v DOSCAR all p both -6 0 p.csv`。
多个壳层可用`s,p`；f分量负编号写`f_3,f_2,f_1`，正编号写`f0,f1,f2,f3`。
源文件缺少所选投影时报错，详见[轨道分析说明](dos-analysis-zh.md#spdf投影分析)。
