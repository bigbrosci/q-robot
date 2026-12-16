p4vasp
==========================

Copyright notes:

The original p4vasp software is distributed under the GNU General Public License version 2 (GPLv2).

Original project:

    p4vasp — A graphical user interface for VASP

    Website: http://www.p4vasp.at

Python 3 modernization and maintenance:

    This fork has been updated and maintained for Python 3 compatibility by

    Bigbrosci      (GitHub username)

    Whitehare2023  (GitHub username)

The modifications include:

    - Migration from Python 2 to Python 3

    - Dependency updates

    - Compatibility fixes for modern systems

    - Maintenance and bug fixes

All modifications remain distributed under the GNU General Public License v2 (GPLv2).

Source-code distributions
==========================

Dependency maintenance / 依赖维护
--------------------------------

The maintained dependency inventory, environment roles and read-only version snapshots live in
[doc/dependencies/README.md](../doc/dependencies/README.md).
It separates GUI, optional scientific workers, native/system libraries and build tools.
The existing platform scripts remain the installation/version authority; snapshots are not lockfiles.

维护者请从上述统一入口查看依赖分层及采集命令，不要把ASE／RDKit强行装进GTK解释器，
也不要照版本快照批量安装或卸载软件。新增、升级或移除依赖时同步清单和相关说明；
只有环境实际变化或换机/发布建立基线时才需要新快照。本次整理不改变下方安装流程。

Unified installation / 统一安装入口
--------------------------

From the checkout root, run the same command on Ubuntu, other Linux distributions,
and macOS (including WSL with a Linux distribution):

```bash
bash install/install.sh
```

统一入口 `install/install.sh` 会自动判断系统，无需手动选择 Ubuntu、其他 Linux 或 macOS 脚本。

| Detected system / 检测到的系统 | Installation flow / 安装流程 |
| --- | --- |
| Ubuntu, Debian and compatible derivatives | Install dependencies with apt, rebuild the native extension, then launch when a display is available. / 使用 apt 安装依赖，重新编译，有图形显示时启动。 |
| Other Linux distributions | Skip apt automatically, build using preinstalled dependencies, then launch when a display is available. / 自动跳过 apt，使用已安装的依赖编译并启动。 |
| macOS | Use the existing Homebrew installation, prepare `.venv-macos`, rebuild, and launch. / 使用原有 Homebrew 流程、准备 Python 环境、重新编译并启动。 |

**Other Linux / 其他 Linux：** This uses the preinstalled-dependency build workflow; it does not add automatic dnf/pacman/zypper
package installation. Install your distribution's equivalents of a C++ compiler,
Python 3 and development headers/config tool, SWIG, FLTK 1.3 development files,
OpenGL/GLU and X11 development files, GTK3/PyGObject/Cairo (including the GI Cairo
bridge), NumPy, and PyOpenGL first. The build reports missing requirements.
非 Debian 系 Linux 仍需先通过自身包管理器准备这些依赖；统一入口不会在其上误用 apt。

**macOS：** Install Xcode Command Line Tools (`xcode-select --install`) and
Homebrew first. The existing bootstrap reports missing prerequisites; it does
not automatically install Homebrew itself.

Useful options / 常用选项：

```bash
bash install/install.sh --help
bash install/install.sh --dry-run          # Show detection/command only; no changes
bash install/install.sh --no-launch        # Install and rebuild without opening GUI
bash install/install.sh --build-only       # Rebuild after git pull; no GUI launch
bash install/install.sh --skip-deps        # Use existing system packages
bash install/install.sh --deps-only        # Dependencies only: Ubuntu/Debian or macOS
bash install/install.sh --skip-science     # Do not set up the science environment (ASE, RDKit, pymatgen)
bash install/install.sh -- '/path with spaces/POSCAR'
```

Linux 和 macOS 统一使用：

```bash
bash install/install.sh
```

安装成功后，按末尾英文提示加载命令：macOS 常用的 zsh 执行 `source ~/.zshrc`，Bash 执行 `source ~/.bashrc`。

安装器按用户登录 shell（`$SHELL`）选择配置文件，zsh 使用 `${ZDOTDIR:-$HOME}/.zshrc`，其他 shell 沿用 `.bashrc`；仅提供 Bash/zsh 别名配置。显式 `P4VASP_SHELL_RC` 优先，末尾打印实际写入文件的 source 命令。新开的对应 shell 终端会自动读取配置，无需重复手动加载。不要使用 `source install.sh`；安装脚本仍通过 `bash install/install.sh` 执行。

配置使用独立标记区块，重复安装只更新该区块，保留其他内容；修改已有文件前在实际配置文件同目录备份，保留权限与符号链接。`--deps-only` 不配置别名；`--no-launch`／`--build-only` 成功后仍配置。失败会显示原因，不提示配置成功。

启动、结构查看与 top／side 图片导出命令见 [常用命令](../doc/usage_commands.md)。安装末尾只保留安装结果、对应配置文件的 `source` 下一步及该文档入口。

无显示环境时跳过预览并明确提示GUI未验证；`--no-launch`、`--build-only`、`--deps-only` 不打开界面。启动失败不会显示GUI成功，初始化超过60秒会退出。两秒预览仅验证启动，不代表完整功能或科学计算验证。日常 `bash bin/p4v.sh`／`p4v` 不会自动关闭。

**Science environment (1.15.0+).** At the end of a normal install (also `--no-launch`), the installer sets up
`.venv-science` with ASE, RDKit and pymatgen (`install/install-science.sh`) when it is missing or fails
`install/check-science.py`; on later installs it reports `ALREADY INSTALLED` and downloads nothing. It needs
internet access, Python ≥ 3.11 (`PYTHON=/path/to/python3` to choose another) and a few hundred MB. A failure is
shown in the summary as `Science environment: FAILED` but does not stop the installation; p4vasp still runs, and
`bash install/install-science.sh` can be rerun later. `--skip-science` turns the step off; `--deps-only` and
`--build-only` skip it. Ubuntu/Debian installs also add `python3-venv`.

**Conda (1.16.0+).** If Anaconda, Miniconda or Miniforge is found (`conda` on PATH, `$CONDA_EXE`, or the usual
folders such as `~/anaconda3`, `~/miniconda3`, `~/miniforge3`, `/opt/conda`), the installer puts these packages into
a conda environment named `p4vasp` (Python 3.12 from conda-forge, the same pinned packages as `.venv-science`) and
records its Python in `.science-python`; p4vasp uses it automatically. The GTK interface still runs on the system
Python (the native extension is compiled for it), so you do not need to activate the environment. If conda fails,
the installer falls back to `.venv-science`. `--no-conda` always uses `.venv-science`. By hand:

```bash
bash install/install-science-conda.sh
```

`P4VASP_CONDA_ENV=myname` chooses another environment name; `bash install/install-science-conda.sh --find` shows which conda it found.

**Intel Macs (1.16.4+).** PyPI no longer has RDKit or pymatgen-core for macOS x86_64 (also an Intel Anaconda running under Rosetta on Apple Silicon). There the science environment needs conda: RDKit and pymatgen come from conda-forge, ASE from pip, and `install/install-science.sh` hands over to `install-science-conda.sh`. Without conda it stops and asks you to install Miniforge.

科学环境（1.15.0 起）：正常安装（含 `--no-launch`）结束时，若 `.venv-science` 不存在或检查不通过，安装器自动运行 `install/install-science.sh` 安装 ASE、RDKit、pymatgen；再次安装时显示 `ALREADY INSTALLED`，不重复下载。需要联网、Python ≥ 3.11（可用 `PYTHON=/path/to/python3` 指定）和几百 MB 空间。失败时总结里显示 `Science environment: FAILED`，但不会中断安装，p4vasp 照常可用，之后可再运行 `bash install/install-science.sh`。`--skip-science` 跳过这一步；`--deps-only`、`--build-only` 也不安装。Ubuntu/Debian 额外安装 `python3-venv`。

conda（1.16.0 起）：若检测到 Anaconda、Miniconda 或 Miniforge（PATH 中的 `conda`、`$CONDA_EXE`，或 `~/anaconda3`、`~/miniconda3`、`~/miniforge3`、`/opt/conda` 等常见位置），安装器把这些库装进名为 `p4vasp` 的 conda 环境（conda-forge 的 Python 3.12，库版本与 `.venv-science` 相同），并把其 Python 路径写入 `.science-python`，p4vasp 自动使用。GTK 界面仍用系统 Python（原生扩展按它编译），不需要 `conda activate`。conda 失败时自动改用 `.venv-science`；`--no-conda` 始终用 `.venv-science`。手动安装：`bash install/install-science-conda.sh`；`P4VASP_CONDA_ENV=名字` 改环境名，`--find` 显示找到的 conda。

Intel Mac（1.16.4 起）：PyPI 已不再提供 macOS x86_64 的 RDKit 和 pymatgen-core（Apple Silicon 上用 Rosetta 运行的 Intel 版 Anaconda 也一样）。这时科学环境需要 conda：RDKit、pymatgen 从 conda-forge 安装，ASE 用 pip，`install/install-science.sh` 会自动转交 `install-science-conda.sh`；没有 conda 时会停下并提示安装 Miniforge。

`--skip-apt` and `--skip-brew` are aliases for `--skip-deps` at the unified entry.
macOS still prepares its Python environment and OpenGL bindings with
`--skip-deps` / `--build-only`, as in the existing bootstrap.
`--deps-only` is rejected on unsupported Linux package-install routes, rather
than reporting a successful dependency installation.

The default flow **rebuilds the native extension**. After updating source on
another computer, rebuilding is required for features such as Shift-drag atom
selection; `git pull` alone does not update a locally compiled `_cp4vasp` library.
Avoid `--skip-build` when upgrading native features.

Linux installation can finish without a graphical display; launch later with
`bash bin/p4v.sh`. WSL GUI use needs a working WSLg/X11 display connection.

The obsolete platform-specific entry wrappers have been removed. Use
`install/install.sh` for installation and `bin/p4v.sh` for daily startup.
For dependency-only installation, use `bash install/install.sh --deps-only`.
The scripts under `install/` remain internal installation/build backends. Advanced testing can
set `P4VASP_OS_RELEASE` to an alternate os-release file; normal installation
reads `/etc/os-release` and identifies the kernel with `uname -s`.

## Windows native build / Windows 原生构建试验

已提供实验性独立目录打包入口，并在本机完成移出 MSYS2 目录后的运行检查；干净机验证尚未完成。
原生源码构建请使用独立的 Windows 源码副本，
不要在 Linux/macOS 工作副本上编译：构建会生成平台专用对象、SWIG wrapper 和 Python proxy。

在 MSYS2 **UCRT64** 终端中，完成 `pacman -Syu` 后安装：

```bash
pacman -S --needed git make \
  mingw-w64-ucrt-x86_64-gcc mingw-w64-ucrt-x86_64-swig \
  mingw-w64-ucrt-x86_64-python mingw-w64-ucrt-x86_64-python-gobject \
  mingw-w64-ucrt-x86_64-gtk3 mingw-w64-ucrt-x86_64-python-cairo \
  mingw-w64-ucrt-x86_64-python-numpy mingw-w64-ucrt-x86_64-python-pyopengl \
  mingw-w64-ucrt-x86_64-fltk
# 在独立 Windows 源码根目录执行：
bash install/build-windows-py3.sh
```

构建会检查 GTK/Cairo 和 `_cp4vasp` 导入。通过后可尝试双击 `bin\p4v-windows.cmd`；
它依赖本机 MSYS2（默认 `C:\msys64`，可用 `P4VASP_MSYS2` 指定其他位置），不是便携安装包。
失败时保留终端错误。启动器的 `--help` 调用已验证，双击 GUI 交互尚待验收。

2026-10-29 本机 Windows 编译和链接成功，但导入被 Application Control 策略拦截。
CodeIntegrity 日志事件 3077/3033 指向新编译的 `.pyd`。需由有权限的管理员确认签名或批准要求，
再继续导入和 GUI 测试；不要把这个结果当作 DLL 缺失或 p4vasp 已在 Windows 运行成功。
本次没有修改安全策略。详细结果见 [更新记录](../agent/update_history/update_2026_10_29.md)。

同日后续：用户报告关闭拦截功能后，原有扩展导入成功，57 个基础测试、31 个 GTK 面板启动检查通过。
主界面加载合成 POSCAR、原生分子绘制、POSCAR 保存重读和当前视角 PNG 导出通过，截图已检查。
这些是本机开发环境验证，不代表独立 EXE、签名或其他电脑验证通过；助手没有修改系统安全设置。
本机试用入口为 `C:\msys64\home\lqlhz\p4vasp-windows\p4v-windows.cmd`，路径仅属此设备。

### Portable folder / 独立目录版

在原生扩展已构建通过的 Windows 源码根目录，用 UCRT64 执行：

```bash
pacman -S --needed mingw-w64-ucrt-x86_64-pyinstaller
bash install/package-windows.sh
```

输出为 `dist/windows/p4vasp/`。保留完整目录，双击 `p4vasp.exe`；
`p4v.exe`（1.0.7 前名为 `p4vasp-console.exe`）用于报错和命令行导出；可选把该文件夹加入用户 PATH，之后任意目录可直接输入 `p4v`（步骤见包内 `README.txt`）。不能只复制 EXE 或删除 `_internal/`。
构建包含 Python、GTK/Cairo、原生扩展、NumPy、项目资源和依赖许可证；不包含用户计算文件。
窗口版仅为旧回调提供空输出流，不恢复自动日志文件。

从 Windows PowerShell 可进行合成检查，输出目录必须是新目录或空目录：

```powershell
.\p4v.exe --check-runtime C:\实际位置\new-runtime-check
.\p4v.exe --check-gui C:\实际位置\new-gui-check
```

诊断会打开测试窗口、保存截图/合成结构/JSON 报告并退出进程，不验证完整正常退出。
2026-10-29 已在本机“下载”目录中清空 MSYS2/Python 环境变量后验证：40 个 Glade 资源加载、
全部注册 applet 模块导入、原生绘制、POSCAR 保存重读、PNG 与 preset 导出、实际 GUI 启动。
运行中的 GUI 模块清单未发现来自 `C:\msys64` 的 DLL。这不是另一台无开发环境电脑的独立验证。

本机便携版：`C:\Users\lqlhz\Downloads\p4vasp-portable-20261029\p4vasp.exe`，
同级 ZIP 可用于整目录迁移。尚未代码签名、制作安装器或通过干净 Windows 设备验收；
GLUT k 点查看器和外部数据库未验证。Windows 图片重放生成 `.ps1`，受 PowerShell 执行策略约束；
本机最初禁止脚本执行，用户随后自行设置 CurrentUser RemoteSigned，原有重放脚本实测通过。
其他设备需独立检查策略；也可直接使用控制台 EXE 的 `--preset` 功能。

### Publishing a Windows release / 发布 Windows 版

For the one-click update in the Windows package (1.7.0), each GitHub Release `vX.Y.Z` must carry the ZIP `p4vasp-X.Y.Z-….zip` from `dist/windows-releases/` **and** its `.zip.sha256`, both unchanged; a release without them is not offered to Windows users.

Windows 安装包的一键更新（1.7.0 起）要求每个 GitHub Release `vX.Y.Z` 附上 `dist/windows-releases/` 中的 `p4vasp-X.Y.Z-….zip` **和** 同名 `.zip.sha256`，两者都不改名不改内容；没有附件的版本不会提示 Windows 用户。

### Update from Git / 从 Git 一键更新 Windows 版

完整日常步骤见 [Linux → Windows 更新操作流程](../doc/windows-update-workflow-zh.md)，
包含如何进入目录、确认成功、人工验收、替换和保留旧版。

先将 Linux 上需要同步的修改提交并推送到 `origin/p4vasp-py3`。Windows 更新只能取得已发布的提交，
不会读取 Linux 未提交的文件。本机已建立新的 Git checkout：`C:\msys64\home\lqlhz\p4vasp-checkout`。
原 `p4vasp-windows` 仍为历史源码副本，保留现有可用程序；不要在那个目录运行 `git pull`。

打开 **MSYS2 UCRT64**，执行：

```bash
cd /home/lqlhz/p4vasp-checkout
bash install/update-windows.sh
```

一键入口核对 origin、分支及干净工作树，使用 `git pull --ff-only`；有本地修改、远程/分支不符、
合并冲突或网络错误时停止，不重置或自动暂存文件。随后从提交创建独立源码副本，重新编译和打包，
清空开发环境变量后运行合成 runtime/GUI 检查（会短暂打开测试窗口）。成功后在
`dist/windows-releases/` 保存独立版本目录、ZIP 和 SHA-256，版本目录含 `SOURCE-COMMIT.txt`。
不覆盖旧版，也不自动替换“下载”文件夹里的便携版。

```bash
bash install/update-windows.sh --check          # 只读核对，不拉取、不编译
bash install/update-windows.sh --build-current  # 不拉取，构建当前干净提交
```

Since 2026-12-15 every release is built and published automatically by GitHub Actions (`.github/workflows/release-windows.yml`) when a new version reaches `p4vasp-py3`; building by hand is only needed for a local test. / 2026-12-15 起，新版本推送到 `p4vasp-py3` 后由 GitHub Actions 自动构建并发布 Windows 安装包；手动构建只用于本地测试。

构建日志和源码副本保存在 `build/windows-update/`；失败时保留证据，未通过的目录会标记失败，
不会作为成功 ZIP 交付。诊断不代表完整人工工作流、正常退出、签名或干净设备验收。
Python/C++/资源变化统一重编译打包；本机依赖更新不包含在该脚本内，缺依赖时按前文安装。
旧构建与 ZIP 会占用磁盘，确认不再需要后再自行清理。

2026-10-29 已在上述新 checkout 实跑完整更新流程成功：构建提交 `877fb28`，
冻结 runtime/GUI 检查、ZIP CRC/SHA-256 和构建后干净工作树核对通过。
本机成功版本为 `dist/windows-releases/p4vasp-20261029-003727-877fb283-9k24i9wj/`；
该结果不替代另一台干净 Windows 电脑的验收。

## Changing computers / 换机接续

从新设备的实际 checkout 根目录开始，先读 [AGENTS.md](../AGENTS.md) 和
[memory.md](../agent/memory.md) 的接手检查点，再按任务查看历史证据。不要直接照搬旧电脑的绝对路径。

1. 核对 `pwd`、`git status --short`、`git branch --show-current` 和 `git remote get-url origin`。
   本项目发布目标为 `p4vasp-py3` / `https://github.com/p4vasp/p4vasp.git`（2026-12-12 由 bigbrosci/p4vasp 迁入 p4vasp 组织，旧仓库只读；网站 https://p4vasp.github.io）。旧 checkout 运行 `git remote set-url origin https://github.com/p4vasp/p4vasp.git`。
   有本地修改时先保留并核对差异，不自动覆盖或重置。
2. 获取完整源码与资源；不能只复制一个 applet 或 Python 脚本。保留 `lib/`、`src/`、
   `data/`、`install/` 和项目入口文件。不要复用另一台机器的 `.venv-macos` 或已编译原生扩展；
   依照本页安装流程重建。云盘可见文件名不等于内容已离线可读。
3. 新设备首次安装用 `bash install/install.sh --no-launch`；依赖已经准备好、仅更新源码时可用
   `bash install/install.sh --build-only`。以下为待执行建议，不代表新设备已安装或编译成功。
4. 安装完成后用 `bash bin/p4v.sh` 检查启动，并按任务运行
   [GTK3 与原生选择检查](../doc/GTK3-migration.md#verification)。无显示环境时可先按
   [导出指南](../doc/render-cli.md) 检查无窗口 PNG；导出成功不能代替 GUI 检查。
5. 在 memory 接手检查点记录日期、平台/设备（未知写未标识）、实际检查范围、失败或未验证项。
   Linux 通过不能代替 macOS、HiDPI 或另一台电脑的验证。

迁移用户计算数据时应独立保存所需 POSCAR/CONTCAR、INCAR、KPOINTS、POTCAR 等实际输入，
不随代码提交这些文件或凭据。图片重放需要配套的 `.POSCAR`、`.view.json` 和
`command_for_*.sh`，其中结构快照不保存选择性动力学标记或完整计算设置，不能替代计算输入。
详见 [重放说明](../doc/render-cli.md)。
保存的命令脚本含生成设备的绝对路径，换机后应核对并改用本机入口，例如在新 checkout 根目录运行
`bash bin/p4v.sh /实际位置/model.png.POSCAR -o /实际位置/replayed.png --preset /实际位置/model.png.view.json`。
以上路径为待替换示例，不能直接当作本机已有文件。

Rebuild the environment and native extension on the destination machine. Keep complete source/resource
dependencies and any replay companions together; saved images and replay geometry do not replace
calculation inputs. Record destination-machine checks separately from historical results.

Starting with the magic `p4v` command
--------------------------

Run `bash install/install.sh`, then use the source command printed at the end.
The installer selects the rc file from `$SHELL`: zsh uses `${ZDOTDIR:-$HOME}/.zshrc`
(normally `source ~/.zshrc` on macOS); Bash uses `~/.bashrc`.
`P4VASP_SHELL_RC` overrides the destination. New matching shell terminals load
the alias automatically. See [usage commands](../doc/usage_commands.md).

GTK3 GUI runtime
--------------------------

The GUI now uses GTK3/PyGObject and Cairo. On Ubuntu/Debian, existing installations
may need the Cairo bridge package:

```bash
sudo apt-get install python3-gi python3-gi-cairo python3-cairo gir1.2-gtk-3.0
```

See [GTK3 migration and verification](../doc/GTK3-migration.md) for details and GUI tests.

## 无窗口导出 PNG / Headless PNG export

```bash
bash bin/p4v.sh POSCAR -o top.png
bash bin/p4v.sh POSCAR -o rotated.png --rotate=30x,-20y,10z --size 1200x900
```

配置 `p4v` 别名后也可使用 `p4v POSCAR -o top.png`。无需启动 GUI 或显示服务器；依赖安装流程已包含的 NumPy 和 pycairo。更多视角、透明背景和覆盖选项见 [图片导出指南](../doc/render-cli.md)。
With the alias configured, use `p4v POSCAR -o top.png`. No GUI or display server is needed. See the [rendering guide](../doc/render-cli.md) for options and rendering limitations.

## 可选：SMILES 气相结构生成

XYZ 本地分子库及其他原有功能不依赖 RDKit。需要在 gas phase 中通过 SMILES 生成并初步优化结构时，可在源码仓库执行：

```bash
bash install/install-science.sh
```

依赖安装在独立 `.venv-science`，不替换 GTK 应用的 Python；运行时按需启动隔离计算进程。也可设置 `P4VASP_SMILES_PYTHON` 指向已有 RDKit 的 Python。当前仅本机 Linux 验证，完整操作及平台限制见 [SMILES 气相建模](../doc/smiles-gas-phase-zh.md)。

## Optional ASE bulk builder / 可选ASE体相建模

For Models → bulk, run `bash install/install-science.sh` from the checkout. This installs ASE, RDKit and pymatgen into `.venv-science` without changing the GTK interpreter. The GUI starts one bounded worker only when building; `P4VASP_ASE_PYTHON` can select an existing compatible interpreter. Windows packages use a separately frozen scientific worker; see the dated release evidence below. See [bulk usage](../doc/ase-bulk-zh.md).

Models → bulk使用前，在项目目录运行 `bash install/install-science.sh`，安装独立ASE环境，不替换GTK解释器。当前维护设备已安装；其他设备需自行安装并核验。详见[体相建模说明](../doc/ase-bulk-zh.md)，Windows新版包含独立科学worker，具体版本与验证范围见[交付记录](../doc/windows-update-workflow-zh.md)。

## Windows bundled scientific libraries / Windows随包科学依赖

The Windows packaging pipeline now builds a private official-CPython model-worker with ASE, RDKit and pymatgen, separate from the UCRT64 GTK runtime. Exact package pins are maintained in `install/windows/prepare_model_env.py`. First build prepares an isolated cache from Python.org/PyPI; users need no external Python or PATH configuration. Keep the full folder including model-worker. Frozen --check-models validates GUI generation/preview/export/cancellation, Surface replay and s/p/d/f DOSCAR/XML analysis; successful delivery evidence is recorded in the dated update.

Windows打包流程已加入独立ASE／RDKit／pymatgen科学计算程序，首次构建下载专用缓存，不改系统Python。运行时自动调用，用户无需配置解释器路径；保留整个目录及model-worker。整包构建／交付以当日更新记录实际结果为准，11月1日旧包不因此自动获得依赖。


Current native build / 当前原生构建入口
-------------------------------------

From the repository root:

```bash
bash install/install.sh
# Rebuild only, without system package installation or GUI launch:
bash install/install.sh --build-only
```

Platform wrappers use `install/build-unix-py3.sh`, which compiles src/ and
odpdom/ sources directly. The obsolete Python 2 files `src/Makefile`,
`src/Makefile.MacOS`, `odpdom/Makefile` and their dedicated
`src/Configuration.mk` were removed on 2026-11-14. Their history remains in Git;
the transitional P4VASP_ALLOW_LEGACY_BUILD flag no longer applies.

本分支统一使用以上安装/重编译命令。四个旧构建文件已删除，历史内容可从Git查阅；
C++/ODP源码、生成包装文件位置和当前构建脚本保留原位。其他历史脚本和旧界面资源
仍需逐项评估，不代表所有旧依赖已清理。


旧`data/glade/`及`util.loadGlade_old`已于2026-11-14移除；当前界面使用
`data/glade2/`和GTK3适配器，无需安装libglade。外部插件若使用旧加载函数，
需迁移到现行布局和`util.loadGlade`，不能直接假定旧布局兼容。历史文件可从Git查阅。
现有Windows发行包需在后续重新构建才会反映本次资源清理。


Surface与Bulk复用已有ASE环境和安装命令，不新增pymatgen依赖。表面切面、真空及底层固定操作见[ASE表面建模](../doc/ase-surface-zh.md)。本次未更新Windows便携包。

## Optional pymatgen DOS analysis environment

From the checkout root, run:

```bash
bash install/install-science.sh
```

This creates `.venv-science` for ASE, RDKit and pymatgen, separately from GTK, installs the
versions specified in `install/science-requirements.txt` and checks the DOS-analysis and VASP-reader
imports. Python 3.11 or newer with venv/pip is required; select another Python
with `PYTHON=/path/to/python3 bash install/install-science.sh`. Internet access
is needed. This Bash installer targets Linux/WSL and macOS; it does not modify
or rebuild Windows EXE packages. For the integrated analysis controls and scientific definitions, see
[the DOS analysis guide](../doc/dos-analysis-zh.md).
After an actual installation, record its dependency baseline using:

```bash
.venv-science/bin/python tools/dependency_snapshot.py --profile science --output /tmp/p4vasp-pymatgen-baseline.json
```

Choose a new output filename if it already exists. The snapshot is metadata,
not a functional DOS-analysis test. Official package information:
https://pypi.org/project/pymatgen/

2026-11-23 Windows新版含Surface及pymatgen s/p/d/f DOS分析，当前设备的冻结成品检查通过；安装目录、ZIP及验证范围见[Windows更新流程](../doc/windows-update-workflow-zh.md)。

## Updates / 更新

Once a day p4vasp looks for a newer version tag on GitHub and shows a red-dot **Update X.Y.Z** item in the menu bar (V2: a button in the header bar). In a Git checkout **Update now** pulls the checkout's own branch, `p4vasp-py3` for 1.x and `gtk4` for V2 (fast-forward only) and offers a restart; if it says the native part changed, run `bash install/install.sh --skip-deps` before restarting. Local changes or local commits stop the update with a message: run `git status`, then update by hand. In the Windows package **Update now** downloads the new release ZIP, checks its SHA-256 and unpacks it next to the p4vasp folder; **Restart p4vasp** closes p4vasp, puts the new version in place of the folder (same path) and opens it; the old version stays next to it as `<folder>.previous-<version>` until the next update. Close other p4vasp windows and Explorer windows showing the folder first. Elsewhere, **Update now** opens the download page. **About → Check for updates…** checks at once and turns the daily check on or off. To turn the automatic check off without the window: `export P4VASP_NO_UPDATE_CHECK=1`.

p4vasp 每天一次在 GitHub 查新版本 tag，有新版本时菜单栏出现带红点的 **更新 X.Y.Z**。Git 源码安装中 **立即更新** 只快进地拉取本目录的分支（1.x 为 `p4vasp-py3`，V2 为 `gtk4`），然后可重启；提示原生部分有改动时，重启前运行 `bash install/install.sh --skip-deps`。有本地修改或本地提交时不会更新并说明原因，请先 `git status` 再手动更新。Windows 安装包中 **立即更新** 下载新版本 ZIP、校验 SHA-256 并解压到 p4vasp 文件夹旁边，**重启 p4vasp** 关闭程序、把新版本放到原文件夹的位置（路径不变）并打开；旧版本保留为旁边的 `<文件夹>.previous-<版本>`，到下次更新为止。更新前请关闭其他 p4vasp 窗口和打开着该文件夹的资源管理器窗口。其他安装方式打开下载页。**About → 检查更新…** 立即检查，并可关闭每日检查。

## Optional AI features (Linux/macOS) / 可选 AI 功能

From the checkout root / 在源码根目录执行：

```bash
bash install/install-ai.sh
```

This installs the official `anthropic` SDK for the cloud AI assistant (**AI chat → AI assistant → Cloud: Claude**) into `.ai-packages/pyX.Y`, for the same Python that `bin/p4v.sh` uses (`.venv-macos` on macOS, `/usr/bin/python3` on Linux; set `PYTHON=...` for another). It uses `pip install --target`, so it also works with Homebrew or Ubuntu system Python that refuse a plain `pip install` (PEP 668). p4vasp finds the folder at start; restart p4vasp after installing. Then sign in once with `ant auth login` (recommended), or set `ANTHROPIC_API_KEY`, or save the key in `~/.p4vasp/anthropic_api_key` (`chmod 600`). After a Python upgrade, run the script again.

云端 Claude 助手所需的 `anthropic` 包装到 `.ai-packages/pyX.Y`，使用与 `bin/p4v.sh` 相同的 Python；用 `pip --target`，所以 Homebrew/Ubuntu 系统 Python 拒绝普通 `pip install` 时也能装。装后重启 p4vasp，再用 `ant auth login` 登录（推荐）或设置 `ANTHROPIC_API_KEY`。Python 升级后需重跑一次。

- Local assistant (**Local: Ollama**): install Ollama from ollama.com and pull a model with tool calling (for example `ollama pull qwen3`); nothing from this script is needed, and nothing leaves the computer. p4vasp asks Ollama for a 16384-token context, which the tool list needs; change it with `ollama_context` in `~/.p4vasp/ai_settings.json`. A model of 30 GB or more needs that much GPU memory or answers very slowly; a model of about 5-10 GB (such as `qwen3:8b`) suits most computers. / 本地助手只需安装 Ollama 并下载支持工具调用的模型。p4vasp 向 Ollama 请求 16384 token 上下文（工具列表需要），可在 `~/.p4vasp/ai_settings.json` 的 `ollama_context` 中修改；30 GB 以上的模型需要相应显存，否则很慢，一般电脑用 5-10 GB 的模型（如 `qwen3:8b`）即可。
- AI pre-relax (**Models → AI pre-relax**, `p4v relax`): EMT works with the science environment (`bash install/install-science.sh`); MACE or UMA force fields: `bash install/install-mlip.sh mace` (or `fairchem`; add `--cpu` without a GPU). / AI 预优化：EMT 用科学环境，MACE/UMA 力场用 `install-mlip.sh`。
- DeepSeek, Qwen and other OpenAI-compatible services (**Cloud: DeepSeek / Qwen (OpenAI-compatible)**, 1.11.0 and later): nothing to install. In **Settings…** pick the service (or **Other** and type the address and model name), paste the API key from the service's website and press **Apply**. The key is saved in `~/.p4vasp/api_keys.json`, readable only by you; `DEEPSEEK_API_KEY`, `DASHSCOPE_API_KEY` or `OPENAI_API_KEY` work too. Claude always uses the cheapest model (Haiku) with prompt caching. / DeepSeek、通义千问等 OpenAI 兼容服务（1.11.0 起）无需安装：在 **设置…** 里选服务（或选 **其他** 填地址和模型名），粘贴从服务网站获取的 API 密钥并点 **应用**。密钥保存在 `~/.p4vasp/api_keys.json`，只有你能读取；也可用上述环境变量。Claude 始终使用最便宜的 Haiku，并开启提示缓存。
- Windows package (1.7.1 and later): the cloud assistant works; its requests go through the bundled model worker (`model-worker\p4vasp-model-worker.exe --anthropic`), which carries the SDK. Local: Ollama works too. / Windows 安装包（1.7.1 起）可用云端助手：请求经自带的模型 worker 发出（worker 内含 SDK）；本地 Ollama 同样可用。
