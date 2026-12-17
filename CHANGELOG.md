# Changelog / 版本记录

p4vasp-py3 uses [Semantic Versioning](https://semver.org/): `MAJOR.MINOR.PATCH`.
The number lives in one place, `lib/p4vasp/version.py`; About and `p4v --version` show it.
Detailed notes per day stay in `agent/update_history/`.

p4vasp-py3 使用语义化版本号 `主.次.修订`。版本号只写在 `lib/p4vasp/version.py`，About 窗口和 `p4v --version` 显示它；每日详细记录仍在 `agent/update_history/`。

## Rules / 规则

1.0.0 was released on 2026-12-11. From then on:
1.0.0 已于 2026-12-11 发布。此后：

Every published update gets a new version. 每次发布更新都升一个版本号：

| Change / 改动 | Bump / 升级 | Example / 例 |
|---|---|---|
| Bug fix, wording, docs, tests; rearranging existing menus or pages without adding a function / 修 bug、文字、文档、测试；整理现有菜单或页面但不增加功能 | PATCH 修订号 | 1.0.0 → 1.0.1 |
| New function the user asked for / 用户要求的新功能 | MINOR 次版本 | 1.0.1 → 1.1.0 |
| Breaking: settings, saved files or commands no longer compatible / 不兼容：设置、保存文件或命令无法沿用 | MAJOR 主版本 | 1.1.0 → 2.0.0 |

Steps for each update / 每次更新的步骤:

1. Set `VERSION` and `RELEASE_DATE` in `lib/p4vasp/version.py`. 改 `lib/p4vasp/version.py`。
2. Add a section at the top of this file. 在本文件顶部加一节。
3. Write the update note and update `agent/memory.md`. 写更新记录、更新 memory。
4. Commit, then tag the commit `vX.Y.Z` and push the branch and the tag. 提交，打 tag `vX.Y.Z`，推送分支和 tag。
5. Windows packages built from a tagged commit carry `VERSION.txt`. 从该提交打的 Windows 包内含 `VERSION.txt`。

Several changes made together in one update share one version; use the highest bump among them.
同一次更新包含多项改动时只升一次，按其中最高的级别。

## [1.18.3] - 2026-12-17

### Changed / 变更
- AI assistant: new files are organised one folder per system. A new structure is saved as `p4vasp_ai/<system>/POSCAR` (e.g. `p4vasp_ai/Pt_bulk/POSCAR`), its INCAR, KPOINTS and POTCAR go into that same folder so it is ready to run, pictures go beside the structure they show, and saved conversations go into `p4vasp_ai/chats`. Before, every file landed loose in `p4vasp_ai` and the inputs in folders such as `Pt_bulk_vasp_inputs_2`. Existing files are not moved.
  AI 助手：新文件按体系分文件夹存放。新结构保存为 `p4vasp_ai/<体系>/POSCAR`（如 `p4vasp_ai/Pt_bulk/POSCAR`），INCAR、KPOINTS、POTCAR 放在同一文件夹中，可直接提交计算；图片放在所示结构旁边；保存的对话放在 `p4vasp_ai/chats`。以前所有文件都散放在 `p4vasp_ai`，输入文件放在 `Pt_bulk_vasp_inputs_2` 这类文件夹里。已有文件不会移动。

## [1.18.2] - 2026-12-17

### Fixed / 修复
- AI assistant: with the p4vasp program folder as its folder it refused to build structures ("I can't write into it") and asked for an AI folder that cannot be chosen. It now builds as asked (new files go into `p4vasp_ai`); to look at an existing run, open one of its files with File › Open.
  AI 助手：当前文件夹是 p4vasp 程序文件夹时，它会拒绝构建结构（“不能写入”），并要求选择一个并不存在的 AI 文件夹。现在照常构建（新文件放在 `p4vasp_ai`）；要查看已有计算，用 File › Open 打开该计算中的一个文件。

## [1.18.1] - 2026-12-17

### Fixed / 修复
- AI chat: opening a structure the assistant made (in `p4vasp_ai/`) or one from a direct subfolder (an NEB image) showed an empty chat, because each folder has its own conversations. The conversation in use now carries on; other folders still have their own.
  AI chat：打开助手生成的结构（在 `p4vasp_ai/` 中）或直接子文件夹中的结构（如 NEB image）时，聊天变成空白，因为每个文件夹有自己的对话。现在继续当前对话；其他文件夹仍各有自己的对话。
- File › Open (or dropping a file on the window) while the AI chat page is shown now shows the structure. The AI chat button brings the conversation back.
  在 AI chat 页面时用 File › Open 打开文件（或把文件拖到窗口上），现在会切换到结构视图；点 AI chat 按钮即可回到原来的对话。

## [1.18.0] - 2026-12-16

### Added / 新增
- Bulk builder (Edit › Builder, `p4v bulk` and the AI tool `build_bulk`): new prototypes `rutile` and `anatase` for MX2 compounds such as TiO2 and SnO2 (parameters a, c, u; primitive or conventional cell). Anatase could not be built before, and the AI assistant used a wrong prototype instead.
  体相构建（Edit › Builder、`p4v bulk` 和 AI 工具 `build_bulk`）：新增 `rutile`（金红石）和 `anatase`（锐钛矿）原型，用于 TiO2、SnO2 等 MX2 化合物（参数 a、c、u；原胞或惯用晶胞）。之前无法构建锐钛矿，AI 助手会改用错误的原型。

### Fixed / 修复
- "No module named 'ase'" although the science environment was installed: p4vasp took a `.venv-science` without ASE (for example left by an earlier, unfinished install) before the conda environment that has ASE. It now uses the first environment that has the package, and the error names the Python that lacks ASE.
  已安装科学环境却报 “No module named 'ase'”：p4vasp 先选了没有 ASE 的 `.venv-science`（例如早先未装完留下的），而没有用装有 ASE 的 conda 环境。现在选第一个装有所需软件包的环境，报错时说明是哪个 Python 缺 ASE。
- AI assistant: it no longer opens other pages of the window to answer a question (for example "where are the outputs?"); it answers with file paths. It opens a page only when asked to open or show something.
  AI 助手：回答问题时（如“结果在哪里”）不再跳转到窗口的其他页面，而是给出文件路径；只有用户要求打开或显示时才打开页面。
- AI assistant: a repeated identical call gets the earlier result back with a note instead of using up the tool rounds; when it stops at the round limit it says you can type "continue". When the AI folder is the p4vasp program folder, p4vasp's own files are hidden and the assistant asks for the calculation folder.
  AI 助手：重复相同的调用会直接返回先前的结果并提示，不再耗尽工具轮数；达到轮数上限时提示可输入 “continue” 继续。AI 文件夹是 p4vasp 程序文件夹时，隐藏 p4vasp 自身的文件，并请用户选择计算文件夹。

## [1.17.0] - 2026-12-16

### Added / 新增
- AI assistant works more like an experienced user: new instructions tell it to look at the files first, plan multi-step jobs and check each result, and give VASP know-how (comparing energies, ENCUT, smearing, k-points, slabs and dipole correction, magnetism, electronic convergence problems, frequencies, NEB, common errors). Same for Claude, DeepSeek/Qwen and Ollama.
  AI 助手更像有经验的用户：新的系统提示要求先看文件、分步规划并逐步检查结果，并加入 VASP 常识（能量比较、ENCUT、展宽、k 点、表面与偶极修正、磁性、电子步不收敛、频率、NEB、常见报错）。Claude、DeepSeek/通义和 Ollama 共用。
- New AI tool `check_calculation`: one call tells whether a run finished, whether the relaxation converged or stopped at NSW, which ionic steps hit NELM, the last energies and largest force against EDIFFG, VASP error messages in OUTCAR and the job logs (ZBRENT, EDDDAV, BRMIX, IBZKPT, time limit, out of memory, …) with a hint for each, and one line per NEB image.
  新 AI 工具 `check_calculation`：一次检查计算是否结束、优化是否收敛或停在 NSW、哪些离子步达到 NELM、最后能量和最大力是否满足 EDIFFG、OUTCAR 和作业输出里的 VASP 报错（ZBRENT、EDDDAV、BRMIX、IBZKPT、超时、内存不足等）及处理建议，NEB 每个 image 一行。
- New AI tool `search_vasp_file`: finds lines in OUTCAR, OSZICAR, vasprun.xml or a job log, with line numbers and the lines after each match (first or last matches).
  新 AI 工具 `search_vasp_file`：在 OUTCAR、OSZICAR、vasprun.xml 或作业输出中查找文字，给出行号和其后若干行（最前或最后的匹配）。

### Changed / 修改
- The AI assistant can list subfolders and read any text file in the calculation folder and its subfolders (for example `01/OUTCAR` or `slurm-123.out`), the head or the tail of long files, without loading a large OUTCAR into memory. POTCAR and binary files are still never read.
  AI 助手可以列出子文件夹，读取计算文件夹及子文件夹中的任意文本文件（如 `01/OUTCAR`、`slurm-123.out`），长文件可读开头或结尾，大 OUTCAR 不再整个读进内存。POTCAR 和二进制文件仍然不读。

## [1.16.12] - 2026-12-16

### Changed / 修改
- Windows package has a short name: folder `p4vasp-1.16.12`, ZIP `p4vasp-1.16.12-windows.zip` (no date, commit or random suffix). The `-windows` part stays so one-click update in installed 1.7.0–1.16.11 still finds the package.
- Windows 安装包改用短名字：文件夹 `p4vasp-1.16.12`，ZIP `p4vasp-1.16.12-windows.zip`（去掉日期、提交号和随机后缀）。保留 `-windows`，已安装的 1.7.0–1.16.11 一键更新才能找到新包。

## [1.16.11] - 2026-12-16

### Fixed / 修复
- Windows one-click update: "Not updated: [Errno 2] No such file or directory: …coordination_geometries_files\O#6_explicit.json". The new version was unpacked into `<p4vasp folder>.update-X\unpacked\…`, and with a long folder name the deepest file passed Windows' 260-character path limit. The update now unpacks into a short folder `p4v-up-X\u` and uses long Windows paths (`\\?\`) while unpacking. Only updates started from 1.16.11 or later benefit; to update an older version, see the note below.
  Windows 一键更新：报 “Not updated: [Errno 2] No such file or directory: …O#6_explicit.json”。新版本原先解压到 `<p4vasp 文件夹>.update-X\unpacked\…`，文件夹名较长时，最深的文件超过 Windows 260 字符的路径上限。现在解压到短文件夹 `p4v-up-X\u`，并在解压时使用 Windows 长路径（`\\?\`）。只有从 1.16.11 及以后版本发起的更新受益；旧版本请先把 p4vasp 文件夹改成短名字（例如 `p4vasp`）再点更新，或手动下载 ZIP 解压到短路径。

## [1.16.10] - 2026-12-16

### Fixed / 修复
- Windows: since 1.16.6 the ⓘ marks (and some symbols such as ✓) showed as a box with a code number, because the new font list had no font with these symbols. Segoe UI Symbol and Segoe UI Emoji are now at the end of the list.
  Windows：自 1.16.6 起，ⓘ 标记（以及 ✓ 等符号）显示成带编码数字的方框，因为新的字体列表里没有包含这些符号的字体。现在在列表末尾加上 Segoe UI Symbol 和 Segoe UI Emoji。

## [1.16.9] - 2026-12-16

### Changed / 修改
- Acknowledgment: the Windows Chinese font fixes of both 1.16.6 and 1.16.8 are credited to 万里云-激发态's suggestion (About › Acknowledgment and the ⓘ next to the AI assistant's question box).
  致谢：1.16.6 和 1.16.8 的 Windows 中文字体修复都记在 万里云-激发态 的建议名下（About › Acknowledgment 及 AI 助手提问框旁的 ⓘ）。

## [1.16.8] - 2026-12-16

### Fixed / 修复
- Windows: Chinese characters of uneven height and style (missing glyphs replaced by another font) also on the startup screen, in labels of the structure view and in monospace text boxes (INCAR preview, summaries). These use their own font, so 1.16.6 did not reach them; they now also fall back to Microsoft YaHei UI and the bundled Noto Sans SC (monospace: Consolas first).
  Windows：开始界面、结构视图中的文字标签以及等宽文本框（INCAR 预览、摘要等）里的中文也会高低不平（缺字被另一种字体替换）。这些地方使用自己的字体，1.16.6 没有覆盖；现在同样改用微软雅黑 UI 和自带的思源黑体（等宽框先用 Consolas）。

## [1.16.7] - 2026-12-16

### Changed / 修改
- Acknowledgment: 万里云-激发态 suggested the Windows Chinese input and font fix (1.16.6); a ⓘ next to the AI assistant's question box says so.
  致谢：Windows 中文输入和中文字体的修复（1.16.6）来自 万里云-激发态 的建议；AI 助手提问框旁加 ⓘ 标记。

## [1.16.6] - 2026-12-16

### Fixed / 修复
- Windows: Chinese can now be typed with the Windows input method (for example in the AI assistant). GTK used its own simple input method unless Windows itself ran in Chinese; p4vasp now asks for the Windows IME (`GTK_IM_MODULE=ime`, unless you set another value).
- Windows: Chinese text uses Microsoft YaHei UI (then the bundled Noto Sans SC) after the system font, instead of a mismatched fallback font.
  Windows：现在可以用 Windows 输入法输入中文（例如 AI 助手）。此前除非 Windows 本身是中文系统，GTK 会用自带的简单输入法；现在 p4vasp 指定使用 Windows 输入法（`GTK_IM_MODULE=ime`，用户自己设置的值优先）。
  Windows：中文改用微软雅黑 UI（其次是自带的思源黑体 Noto Sans SC），不再显示风格不一致的替代字体。

## [1.16.5] - 2026-12-16

### Changed / 修改
- AI assistant settings: after a DeepSeek/Qwen API key is applied, the emptied key box now reads "✓ Key saved (…abcd) — paste a new one to replace it" (only the last 4 characters), or names the environment variable in use, so it is clear the key was stored.
  AI 助手设置：DeepSeek／Qwen 的 API 密钥点 Apply 后，清空的输入框里显示“✓ 密钥已保存（…abcd）—— 粘贴新密钥即可替换”（只显示末 4 位），使用环境变量时显示变量名，让用户知道密钥已保存。

## [1.16.4] - 2026-12-16

### Fixed / 修复
- Intel Macs (or an Intel Anaconda under Rosetta): `install/install-science.sh` failed with `No matching distribution found for rdkit==2026.9.2`, because PyPI no longer has RDKit or pymatgen-core wheels for macOS x86_64. On such a Python the science environment now uses conda: RDKit and pymatgen come from conda-forge, ASE from pip. `install-science.sh` hands over to `install-science-conda.sh` when conda is installed, and otherwise says to install Miniforge.
  Intel Mac（或在 Rosetta 下运行的 Intel 版 Anaconda）：`install/install-science.sh` 报 `No matching distribution found for rdkit==2026.9.2`，因为 PyPI 已不再提供 macOS x86_64 的 RDKit 和 pymatgen-core。现在这类 Python 改用 conda：RDKit、pymatgen 从 conda-forge 安装，ASE 用 pip。装有 conda 时 `install-science.sh` 自动转交 `install-science-conda.sh`，没有 conda 时提示安装 Miniforge。

## [1.16.3] - 2026-12-16

### Fixed / 修复
- `install/install-science-conda.sh`: after creating the conda environment `p4vasp` it stopped with `line 36: : command not found` when `conda run` printed nothing. It now finds the environment's Python through `conda env list --json`, and reports a clear error if it is still missing. Rerun `bash install/install-science-conda.sh`; the existing environment is reused.
  `install/install-science-conda.sh`：建好 conda 环境 `p4vasp` 后，若 `conda run` 没有输出，会报 `line 36: : command not found` 并停止。现在改为从 `conda env list --json` 找环境里的 Python，仍找不到时给出明确提示。重新运行 `bash install/install-science-conda.sh` 即可，已建好的环境会直接使用。

## [1.16.2] - 2026-12-16

### Changed / 修改
- Structure view: bonds are hidden by default; the bonds button on the toolbar turns them on.
  结构视图默认不显示化学键；点工具栏的键按钮即可显示。

## [1.16.1] - 2026-12-16

### Changed / 修改
- Startup screen: the 公众号 QR code caption now also shows the account name 大师兄科研网.
  开始界面：公众号二维码下方加上“大师兄科研网”。

## [1.16.0] - 2026-12-15

### Added / 新增
- Linux/macOS installer: if Anaconda, Miniconda or Miniforge is installed, the science packages (ASE, RDKit, pymatgen) go into a conda environment named `p4vasp` instead of `.venv-science`; p4vasp finds it automatically (`.science-python`). The GTK interface keeps the system Python. If conda fails, the installer falls back to `.venv-science`. `--no-conda` keeps the old way; `bash install/install-science-conda.sh` sets it up by hand (`P4VASP_CONDA_ENV=name` for another name).
  Linux/macOS 安装器：检测到 Anaconda、Miniconda 或 Miniforge 时，把科学环境（ASE、RDKit、pymatgen）装进名为 `p4vasp` 的 conda 环境，而不是 `.venv-science`；p4vasp 自动找到它（`.science-python`）。GTK 界面仍用系统 Python。conda 失败时自动改用 `.venv-science`。`--no-conda` 保持原方式；也可手动运行 `bash install/install-science-conda.sh`（`P4VASP_CONDA_ENV=名字` 改环境名）。

## [1.15.0] - 2026-12-15

### Added / 新增
- Linux/macOS installer: a normal install now also sets up the science environment (ASE, RDKit, pymatgen in `.venv-science`) when it is missing; later installs skip it. A failure is reported but does not stop the installation. `--skip-science` turns it off. Ubuntu/Debian also installs `python3-venv`. (The Windows package already bundles these libraries.)
  Linux/macOS 安装器：正常安装时若科学环境（`.venv-science` 中的 ASE、RDKit、pymatgen）不存在，会自动安装；之后再安装会跳过。失败只在总结中提示，不中断安装。`--skip-science` 可关闭。Ubuntu/Debian 额外安装 `python3-venv`。（Windows 安装包本来就自带这些库。）

## [1.14.2] - 2026-12-15

### Changed / 变更
- INCAR generator: Electronic steps (ENCUT, ALGO, NELM, EDIFF…) and Smearing (ISMEAR, SIGMA) are ticked by default; Refresh returns to these defaults.
  INCAR 生成器：Electronic steps（ENCUT、ALGO、NELM、EDIFF…）和 Smearing（ISMEAR、SIGMA）默认勾选；Refresh 恢复到这一默认。

## [1.14.1] - 2026-12-15

### Changed / 变更
- INCAR generator: the standard sections now come first, titled “Standard sections (VASP basics)”, and each one lists all of its tags. For example, “Electronic steps: ISPIN, ENCUT, NELM, EDIFF, LREAL, ALGO” replaces “Elec”, so ALGO and NELM are easy to find. The preview headings use the same names.
  INCAR 生成器：标准部分移到最上面，标题为“Standard sections (VASP basics)”，每项列出全部参数。例如“Electronic steps: ISPIN, ENCUT, NELM, EDIFF, LREAL, ALGO”代替原来的“Elec”，ALGO、NELM 一眼可见。预览中的小标题也用同样的名字。

## [1.14.0] - 2026-12-15

### Added / 新增
- Structure toolbar: a **Cell replication** button (a, b, c repeats and 1 × 1 × 1), and **Arrows size / Arrows type** in the ● sphere popover. They stay in step with Control.
  结构工具栏：新增**晶胞复制**按钮（a、b、c 复制数和 1 × 1 × 1）；● 球大小弹出框中加入**箭头大小／箭头类型**。与 Control 双向同步。
- Settings › General › **Cell line width** (0.5–6 px).
  Settings › General 新增**晶胞线宽**（0.5–6 px）。

### Changed / 变更
- Cell lines are thicker (2 px) and darker by default, so repeated cells are easier to tell apart.
  晶胞线默认更粗（2 px）、颜色更深，复制晶胞时边界更清楚。
- Control › Isosurface: tooltips explain Downsample and the 1x1x1 / 2x2x2 buttons (isosurface grid sampling, not cell repetition).
  Control › Isosurface：Downsample 和 1x1x1／2x2x2 按钮加了说明（等值面取样，不是晶胞复制）。

## [1.13.7] - 2026-12-15

### Changed / 变更
- Acknowledgment: removed the 景丘拼图 entry (its details could not be confirmed).
- 致谢：删除“景丘拼图”一条（信息无法确认）。

## [1.13.6] - 2026-12-15

### Changed / 变更
- Acknowledgment: every suggestion is now one short sentence (e.g. "Add language selection"); all contributors stay listed.
- 致谢：每条建议精简为一句话（如“添加语言选择”）；所有贡献者仍全部列出。

## [1.13.5] - 2026-12-15

Acknowledgment updated. 致谢名单更新。

- **About › Acknowledgment**: added the donations of 陈昌磊 (50元, 2026-05-24) and 景丘拼图; the dates of 豁豁的喔喔, 我是骄傲的摩羯 and of 龙龙龙's suggestion are now filled in (2026-12-15). Thank you!
  **About › Acknowledgment**：新增陈昌磊（50元，2026-05-24）和景丘拼图的赞赏；补上豁豁的喔喔、我是骄傲的摩羯的赞赏日期以及龙龙龙建议的日期（2026-12-15）。谢谢！

## [1.13.4] - 2026-12-15

Settings › General as a table (user request 2026-12-15). Settings › General 改成表格式（用户 2026-12-15 要求）。

- Changed: the section names (POTCAR, Structure display, Materials Project, Appearance) no longer take a row of their own. They sit in a left column spanning their rows, with the settings on the right and a line between sections, so the page is shorter.
  改动：各部分名称（POTCAR、Structure display、Materials Project、Appearance）不再单独占一行，而是放在最左一列、跨越本部分的几行，设置内容在右侧，各部分之间有分隔线，页面更紧凑。

## [1.13.3] - 2026-12-15

One more suggestion mark. 再加一个建议标记。

- Added: **Settings › General › Language** now has a ⓘ: the language choice was developed from the suggestion of 岁月静好 (2026-11-03, “请问可否添加语言选择功能？”). V2: the same ⓘ on **设置 › 常规 › 语言**.
  新增：**Settings › General › Language** 旁有 ⓘ：语言选择功能是根据岁月静好的建议开发的（2026-11-03，“请问可否添加语言选择功能？”）。V2 的 **设置 › 常规 › 语言** 也有同样的 ⓘ。

## [1.13.2] - 2026-12-15

Classic icons for AI chat and Help (user request 2026-12-15). 怀旧版 AI chat 与 Help 图标（用户 2026-12-15 要求）。

- Changed: in **Settings › General › Icons › Classic**, the sidebar buttons **AI chat** and **Help** no longer borrow the STM picture. They have their own pictures in the original p4vasp style: a speech bubble with “AI” and a small spark for AI chat, and a glossy blue ball with “?” (a sister of the e⁻ ball) for Help. The modern icons are unchanged.
  改动：**Settings › General › Icons › Classic** 下，左侧栏 **AI chat** 和 **Help** 不再借用 STM 的图片，改用按 p4vasp 原有风格画的新图：AI chat 是带 “AI” 和小火花的对话气泡，Help 是带 “?” 的蓝色亮面小球（与 e⁻ 小球同款）。现代版图标不变。

## [1.13.1] - 2026-12-15

Settings window fits small screens again. 设置窗口在小屏幕上可以缩小了。

- Fixed: the **General** tab of **Settings** now scrolls, so the Settings window can be made small again (its rows had grown to need about 700 px of height); the periodic table on the **Elements** tab then shrinks to fit, as it did before.
  修复：**Settings** 的 **General** 标签页可以滚动，设置窗口又能缩小了（原来行数增加后需要约 700 像素高）；**Elements** 标签页的周期表随之缩小适应，与以前一样。
- Tests: two window tests updated for the seventh Models tab (AI pre-relax) and About › Check for updates…; the maximize check is skipped where there is no window manager.
  测试：两个窗口测试按 Models 第 7 个标签页（AI pre-relax）和 About › Check for updates… 更新；没有窗口管理器时跳过最大化检查。

## [1.13.0] - 2026-12-15

Suggestion marks ⓘ (user request 2026-12-15). 建议标记 ⓘ（用户 2026-12-15 要求）。

- New: functions developed from users' suggestions carry a small blue ⓘ. Rest the mouse on it to see who suggested the function, when, and what they asked for. Marked now: the update window (龙龙龙), the Windows package line in About p4vasp (wikidog), the DOS + bands card on the Analysis page (岁月静好), the daily quote on the startup screen (wikidog) and Settings › General › Icons (钢琴的独奏). Only nicknames are shown, no QQ numbers.
  新增：根据用户建议开发的功能旁有蓝色小 ⓘ，鼠标停在上面显示是谁、在什么时候提出的建议，以及建议内容。目前标记了：更新窗口（龙龙龙）、About p4vasp 里的 Windows 安装包一行（wikidog）、Analysis 页的 DOS + bands 卡片（岁月静好）、启动界面的每日名言（wikidog）和 Settings › General › Icons（钢琴的独奏）。只显示昵称，不显示 QQ 号。
- New: **Settings › General › Suggestion marks** turns the marks off (on by default; saved as `suggestion_marks` in `general.json`).
  新增：**Settings › General › Suggestion marks** 可关掉这些标记（默认打开；保存在 `general.json` 的 `suggestion_marks`）。
- Added to **About › Acknowledgment**: the suggestions of 龙龙龙 and 钢琴的独奏, and the donations of 张朝民, liupf, 东之杨, 杨坤, twj, scholarblueLotus, 、一座城池, dome, 豁豁的喔喔 and 我是骄傲的摩羯. Thank you!
  **About › Acknowledgment** 新增：龙龙龙、钢琴的独奏的建议，以及张朝民、liupf、东之杨、杨坤、twj、scholarblueLotus、、一座城池、dome、豁豁的喔喔、我是骄傲的摩羯的赞赏。谢谢大家！

## [1.12.3] - 2026-12-15

QQ group removed (user request 2026-12-15). 删除一个 QQ 群（用户 2026-12-15 要求）。

- Removed: 大师兄科研群-V (1012023869) is no longer shown in **Community › QQ群** or **All QR codes**; its picture was taken out of the package.
  删除：**Community › QQ群** 和 **All QR codes** 不再显示大师兄科研群-V（1012023869），其图片也从安装包中移除。

## [1.12.2] - 2026-12-15

New QQ group QR code (user request 2026-12-15). 新增 QQ 群二维码（用户 2026-12-15 提供）。

- Added: **Community › QQ群** and **Community › All QR codes** now also show 大师兄科研群-I (group number 217821116, with its copy button). The QQ groups sit in one row.
  新增：**Community › QQ群** 和 **Community › All QR codes** 增加大师兄科研群-I（群号 217821116，可复制群号）；几个 QQ 群排成一行。

## [1.12.1] - 2026-12-15

Community gets its own menu (user request 2026-12-15). Community 单独成菜单（用户 2026-12-15 要求）。

- Changed: **Community** moved out of **About** into its own menu, right of About. It holds **QQ群** and **微信群** (one click opens the QR codes, as before) and **All QR codes** (the former About › Community window). **公众号** and **使用教程** stay on the menu bar after it.
  改动：**Community** 从 **About** 中移出，成为 About 右边的独立菜单，里面有 **QQ群**、**微信群**（点击直接打开二维码，和以前一样）以及 **All QR codes**（原 About › Community 窗口）。**公众号** 和 **使用教程** 仍在菜单栏上，位于其后。

## [1.12.0] - 2026-12-15

AI assistant: cleaves surfaces, tidier files, clearer conversation (user requests 2026-12-15). AI 助手：会切表面、文件归类、对话更清楚（用户 2026-12-15 要求）。

- New: the assistant can cleave a surface slab itself (tool `cleave_surface`, the same ASE code as **Models › surface**): from a bulk file and Miller indices, or from a metal preset (fcc111, fcc100, bcc110, hcp0001 ...) with element and lattice constant; in-plane repeats, layers, fixed bottom layers, total vacuum and slab at the bottom. Example: "Cu(111), a = 3.456 Å, 2×2, 6 layers, bottom 3 fixed, 10 Å vacuum, slab at the bottom" gives 24 atoms with 12 fixed. Also on the command line: `p4v slab`.
  新增：助手可以自己切表面（工具 `cleave_surface`，与 **Models › surface** 用同一份 ASE 代码）：从体相文件和晶面指数，或从金属预设（fcc111、fcc100、bcc110、hcp0001 等）加元素和晶格常数；可设面内扩胞、层数、底部固定层数、总真空厚度、slab 放在底部。例如“Cu(111)，a = 3.456 Å，2×2，6 层，底部 3 层固定，10 Å 真空，slab 在底部”得到 24 个原子，其中 12 个固定。命令行：`p4v slab`。
- New: the assistant can open every sidebar page and each Models tab (for example **Models › surface**), not only the menu bar.
  新增：助手可以打开左侧栏的每个页面和 Models 的各个标签页（如 **Models › surface**），不再只限菜单栏。
- New: files the assistant creates go into the `p4vasp_ai` folder inside the calculation folder, instead of beside your own files; generated VASP inputs go into `p4vasp_ai/<structure>_inputs/`. A file name the assistant used earlier is found there again.
  新增：助手新建的文件放在计算文件夹里的 `p4vasp_ai` 文件夹，不再和你自己的文件混在一起；生成的 VASP 输入放在 `p4vasp_ai/<结构名>_inputs/`。之后再用同一个文件名，助手会到这里找。
- New: **Copy all** copies the whole conversation; **Save conversation** saves it as `p4vasp_ai/chat-<date>-<time>.md`.
  新增：**复制全部** 复制整段对话；**保存对话** 把它存为 `p4vasp_ai/chat-日期-时间.md`。
- Changed: your messages are on the right in blue and the assistant's on the left in grey, each with its name, so the two are easy to tell apart.
  改动：你的消息在右边、蓝底，助手的回复在左边、灰底，各自标出名字，一眼就能分清。

## [1.11.0] - 2026-12-15

Cheaper AI assistant (user request 2026-12-15). AI 助手更省钱（用户 2026-12-15 要求）。

- New: **Cloud: DeepSeek / Qwen (OpenAI-compatible)** in the AI assistant's model list. **Settings…** has presets for DeepSeek and Qwen (Alibaba DashScope, mainland China or international) and **Other** for any OpenAI-compatible service; the address and model name can be edited. Paste the API key and press **Apply**: it is saved in `~/.p4vasp/api_keys.json` (one key per server, readable only by you) and never shown again; the environment variables `DEEPSEEK_API_KEY`, `DASHSCOPE_API_KEY` or `OPENAI_API_KEY` also work. Uses only the Python standard library, so it works in the Windows package and from source without installing anything.
  新增：AI 助手模型列表中的 **云端：DeepSeek / 通义千问（OpenAI 兼容）**。**设置…** 里有 DeepSeek 和通义千问（阿里云百炼 DashScope，国内或国际站）预设，以及可填任意 OpenAI 兼容服务的 **其他**；地址和模型名都可改。粘贴 API 密钥后点 **应用**：保存在 `~/.p4vasp/api_keys.json`（每个服务器一个密钥，只有你能读取），之后不再显示；也可用环境变量 `DEEPSEEK_API_KEY`、`DASHSCOPE_API_KEY` 或 `OPENAI_API_KEY`。只用 Python 标准库，Windows 安装包和源码安装都无需额外安装。
- Changed: Claude always uses the cheapest model, Claude Haiku 5.5, with prompt caching, so the tool list, instructions and earlier turns cost about a tenth on later questions of a conversation. A saved Opus, Sonnet or Fable choice is moved to Haiku.
  改动：Claude 始终使用最便宜的 Claude Haiku 5.5，并开启提示缓存：同一对话之后的提问中，工具列表、说明和之前的内容只按约十分之一计费。以前保存的 Opus、Sonnet 或 Fable 会改为 Haiku。
- Local: Ollama is unchanged. 本地 Ollama 不变。

## [1.10.0] - 2026-12-15

Icon styles (user request 2026-12-15). 图标风格（用户 2026-12-15 要求）。

- New: **Settings › General › Icons** chooses **Modern** (the current icons, default) or **Classic** (the original p4vasp pictures: eye, crane, magnifiers, axis arrows, pins and so on). The main sidebar changes when you save; the structure and graph toolbars, pin and dock buttons and Analysis cards change when their page or window opens again. Saved in `general.json` as `icon_style`.
  新增：**Settings › General › Icons** 可选 **现代版**（现在的图标，默认）或 **怀旧版**（p4vasp 原来的图片：眼睛、起重机、放大镜、坐标箭头、图钉等）。保存后左侧栏立即更换；结构与图表工具栏、图钉和停靠按钮、Analysis 卡片在其页面或窗口再次打开时更换。保存在 `general.json` 的 `icon_style`。
- The original pictures were kept in `data/glade2/` all along; `lib/p4vasp/gtk3/icons.py` now leaves them in place in the classic style. 1.x only: V2 (GTK4) never used these pictures.
  原图一直保存在 `data/glade2/`，怀旧版下 `lib/p4vasp/gtk3/icons.py` 不再替换它们。仅 1.x：V2（GTK4）从未使用这些图片。

## [1.9.0] - 2026-12-15

AI assistant page (user requests 2026-12-15). AI 助手页面（用户 2026-12-15 要求）。

- New: several conversations per calculation folder. The **Conversation** list switches between them, **+** starts a new one and keeps the earlier ones, the bin deletes the current one. Before, **New conversation** cleared the only one.
  新增：每个计算文件夹可有多段对话：**Conversation** 列表切换，**+** 新建且保留之前的，垃圾桶删除当前对话。原来的 **New conversation** 会清空唯一的对话。
- Fixed (1.x): the conversation stays when you open another sidebar page and come back, while p4vasp runs; an answer that arrives meanwhile is kept, and a change waiting for confirmation waits until you return.
  修复（1.x）：切到左侧其他页面再回来，对话还在（p4vasp 运行期间）；期间到达的回答也会保留，等待确认的修改等你回来再确认。
- New: when a tool writes files, the answer is followed by "Saved in folder: files", and the model is told the folder and file names so it can say where they are.
  新增：工具写了文件时，回答下方列出“Saved in 文件夹: 文件名”，模型也会得到文件夹和文件名并告诉你。
- Changed (1.x): the settings (Claude model, effort, local server and model) open in their own window from **Settings…**, so the conversation gets the room.
  改动（1.x）：设置改为点 **Settings…** 打开的单独窗口，对话区更大。
- Shared code `lib/p4vasp/ai/chats.py` (conversation list), `ai/tools.py` (files written), `ai/assistant.py` (`Reply.written`); both 1.x and V2.
  共用代码见左；1.x 与 V2 相同。

## [1.8.1] - 2026-12-15

Local AI model (Ollama) fixes (user report 2026-12-15: the browser shows "Ollama is running" but p4vasp cannot connect, then error 400 "prompt is longer than the context length"). 本地 AI 模型（Ollama）修复（用户 2026-12-15 报告：浏览器显示 Ollama 正在运行但 p4vasp 连不上，随后报 400 上下文长度不够）。

- Fixed: requests to a local model server (localhost, 127.x, ::1, private and `.local` addresses) no longer go through the system proxy, as browsers do; a VPN tool on Windows sets such a proxy and the request for localhost failed.
  修复：发给本机或局域网模型服务器的请求不再走系统代理（与浏览器一致）；Windows 上的 VPN 工具会设系统代理，导致连 localhost 失败。
- Fixed: p4vasp now asks Ollama for a 16384-token context (`ollama_context` in `~/.p4vasp/ai_settings.json`, 4096-262144); Ollama's default (2048-4096) cannot hold the list of p4vasp tools (about 7000 tokens). If the context still runs out, the message says so and how to raise it.
  修复：向 Ollama 请求 16384 token 的上下文（`~/.p4vasp/ai_settings.json` 中的 `ollama_context`，可设 4096-262144）；Ollama 默认的 2048-4096 装不下 p4vasp 的工具列表（约 7000 token）。仍不够时提示原因和调大方法。
- Changed: "Cannot reach the local model" now shows the reason, and a model that does not answer within 600 s gets its own message (large models without enough GPU memory). In both 1.x and V2 (shared code `lib/p4vasp/ai/providers.py`, `settings.py`); tests in `test/testAIAssistant.py`.
  改进：连不上时显示具体原因；600 秒内没有回答单独提示（显存不足的大模型）。1.x 与 V2 共用。

## [1.8.0] - 2026-12-15

AI assistant tools, batch 3: analysis and plots (user request 2026-12-15). AI 助手工具第 3 批：分析与出图（用户 2026-12-15 要求）。

- New: `p4v analyze` reads numbers from finished runs without opening the window: band gap (`bands`), Fermi level, DOS at E_F and band centre/width/filling of chosen atoms or elements (`dos`, vasprun.xml or DOSCAR), work function from LOCPOT (`workfunction`), ionic convergence against EDIFFG (`convergence`), frequencies and zero-point energy (`vibrations`) and harmonic or ideal-gas thermochemistry (`thermo`); `plot` saves DOS, band structure, convergence or plane-averaged potential as a new PNG. Same definitions as the window's DOS, Local potential, Convergence and vibration pages; `--json` gives one JSON object.
  新增：`p4v analyze` 不开界面直接读出结果：带隙、E_F 与 E_F 处 DOS、所选原子或元素的带中心/宽度/占据（vasprun.xml 或 DOSCAR）、由 LOCPOT 算功函数、对照 EDIFFG 的收敛情况、频率与零点能、谐振子或理想气体热力学；`plot` 把 DOS、能带、收敛曲线或平面平均势存成新 PNG。定义与界面中的 DOS、Local potential、收敛和振动页相同；`--json` 输出 JSON。
- New: seven AI assistant tools call it (`band_gap`, `dos_summary`, `work_function`, `convergence_summary`, `vibration_summary`, `thermochemistry`, `export_plot_png`), so the assistant reports these values from the files; saving a plot asks first and never replaces a file. In both 1.x and V2 (shared code).
  新增：7 个 AI 助手工具调用它，助手给出的这些数值都来自文件；存图前先确认，不覆盖已有文件。1.x 与 V2 共用。
- Shared code `lib/p4vasp/analysis_cli.py`, `vasprun_light.py` (standard library vasprun.xml reader), `plot_png.py` (cairo only); docs `doc/usage_commands.md`, `doc/ai-tools-zh.md`; test `test/testAnalysisTools.py`.
  共用代码与文档、测试见左。

## [1.7.1] - 2026-12-15

Windows package fixes (user request 2026-12-15). Windows 安装包修复（用户 2026-12-15 要求）。

- Fix: the cloud AI assistant (Claude) now works in the Windows package. Its SDK has no wheels for the MSYS2 Python the window runs on, so the bundled model worker (official CPython) now carries `anthropic` 2.21.0 and sends each request (`p4vasp-model-worker.exe --anthropic`, JSON over a pipe; the saved API key is passed in its environment, never on the command line). Errors (invalid key, rate limit, network) show the same messages as before.
  修复：Windows 安装包现可使用云端 AI 助手（Claude）。其 SDK 没有适用于 MSYS2 Python 的预编译包，因此改由自带的模型 worker（官方 CPython）携带 `anthropic` 2.21.0 并发出每个请求（经管道传 JSON；保存的 API key 通过环境变量传入，不出现在命令行）。密钥无效、限速、网络等错误提示与原来相同。
- Fix: AI pre-relaxation with EMT and `p4v relax --model emt` now run in the Windows package, through the model worker (`--relax`, `--relax-frames`). MACE and UMA need PyTorch, which the package does not include; choosing them there now says so (use EMT, or run p4vasp from source).
  修复：Windows 安装包中 EMT 的 AI 预优化和 `p4v relax --model emt` 现可运行（经模型 worker）。MACE 和 UMA 需要 PyTorch，安装包不包含；在安装包中选它们时现会明确说明（请用 EMT，或从源码运行）。
- To get these, the Windows package must be rebuilt (`install/windows/prepare_model_env.py` installs the new worker package). Test `test/testWindowsWorkerAiRelax.py`; one new string in all 11 languages.
  需重新构建 Windows 安装包才能生效。测试见左；新增 1 条文字，含 11 种语言。

## [1.7.0] - 2026-12-15

One-click update for the Windows package (step 2 of the new-version notice, user request 2026-12-15). Windows 安装包一键更新（新版本提示第 2 步，用户 2026-12-15 要求）。

- New: in the Windows package, **Update now** downloads the release ZIP of the new version from GitHub with progress, checks its SHA-256 against the `.sha256` published with it and unpacks it next to the p4vasp folder; **Restart p4vasp** then closes p4vasp, and a small helper puts the new version in the place of the folder (same path, so shortcuts and PATH keep working) and opens it. The previous version is kept next to it as `<folder>.previous-<old version>` until the next update; settings in `~/.p4vasp` are untouched. If anything fails, the old folder stays (or is put back), the reason is shown, and **Open the download page** offers the manual way.
  新增：Windows 安装包中，**立即更新** 从 GitHub 下载新版本的发布 ZIP（显示进度），按随附的 `.sha256` 校验 SHA-256，并解压到 p4vasp 文件夹旁边；随后 **重启 p4vasp** 关闭 p4vasp，由一个小助手把新版本放到原文件夹的位置（路径不变，快捷方式和 PATH 照常可用）并打开。旧版本保留在旁边的 `<文件夹>.previous-<旧版本>`，到下次更新为止；`~/.p4vasp` 中的设置不受影响。任何一步失败时旧文件夹保持（或被放回）原样，窗口说明原因，并提供 **打开下载页面**。
- The Windows package is only told about versions whose GitHub Release carries the Windows ZIP and its `.sha256`, so a new tag without a package does not show a notice there.
  Windows 安装包只提示 GitHub Release 中已附 Windows ZIP 和 `.sha256` 的版本；只有 tag 而还没有安装包的版本不会在那里提示。
- Change: GitHub is the only server; Gitee and the server choice are gone (user decision 2026-12-15). 改动：只用 GitHub，去掉 Gitee 和服务器选择（用户 2026-12-15 决定）。
- Shared code `lib/p4vasp/package_update.py`; tests `test/testPackageUpdate.py` (the PowerShell helper runs under pwsh), `test/testUpdateCheck.py`, `test/testUpdateGtk.py`. New strings in all 11 languages.
  共用代码 `lib/p4vasp/package_update.py`；测试见左（PowerShell 助手在 pwsh 下实际运行）。新文字有 11 种语言。

## [1.6.0] - 2026-12-15

p4vasp tells you when a new version is out, so you do not have to watch for announcements (user request 2026-12-15). p4vasp 会提示新版本，不必再看公告（用户 2026-12-15 要求）。

- New: once a day, a few seconds after start, p4vasp looks up the newest version tag (vX.Y.Z of the same major version) on GitHub, or on Gitee (gitee.com/p4vasp/p4vasp) when GitHub cannot be reached. When there is a newer one, a red-dot **Update X.Y.Z** item appears at the end of the menu bar and a window shows what changed (from CHANGELOG.md), with **Update now**, **Later** and **Skip this version**; the window opens by itself only once per version.
  新增：每天一次（启动几秒后），p4vasp 在 GitHub 上查最新版本 tag（同一主版本的 vX.Y.Z），连不上时改查 Gitee（gitee.com/p4vasp/p4vasp）。有新版本时菜单栏末尾出现带红点的 **更新 X.Y.Z**，并弹窗显示更新内容（取自 CHANGELOG.md），按钮为 **立即更新**、**稍后**、**跳过此版本**；同一版本只自动弹一次。
- **Update now** in a Git checkout runs a fast-forward-only `git pull` of branch p4vasp-py3 from the server that answered, then offers **Restart p4vasp**; it stops and says why when there are local changes, another branch or local commits, and names `bash install/install.sh --skip-deps` when the native part changed. In the Windows package and other installs it opens the download page (one-click Windows update comes later).
  Git 源码安装中，**立即更新** 从响应的服务器对 p4vasp-py3 分支做只快进的 `git pull`，然后提供 **重启 p4vasp**；有本地修改、不在该分支或有本地提交时停止并说明原因；原生部分有改动时提示运行 `bash install/install.sh --skip-deps`。Windows 安装包和其他安装方式打开下载页（Windows 一键更新以后再做）。
- **About → Check for updates…** checks at once; the same window turns the daily check off and chooses the server (Auto, GitHub, Gitee). Settings are kept in `~/.p4vasp/update.json`; `P4VASP_NO_UPDATE_CHECK=1` turns the automatic check off. Shared code: `lib/p4vasp/update_check.py`; V1 window: `gtk3/update_ui.py`. New strings in all 11 languages.
  **About → 检查更新…** 立即检查；同一窗口可关闭每日检查并选择服务器（自动、GitHub、Gitee）。设置保存在 `~/.p4vasp/update.json`；`P4VASP_NO_UPDATE_CHECK=1` 关闭自动检查。共用代码 `lib/p4vasp/update_check.py`，V1 窗口 `gtk3/update_ui.py`；新文字有 11 种语言。

## [1.5.0] - 2026-12-15

Ask the AI assistant to "generate the input files": it analyzes the POSCAR and writes INCAR, KPOINTS and POTCAR after you check them on one card (user request 2026-12-15). 对 AI 助手说“生成输入文件”：它分析 POSCAR，你在一张卡片上核对后写入 INCAR、KPOINTS 和 POTCAR（用户 2026-12-15 要求）。

- New: AI tools `analyze_structure` (composition, cell, bulk/slab/wire/molecule from the vacuum, fixed atoms, magnetic and DFT+U candidates, suggested k-point grid and INCAR presets), `list_incar_presets` and `write_vasp_inputs` (INCAR from the INCAR generator, Gamma-centred KPOINTS, POTCAR from the local library; never overwrites, can write into a new folder with a copy of the structure). Shared `lib/p4vasp/input_advice.py` (pure-Python POSCAR reader) and `lib/p4vasp/ai/input_tools.py`.
  新增：AI 工具 `analyze_structure`（成分、晶胞、按真空判断体相/表面/线/分子、固定原子、磁性和 DFT+U 候选、建议的 k 点网格和 INCAR 预设）、`list_incar_presets`、`write_vasp_inputs`（INCAR 来自 INCAR 生成器，Gamma 中心 KPOINTS，POTCAR 来自本机库；不覆盖文件，可写入新文件夹并复制结构）。共用 `lib/p4vasp/input_advice.py`（纯 Python 读 POSCAR）和 `lib/p4vasp/ai/input_tools.py`。
- Change: a file-writing tool request with a bad path or an existing output is refused before the card appears; the card scrolls long previews so Run and Ignore stay visible.
  改进：路径错误或输出已存在的写文件请求在弹卡片前就被拒绝；卡片中的长预览可滚动，Run/Ignore 始终可见。

## [1.4.0] - 2026-12-15

The AI assistant can run p4vasp functions for you (first batch, user request 2026-12-15: every function of the interface should have a tool). AI 助手可以替你运行 p4vasp 功能（第 1 批；用户 2026-12-15 要求界面上的每个功能都有对应工具）。

- New: 12 command tools in the AI assistant, one per `p4v` command: energy table, structure of one ionic step, lowest-force step, inputs from vasprun.xml, supercell, remove selective dynamics, sort by z, bulk crystal, POTCAR, PNG picture, force-field single point and pre-relax (EMT by default). Paths stay inside the calculation folder and nothing is overwritten. A tool that writes files shows the command on a card and runs only after **Run**.
  新增：AI 助手有 12 个命令工具，各对应一条 `p4v` 命令：能量表、某一离子步结构、受力最小步、从 vasprun.xml 还原输入、扩胞、去掉选择性动力学、按 z 排序、体相建模、POTCAR、PNG 图片、力场单点能和预优化（默认 EMT）。路径限于计算目录，不覆盖文件；写文件的工具先在卡片上显示命令，点 **Run** 才执行。
- New: window tools. The assistant can search every menu-bar item, open one as if clicked, and read the window state (system, atoms, Show frame, selected atoms). Shared code in `lib/p4vasp/ai/cli_tools.py` and `interface.py`; V1 adapter `gtk3/ai_window.py`. Tool list and next batches: `doc/ai-tools-zh.md`.
  新增：窗口工具。助手可以搜索菜单栏的每一项、像点击一样打开它，并读取窗口状态（体系、原子数、Show 帧、选中原子）。共用代码在 `lib/p4vasp/ai/cli_tools.py`、`interface.py`；V1 适配器在 `gtk3/ai_window.py`。工具清单和后续批次见 `doc/ai-tools-zh.md`。

## [1.3.1] - 2026-12-15

The cloud AI assistant can now be installed on Linux and macOS with one command. 云端 AI 助手在 Linux/macOS 上可一条命令安装。

- Fix: `bash install/install-ai.sh` installs the official `anthropic` SDK into `.ai-packages/pyX.Y` for the Python that runs p4vasp (`pip install --target`, so it works with Homebrew and Ubuntu system Python, which refuse a plain `pip install` under PEP 668); p4vasp finds the folder by itself (shared `lib/p4vasp/ai/sdk.py`). Before, the AI assistant only said `pip install anthropic`, which those Pythons refuse.
  修复：`bash install/install-ai.sh` 把官方 `anthropic` SDK 装到 `.ai-packages/pyX.Y`（与运行 p4vasp 的 Python 相同；用 `pip --target`，Homebrew/Ubuntu 系统 Python 按 PEP 668 拒绝普通 `pip install` 时也能装），p4vasp 自动找到（共用 `lib/p4vasp/ai/sdk.py`）。以前助手只提示 `pip install anthropic`，这些 Python 会拒绝。
- The assistant page now shows that command when the package is missing, and says in the Windows package that the cloud assistant is not included yet (use Local: Ollama); new strings in all 11 languages. Install guide: new section "Optional AI features (Linux/macOS)".
  缺包时助手页面显示上述命令；Windows 安装包中说明暂不含云端助手（可用本地 Ollama）；新文字有 11 种语言。安装说明新增“可选 AI 功能”一节。

## [1.3.0] - 2026-12-14

All functions that V2 had and 1.x lacked are now in 1.x too (feature parity, user request 2026-12-14). 1.x 补齐 V2 已有而 1.x 缺少的全部功能。

- New: forces on selected atoms in Analysis › Forces convergence. Atoms selected in the structure view add two curves, average and maximum force on those atoms, with their numbers in the subtitle; the curves follow the selection, and Show › Forces on selected atoms turns them off. Shared `lib/p4vasp/convergence_data.py` (as V2).
  新增：Analysis › Forces convergence 画选中原子的受力。结构视图中选中原子后多两条线（这些原子受力的平均值和最大值），副标题写出原子编号；曲线随选择更新，Show › Forces on selected atoms 可关闭。共用 `lib/p4vasp/convergence_data.py`（同 V2）。
- New: File › Reload is also F5, keeps the Show view, the frame and the selection, and reports the atoms and new frames in the status bar; when an initial structure has unsaved edits it asks first (Cancel / Reload file).
  新增：File › Reload 绑定 F5，保留 Show 视角、当前帧和选择，状态栏报告原子数和新增帧数；初始结构有未保存编辑时先询问（Cancel / Reload file）。
- New: Models › AI pre-relax. Pre-relax an open structure (frame shown in Show, initial or final) with a machine-learned force field (MACE, Meta UMA, EMT for tests) in the background, step through the trajectory, save POSCAR, POSCAR_initial, the trajectory and the record to a new folder and open it. Same as V2 (shared `lib/p4vasp/mlip_task.py`, `p4v relax`).
  新增：Models › AI pre-relax。用机器学习力场（MACE、Meta UMA，测试用 EMT）在后台预优化已打开的结构（Show 中的帧、初始或末态结构），逐帧查看轨迹，把 POSCAR、POSCAR_initial、轨迹和记录保存到新文件夹并打开。同 V2（共用 `lib/p4vasp/mlip_task.py`、`p4v relax`）。
- New: AI chat › AI assistant. Ask Claude (cloud) or an Ollama model (local) about the current calculation; off by default, reads only the calculation files (never POTCAR), proposes INCAR changes that you apply or ignore (backup INCAR.before-ai), one conversation per folder. Copy summary keeps the old page. Shared `lib/p4vasp/ai/` (as V2).
  新增：AI chat › AI assistant。向 Claude（云端）或 Ollama 模型（本地）询问当前计算；默认关闭，只读计算文件（从不读 POTCAR），建议的 INCAR 修改由你应用或忽略（备份为 INCAR.before-ai），每个文件夹一段对话。原页面保留为 Copy summary。共用 `lib/p4vasp/ai/`（同 V2）。
- Fix (shared with V2): the pre-relax trajectory reader `lib/p4vasp/mlip_task.py`, run by the model's Python in isolated mode, no longer fails to import `p4vasp.i18n`. 修复（与 V2 共用）：预优化轨迹读取在模型 Python 的隔离模式下运行时不再因导入 `p4vasp.i18n` 失败。
- Tests `test/testConvergenceGtk.py`, `test/testReloadGtk.py`, `test/testRelaxPageGtk.py`, `test/testAiAssistantGtk.py`, `test/testAIAssistant.py`; guide `doc/interface-guide-zh.md`. 测试与说明见左。

## [1.2.0] - 2026-12-14

- New: work function in Analysis › Local potential. Besides the minimum, average and maximum of LOCPOT on each plane, p4vasp now gives the vacuum level (maximum of the plane average, with its position), E_F (last efermi of vasprun.xml, else last E-fermi of OUTCAR in the same folder) and the work function Φ = vacuum level − E_F. Φ is shown under the plot title, the full numbers in the status bar; Show › Mark E_F and the vacuum level draws both as horizontal lines (on by default). Same definitions as V2 (shared `lib/p4vasp/locpot_data.py`).
  新增：Analysis › Local potential 给出功函数。除每个平面上 LOCPOT 的最小、平均、最大值外，现在还给出真空能级（平面平均的最大值及位置）、E_F（同一文件夹 vasprun.xml 的最后一个 efermi，没有则用 OUTCAR 的最后一个 E-fermi）和功函数 Φ = 真空能级 − E_F。Φ 写在图标题下，完整数值在状态栏；Show › Mark E_F and the vacuum level 把两者画成水平线（默认开）。算法与 V2 相同（共用 `lib/p4vasp/locpot_data.py`）。
- New: band path in Analysis › View k-points. With a line-mode KPOINTS in the calculation folder, the k-point window draws the band path (magenta) with its high-symmetry points and their names (G for Γ in the GLUT font) and writes the path, e.g. Γ–X–M|R–Γ, in the status bar; right-click › Band path (KPOINTS) on/off. Shared reader `lib/p4vasp/brillouin.py` (as V2).
  新增：Analysis › View k-points 显示能带路径。计算文件夹里有 line mode 的 KPOINTS 时，k 点窗口画出能带路径（洋红色）、高对称点和点名（GLUT 字体中 Γ 写作 G），状态栏写出路径，如 Γ–X–M|R–Γ；右键 › Band path (KPOINTS) on/off 开关。读取用共用的 `lib/p4vasp/brillouin.py`（同 V2）。
- Test `test/testWorkFunctionBandPath.py`; guide `doc/interface-guide-zh.md`. 测试与说明见左。

## [1.1.1] - 2026-12-14

- Fix: crashes after reading several vasprun.xml files in one session (a segmentation fault, “double free or corruption”, or “free(): invalid pointer”, often only when p4vasp quit). Arrays read from vasprun.xml took ownership of their C++ data in a way that SWIG 4 counts wrongly: every array released one reference to SWIG's shared type record that it never took, until the record was freed while still in use. p4vasp now takes that reference itself (`lib/p4vasp/FArray.py`); no rebuild of cp4vasp is needed. Test `test/testSwigOwnership.py` (it crashed before the fix).
  修复：同一会话中读取多个 vasprun.xml 后崩溃（段错误、“double free or corruption”或“free(): invalid pointer”，常在退出 p4vasp 时出现）。从 vasprun.xml 读出的数组接管 C++ 数据的方式在 SWIG 4 下计数有误：每个数组都会释放一次从未取得的 SWIG 共享类型记录引用，最终该记录在仍被使用时被释放。现在由 p4vasp 自己补上这一引用（`lib/p4vasp/FArray.py`），不需要重新编译 cp4vasp。测试 `test/testSwigOwnership.py`（修复前该测试崩溃）。

## [1.1.0] - 2026-12-14

- New: interface language. Settings › General › Language offers eleven languages: English, 简体中文, 繁體中文, Español, हिन्दी, العربية, Français, Português, Русский, 日本語, Deutsch; the choice applies the next time p4vasp starts. Menus, side buttons, panels, dialogs, tooltips and status messages are translated from `data/i18n/<code>.json` (about 1,200 entries each); English stays the default and is unchanged. Arabic switches the layout to right-to-left. The environment variable `P4VASP_LANGUAGE` (`zh_CN`, `zh_TW`, `ja`, `de`, …, or `en`) overrides the setting for one run.
  新功能：界面语言。设置 › 常规 › 语言 可选 11 种：English、简体中文、繁體中文、Español、हिन्दी、العربية、Français、Português、Русский、日本語、Deutsch，重启 p4vasp 后生效。菜单、侧栏按钮、面板、对话框、提示和状态信息按 `data/i18n/<代码>.json`（每种约 1200 条）翻译；默认仍为英文，英文界面不变。阿拉伯语界面自右向左排列。环境变量 `P4VASP_LANGUAGE`（`zh_CN`、`zh_TW`、`ja`、`de` 等或 `en`）可临时覆盖设置。
- Translations: 简体中文 written for p4vasp; 繁體中文 converted from it with OpenCC (Taiwan wording) and checked for common terms; the other eight are machine-assisted and welcome corrections from native speakers. 译文：简体中文为专门编写；繁體中文由简体经 OpenCC（台湾用语）转换并校对常用术语；其余八种为机器辅助翻译，欢迎母语用户指正。
- Not translated: the native FLTK/OpenGL structure and k-point windows, plot axis labels, file contents, the daily quotes, chemical/VASP names (POSCAR, INCAR tags, element symbols) and messages that have no catalog entry yet. 未翻译：原生 FLTK/OpenGL 结构与 k 点窗口、曲线坐标轴标签、文件内容、每日一句、化学/VASP 名称（POSCAR、INCAR 标签、元素符号）以及词表中尚无条目的消息。

## [1.0.9] - 2026-12-13

- Fix: dihedral angles in Structure › Measure (Z-matrix), Edit sub-Z-matrix and Show (old) are now the usual signed angle, -180° to 180° (trans 180°, cis 0°). Before, they showed 180° minus the unsigned angle, so trans read 0°. Edit sub-Z-matrix places the fourth atom at the dihedral it shows; Show (old) printed radians and now prints degrees.
  修复：测量（Z-矩阵）、Edit sub-Z-matrix 和 Show (old) 的二面角改为通常的带符号角（-180°～180°，反式 180°，顺式 0°）；以前显示的是 180° 减无符号角，反式显示为 0°。Edit sub-Z-matrix 按显示的二面角摆放第四个原子；Show (old) 以前输出弧度，现为角度。

## [1.0.8] - 2026-12-13

- Startup screen: under the daily quote, three QR codes side by side — QQ群 (p4vasp, 1131610080), 公众号 and 大师兄科研群 (VI, 1140206432), each labelled; click one to enlarge it. The QR background stays white in dark mode.
  启动界面：每日一句下方并排显示 QQ群（p4vasp，1131610080）、公众号、大师兄科研群（VI，1140206432）三个二维码，标注名称和群号，点击可放大；深色模式下二维码底色保持白色。
- New group 大师兄科研群-VI (1140206432): also in the menu-bar QQ群 window (before 大师兄科研群-V) and About → Community. 新增大师兄科研群-VI，菜单栏 QQ群 与 About → Community 同步显示。
- Docs: `doc/dependencies/README.md` names commit 49ff6cd instead of the deleted checkpoint tag. 文档：改为引用提交 49ff6cd（检查点 tag 已删除）。

## [1.0.7] - 2026-12-13

- Windows: the command-line program is now **`p4v.exe`** (was `p4vasp-console.exe`); the window program stays `p4vasp.exe`. Packaging spec, build/self-check script, frozen self-checks, model worker, replay scripts, Help page, docs and tests use the new name. Scripts or replay files exported by older builds that call `p4vasp-console.exe` must be changed to `p4v.exe` (or re-exported).
  Windows 命令行程序改名为 **`p4v.exe`**（原 `p4vasp-console.exe`），图形界面仍为 `p4vasp.exe`。打包配置、构建与自检、model worker、重放脚本、Help 页、文档和测试同步改名；旧版本导出的、调用 `p4vasp-console.exe` 的脚本需改为 `p4v.exe` 或重新导出。
- Windows README: optional step to add the p4vasp folder to the user PATH, so `p4v` works in any folder.
  Windows README 增加可选步骤：把 p4vasp 文件夹加入用户 PATH，之后任意目录可直接输入 `p4v`。

## [1.0.6] - 2026-12-12

- Source code moved to the independent repository **https://github.com/p4vasp/p4vasp** (branch `p4vasp-py3`, no longer a fork); bigbrosci/p4vasp stays read-only. About, Help, AUTHORS, install notes and the Windows README show it; the Windows updater expects the new `origin` (`git remote set-url origin https://github.com/p4vasp/p4vasp.git`).
  源码迁到独立仓库 **https://github.com/p4vasp/p4vasp**（分支 `p4vasp-py3`，不再是 fork），旧 bigbrosci/p4vasp 只读。About、Help、AUTHORS、安装说明、Windows README 改为新地址；Windows 打包脚本要求新的 `origin`。

## [1.0.5] - 2026-12-12

- Homepage is now the website **https://p4vasp.github.io** (About, Help, AUTHORS, Windows README); the source code link stays https://github.com/bigbrosci/p4vasp/tree/p4vasp-py3.
  主页改为网站 **https://p4vasp.github.io**（About、Help、AUTHORS、Windows README）；源码链接仍为 bigbrosci/p4vasp 的 p4vasp-py3 分支。

## [1.0.4] - 2026-12-12

- Menu bar right of 微信群: **使用教程** opens a small window with links to the p4vasp tutorials at www.bigbrosci.com and www.bigbrosci.cn (for users in China); a click opens the site in the default browser.
  菜单栏 微信群 右侧新增 **使用教程**：弹出窗口，链接到作者网站 www.bigbrosci.com 与 www.bigbrosci.cn（国内访问），点击用默认浏览器打开。

## [1.0.3] - 2026-12-12

- **QQ群** in the menu bar shows both QQ groups side by side (p4vasp 1131610080 and 大师兄科研群-V 1012023869); each has a 复制群号 button, also in About › Community.
  菜单栏 **QQ群** 同时显示两个 QQ 群（p4vasp 1131610080、大师兄科研群-V 1012023869），并排；两个群都有“复制群号”按钮（About › Community 中同样）。

## [1.0.2] - 2026-12-12

- Menu bar right of About: **公众号**, **QQ群** and **微信群**. One click opens that QR code (WeChat official account, the p4vasp QQ group, the author's WeChat); About › Community still shows all four.
  About 右侧新增 **公众号**、**QQ群**、**微信群**，点击直接弹出对应二维码（微信公众号、p4vasp QQ 群、作者微信）；About › Community 仍显示全部四个。

## [1.0.1] - 2026-12-11

- Database menu lists three pages: **Databases**, **Useful tools** (ASE, Pymatgen, phonopy, Cantera) and **Useful links** (VASPwiki, 大师兄网站); the tabbed Resources page is gone.
  Database 菜单分为三项：**Databases**、**Useful tools**（ASE、Pymatgen、phonopy、Cantera）、**Useful links**（VASPwiki、大师兄网站）；原带标签页的 Resources 页取消。
- The QQ / WeChat cards (formerly Help and Support) moved to **About › Community**, in their own window.
  QQ／微信二维码（原 Help and Support）移到 **About › Community**，独立窗口显示。

## [1.0.0] - 2026-12-11

The first numbered release of p4vasp-py3 (Python 3 / GTK3).
p4vasp-py3（Python 3／GTK3）第一个正式编号版本。

- Windows exe: the VASP tools run without a separate Python — `p4vasp-console.exe energy`, `structure`, `minforce`, `extract`, `supercell`, `unselect`, `sortz` and `tools` (`--json` too). The bundled science worker carries them; `--check-models` adds a supercell check.
  Windows EXE：VASP 命令行工具无需另装 Python，`p4vasp-console.exe energy` 等（含 `--json`）由内置科学 worker 执行；`--check-models` 增加 supercell 检查。
- Help page and the Windows README name `p4vasp-console.exe` as the Windows form of `p4v`. Help 页面和 Windows README 说明 Windows 上用 `p4vasp-console.exe` 代替 `p4v`。
- Modern look: gradient 3D view with cached sphere sprites, light/dark/follow-system theme, vector icons, macOS-style sidebar tiles, softer on-screen plots (exports unchanged).
  现代外观：渐变 3D 视图（球体缓存、流畅拖动）、浅色／深色／跟随系统主题、矢量图标、macOS 风格侧栏图标、屏幕图形柔和配色（导出不变）。
- Settings menu lists General and Elements; Help is renamed About. Settings 菜单直接列 General／Elements；Help 改名 About。
- Sidebar button **AI chat** (above Models): a summary of the current model in the main window with Copy and Refresh, to paste into ChatGPT, Claude or another chat; replaces the Edit › Copy for ChatGPT... dialog (now Edit › AI chat). Nothing is uploaded.
  左侧 **AI chat** 按钮（Models 之上）：主窗口显示当前体系摘要，带 Copy 与 Refresh，粘贴到 ChatGPT、Claude 等对话；取代 Edit › Copy for ChatGPT... 对话框（菜单改为 Edit › AI chat）。不联网上传。
- Sidebar **Help** button: a page in the main window with the mouse and keyboard operations, how to open files from the terminal, every command-line tool (with a Copy button) and the scripts in bin/ and install/. The big black help tooltip that kept popping up over the structure view is removed.
  左侧新增 **Help** 按钮：主窗口显示鼠标与键盘操作、从终端打开文件、全部命令行工具（每条可 Copy）以及 bin/、install/ 脚本说明；结构视图上总弹出的黑色说明框已去掉。
- Settings › General › Appearance › **Accent color**: Blue (default), Pink, Purple, Green, Orange or Teal, shown as color swatches. It recolors button highlights, the sidebar and window tint, toolbar icons, selected atoms and the 3D background tint, in light and dark mode.
  Settings › General › Appearance 新增 **Accent color**（强调色）：Blue（默认）、Pink、Purple、Green、Orange、Teal，以色块选择；改变按钮高亮、侧栏与窗口底色、工具栏图标、选中原子和 3D 背景色调，浅色／深色模式都适用。
- Sidebar **Analysis** page: all analysis tools as grouped cards with a short description and a hint whether the files they read are in the calculation folder (e.g. "✓ vasprun.xml found", "Needs LOCPOT"); click a card to open the tool. It replaces the DOS+bands, Vibrations and STM sidebar buttons (8 buttons instead of 10). The Analysis menu stays.
  左侧 **Analysis** 页：分组卡片列出全部分析工具，带简短说明和计算目录文件提示（如 “✓ vasprun.xml found”“Needs LOCPOT”），点卡片进入；取代左侧 DOS+bands、Vibrations、STM 三个按钮（左侧由 10 个减为 8 个）。顶部 Analysis 菜单保留。
- One grouped **Analysis** menu replaces the Electronic, Convergence and Mechanics menus: DOS + bands, Local DOS+bands control, Local potential, Dielectric function | Energy, Forces and Selected forces convergence | Vibrations, Phonon dispersion, VAC | STM | View k-points, Phonon k-points path. The legacy native "STM Window" entry is removed (use the STM button).
  统一的 **Analysis** 菜单取代 Electronic、Convergence、Mechanics 三个菜单，分组为：电子结构（DOS + bands 等）｜收敛（Energy／Forces／Selected forces convergence）｜振动与动力学（Vibrations、Phonon dispersion、VAC）｜STM｜独立窗口（View k-points、Phonon k-points path）。旧的原生 “STM Window” 菜单项移除，STM 用左侧按钮。
- Plot tick labels on one axis share the same number of decimals, set by the tick step (-10.10, -10.12 instead of -10.1, -10.12; 1.0, 1.5, 2.0). 同一坐标轴的刻度数字小数位一致，由刻度间隔决定（-10.10 而不是 -10.1）。
- The Step axis of the convergence plots shows whole numbers only (1, 2, 3 …, never 1.5). 收敛图 Step 轴只显示整数（1、2、3…，不再出现 1.5）。
- Y-axis tick labels are less crowded: about 45 px apart, with the interval rounded up to 1, 2 or 5 × 10ⁿ (energy convergence over 0.5 eV: every 0.1 eV instead of every 0.02 eV). Y 轴刻度更疏：约 45 像素一个，间隔向上取 1、2、5×10ⁿ（0.5 eV 范围由每 0.02 eV 改为每 0.1 eV）。
- Plot x-axis titles (e.g. "Time (fs)", "Energy (eV)") are no longer cut off at the bottom of short plots. 图形底部 x 轴标题在窗口较矮时不再被裁掉。
- Ubuntu installer installs `freeglut3-dev`, needed by View k-points and Phonon k-points path. Ubuntu 安装脚本加入 `freeglut3-dev`（k 点查看器需要）。
- Fixed: Convergence › Forces and › Selected forces plotted nothing (empty template axes); average and maximum now match the legend. Convergence/phonon plots no longer come up blank after another page was shown (axes are fitted before the redraw). The left control panels of Mechanics › VAC and Dielectric (and other split panes) are no longer cut off.
  修复：Convergence › Forces 与 Selected forces 不画曲线（只有空坐标轴），平均值／最大值与图例对应；先看过其他页面后 Convergence／声子图不再空白（先定坐标范围再重画）；Mechanics › VAC、Dielectric 等左侧控制栏不再被截掉。
- Version number in About, `p4v --version`, and Windows `VERSION.txt`. About、`p4v --version` 及 Windows 包显示版本号。
- Earlier work (see `agent/update_history/`): Python 3 port, GTK3 interface, Models (bulk, surface, gas phase, NEB, Materials Project import), DOS analysis, POTCAR generation, resource hub, command-line tools, Windows portable build.
  此前已有（见更新记录）：Python 3 移植、GTK3 界面、Models（体相、表面、气相、NEB、Materials Project 导入）、DOS 分析、POTCAR 生成、资源页、命令行工具、Windows 便携版。
