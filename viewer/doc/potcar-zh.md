# POTCAR 生成 / POTCAR generation

在计算目录运行最短命令：

```bash
p4v pp
```

与 `p4v potcar` 等价。自动读取当前目录的 POSCAR，按物种顺序生成 POTCAR，使用保存的库和元素默认种类；只有一套本地库时无需先配置。已有输出默认不覆盖。

```bash
p4v pp Cu O H           # 手动给出物种顺序，采用个人默认／官方推荐
p4v pp Cu_pv O H        # 明确指定 Cu_pv
p4v pp Cu=Cu O          # 本次明确使用无后缀 Cu，覆盖个人默认
p4v pp --force          # 明确允许替换已有 POTCAR
p4v pp --help
```

偶尔需要时可用 `--poscar PATH`、`--library PATH`（或本地子目录名）和 `-o PATH`。设置保存后，日常仍只需 `p4v pp`。命令在加载 GTK／FLTK 之前分派，不需要显示环境、ASE 或 pymatgen。不修改 POSCAR 或 INCAR，也不自动计算 NELECT。

## 本地库

把用户自己的 6.4 赝势放入 `database/potpaw_PBE.64/`，保留元素子目录：

```text
database/potpaw_PBE.64/Cu_pv/POTCAR
database/potpaw_PBE.64/O/POTCAR
```

其他版本放入并列目录，例如 `database/potpaw_PBE.54/Cu_pv/POTCAR`。不同交换关联类型也分开，例如 `database/potpaw_LDA.64/`。旧的已保存 `database/potcars` 或 `database/6.4` 路径在该目录不存在时自动接到 `database/potpaw_PBE.64`，并沿用其元素偏好。

多套库需要明确选择，不自动混用。生成窗口可 Browse 选择外部目录。目前读取解压后的 `种类/POTCAR`，不自动解压 `.Z`／`.gz`。

可在库根目录放可选 `.p4vasp-library.json`：

```json
{"label": "PBE 6.4", "release": "6.4", "functional": "PBE"}
```

这只是用户标签，不代表已验证发行版本；单个文件日期不足以可靠确认整套库版本。没有标签时显示目录名及版本未核验提示。

Git 只跟踪该目录的 README，实际赝势及本地标签均被忽略，不随 GitHub 或 Windows 程序分发。Windows 冻结程序在启动程序旁的 `database/potpaw_PBE.64/` 等版本目录查找，也可 Browse 指定外部库；尚未在 Windows 实测。

## 图形界面和默认种类

打开 POSCAR 后，点击结构视图工具栏末尾的 **POTCAR**。程序使用保存的库和元素默认种类，直接在载入结构文件的目录生成 POTCAR，不需要再次打开文件或选择输出路径。启动预览、Show、Control／Build 共用视图均提供此按钮；没有本地源文件的模型需先保存并打开 POSCAR。File 菜单中的 Generate POTCAR 已移除。

完成后显示可逐格复制的表格：元素、原子数、赝势种类、ENMAX、ZVAL 和该物种的价电子总数，同时显示库／版本标签、输出路径、最大 ENMAX 和中性体系价电子总数。ENMAX 来自 POTCAR，不等于自动修改 INCAR 的 ENCUT；带电 NELECT 也不自动填写。

已有文件与当前默认完全一致时不重写；不同时只询问是否替换，不弹出文件或路径选择。缺失文件或配置会显示原因。生成使用完整初始结构，不受选区、隐藏和晶胞显示副本影响，也不会自动保存模型编辑到 POSCAR。请先单独保存对结构的修改。INCAR 页保留 Generate POTCAR 高级窗口，可手动选择来源、种类和保存位置。

在 **Settings → Elements → 点击元素** 的属性窗口中，POTCAR defaults 将本地种类显示为互斥按钮，例如 **Cu**、**Cu_pv**；当前选择高亮，窗口变窄时自动换行。点击按钮查看对应的只读 ZVAL／ENMAX，再点击底部 **Save** 保存默认选择；仅切换按钮不会写入设置。官方标准 DFT 推荐另行显示。

个人配置为 `~/.p4vasp/resources/potcar.json`，采用字段覆盖，重启后保留且不会被 `git pull` 重置。不同库的种类选择分别保存；生成窗口和命令行下次读取这些设置。

内置推荐为 `data/resources/potcar.json`，来源为 [VASP Wiki 推荐赝势表](https://vasp.at/wiki/Recommended_pseudopotentials)，核对日期 2026-12-01，采用 2026-10 起的标准 DFT 推荐，不是 GW 或极高精度参考预设。官方说明旧库也应在可用时采用当前推荐名称。缺少推荐或本地文件时要求用户明确选择，不偷偷换成普通势、`_sv` 或另一版本；个人选择优先于推荐更新。

生成前检查每个文件的单数据集完整性、目录／TITEL 名称、正数 ZVAL／ENMAX 和 LEXCH，禁止混合交换关联类型。逐字节拼接，不重写内容。输出先写临时文件，再发布到目标；默认独占创建，覆盖需显式选择。不写入选定源库。

POSCAR 须有明确物种行及匹配计数，支持重复物种块，不排序或去重。缺少明确物种的 VASP4 文件需手动指定，不从注释猜元素。此功能检查组织和拼接，不替代赝势适用性、收敛性或 VASP 计算验收。

## English quick reference

Run `p4v pp` (alias of `p4v potcar`) in a calculation directory to assemble POTCAR in POSCAR species order. Use `p4v pp Cu O H` for explicit order, `Cu_pv` for a variant, or `Cu=Cu` to force the bare potential for that run. Output is protected unless `--force` is supplied.

Copy your unpacked `variant/POTCAR` directories into `database/potpaw_PBE.64/`, with sibling folders such as `database/potpaw_PBE.54/` for other versions. A sole library is selected automatically; multiple libraries require a choice. Click POTCAR at the end of the structure toolbar to generate beside the loaded local structure with saved defaults; no source/path chooser is shown. A copyable report lists the library, species, potentials, ENMAX, ZVAL and neutral valence-electron counts. The File entry is removed; INCAR retains the advanced dialog. Identical output is left untouched; a different existing POTCAR needs replacement confirmation. In Settings → Elements, click an element, select a highlighted variant button and click Save; buttons wrap and do not persist changes until Save. Personal per-library overrides live outside Git. The bundled standard-DFT recommendation records its official source and date; missing recommended variants require an explicit choice.

The tool concatenates validated local files without changing their bytes, rejects mixed exchange-correlation families and does not infer release versions from dates. It does not modify INCAR, calculate NELECT or distribute potential files. See the update history for Linux/WSLg verification; Windows/macOS remain unverified.
