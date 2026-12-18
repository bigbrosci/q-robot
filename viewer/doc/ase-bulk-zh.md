# 使用ASE生成体相结构

更新日期：2026年12月8日（新增 Materials Project 导入，见第5节；页面分区）。入口：左侧 **Models → bulk**。

页面分三区：左上 **Build with ASE**（原型参数、Supercell、Build bulk），左下 **Import from Materials Project**（搜索、列表、Cell、独立的 Supercell、Import selected），右侧 **Structure**（嵌入结构图、晶胞信息、Cancel、Open 3D window、Save POSCAR、状态）。分隔条可拖动；窗口较矮时 Materials Project 区可滚动。右侧标题显示当前结构来自 ASE 还是 Materials Project 的哪个 ID。修改某一区的参数只清除由该区生成的结构。

本页在p4vasp中提供参数界面，实际晶体构建调用ASE `ase.build.bulk`，超胞调用ASE重复晶胞功能。结构直接在p4vasp原生窗口预览，可保存POSCAR。bulk结果可在[Surface页](ase-surface-zh.md)点击Use bulk result作为切面来源；指数以实际生成晶胞为准。

## 1. 安装可选依赖

在项目根目录执行：

```bash
bash install/install-science.sh
```

bulk页面最下方显示按当前项目实际路径生成的安装命令，可选中复制或点击 **Copy command**；在终端粘贴运行即可，无需先切换目录。窗口较矮时向下滚动查看。页面不会自动执行安装。

脚本创建统一科学环境 `.venv-science` 并安装ASE、RDKit、pymatgen，不替换GTK应用使用的Python。当前维护设备已安装并验证，其他设备需单独执行。也可用 `P4VASP_ASE_PYTHON` 指向已安装兼容ASE的Python解释器。

GUI主进程不导入ASE或其NumPy；点击Build bulk才启动一个计算进程，任务结束即退出，没有常驻后台进程。支持取消，默认30秒超时，关闭页面时取消任务；默认单线程数值计算。

体相首版当时的验证范围为Linux／WSL；11月21日Windows便携包已包含Bulk与ASE并完成成品检查。Surface首版另见其指南，本轮未生成新的Windows包；macOS未在本轮核验。

## 2. 填写结构参数

| 项目 | 用法 |
| --- | --- |
| Element / formula | 一个结构原型的化学式，例如Cu、Si、NaCl、ZnS、CaF2；不要填写Cu32来表示超胞 |
| Crystal structure | 选择晶体原型，必须与化学式的元素数、配比匹配 |
| Cell type | primitive为原胞，orthorhombic为正交晶胞，cubic为立方晶胞；具体组合需ASE支持 |
| a、b、c | 晶格参数，单位Å；仅当前晶型需要的输入框可编辑 |
| alpha | 菱方晶格夹角，单位度，范围0—120之间，不含端点 |
| u | 纤锌矿结构内部坐标，无量纲，范围0—1之间，不含端点 |
| n1、n2、n3 | 沿生成晶胞三个基矢的重复次数，各为1—100整数；不是始终沿屏幕XYZ方向 |

初始Cu／fcc／a=3.615 Å为可修改的演示输入，不是自动优化后的晶格常数。所有启用的晶格参数必须明确填写，不自动猜测长度。

支持以下13个ASE原型：sc、fcc、bcc、diamond、hcp、bct、rocksalt、zincblende、cesiumchloride、fluorite、wurtzite、orthorhombic、rhombohedral。

hcp、bct、wurtzite需要a和c；orthorhombic需要a、b和c；rhombohedral需要a和alpha，部分结构还依赖ASE已有的基元资料，例如Bi。这里是预定义晶体原型，不是任意化合物的空间群建模器。某些晶型不支持指定的正交／立方晶胞形式，程序会显示ASE错误，不静默替换结构。ASE 3.29.0的tetragonal路径在核验中不支持所需生成方式，首版不列入选项。

总原子数上限为10000，会在创建超胞前校验；不接受无效元素、非有限或非正长度、非整数重复数及退化晶胞。

## 3. 生成和预览

1. 点击 **Build bulk**。
2. 等待完成；期间设置暂时锁定，界面仍可响应，可点击Cancel取消。
3. 查看化学式、原子数、ASE版本、实际晶胞基矢和体积。
4. 结构自动显示在右侧嵌入图中（拖动旋转、滚轮缩放）。需要原生 3D 窗口时点击 **Open 3D window**，在独立原生结构窗口旋转、缩放查看。默认显示晶胞边框，首次预览按原子和完整晶胞共同取景，避免晶胞角落被裁出窗口。

例如：Cu，fcc，cubic，a=3.615 Å，重复2×2×2，应得到32个Cu原子，晶胞边长7.23 Å。

预览与气相预览复用会话内辅助窗口，窗口标题与元素显示参数按模型更新。预览不改写当前加载系统，也不通过方向键／Delete编辑当前系统。预览不是原子结构优化；旋转窗口不会旋转保存的科学坐标。

改变任何设置都会使旧结果失效，并禁用预览／保存，需重新Build bulk，避免把新参数与旧结构混淆。

## 4. 保存与重建 POSCAR

点击 **Save POSCAR**，填写新文件夹名称与父目录。新文件夹包含 `POSCAR`、`rebuild_bulk.py` 和 `rebuild_bulk.sh`。不覆盖已有文件夹，取消不写文件，保存失败显示错误。两个脚本保留成功生成时的晶体原型、晶胞形式、晶格参数和全部重复数。

```bash
p4v bulk Cu fcc cubic --a 3.615 --repeat 2 2 2 -o POSCAR
python rebuild_bulk.py -o POSCAR.python
bash rebuild_bulk.sh POSCAR.command
```

新命令在无界面模式下通过同一 ASE worker 生成一个 POSCAR。`--repeat` 默认 `1 1 1`；其他晶型按需使用 `--b`、`--c`、`--alpha` 或 `--u`。运行 `p4v bulk --help` 查看选项，源码版也可用 `bash bin/p4v.sh bulk ...`。已有输出文件不会被覆盖。

Python 脚本只需 ASE，可编辑其中的 `REQUEST`，建议使用保存时标注的 ASE 版本。Bash 脚本内含可复制编辑的 `p4v bulk` 命令，使用 PATH 上的 `p4v`，也可回退到导出机器的启动器。两个脚本未指定输出时都在当前目录创建 `POSCAR.rebuilt`。

本页生成结构和重建脚本，不生成INCAR、KPOINTS或POTCAR，不设置磁矩、自旋、U／J或计算任务。POSCAR按元素分组、使用Direct坐标；没有额外添加固定原子约束。保存后使用Open打开该POSCAR，即可进入现有Show／Build／Move等编辑流程。

预览和保存读取同一份生成结果，不根据当前表单再次偷偷计算。会话结果只暂存于页面内存，离开Models前请先保存。

## 5. 从 Materials Project 导入（2026-12-08）

1. 先在 **Settings → General → Materials Project** 填入 API key 并点 Save。key 在 materialsproject.org 登录后的账户页（Dashboard / API）获取。key 只保存在 `~/.p4vasp/mp_api_key`（仅本人可读），不进 `~/.p4vasp/resources`、备份、Git 或保存的结构文件夹；未保存时也读取环境变量 `MP_API_KEY` 或 `PMG_MAPI_KEY`。
2. 在 bulk 页左下 **Import from Materials Project** 区输入 ID（`mp-149`，可多个）、化学式（`Fe2O3`，可用 `*`）或化学体系（`Li-Fe-O`），点 Search。列表按 energy above hull 由低到高显示最多 50 条（不含已废弃条目），列出空间群、原子数及 stable／theoretical 标记。
3. 选中一行，选择 Cell：`as stored`（数据库中的计算晶胞）、`primitive` 或 `conventional`（pymatgen 标准化，symprec 0.1），并在本区的 Supercell n1–n3 设置超胞（与 ASE 区的超胞互不影响）；点 Import selected 或双击该行。结构显示在右侧，随后 Open 3D window、Save POSCAR 和 Surface 页的 Use bulk result 与普通 bulk 结果相同。
4. Save POSCAR 生成新文件夹（默认名如 `mp-149_Si8`），包含 `POSCAR` 和 `mp_source.json`（ID、数据库版本、晶胞选择、重复数、获取时间；不含 key）。不生成 rebuild 脚本：重新获取需要网络和 key，数据库也可能更新。

说明：导入的是数据库中的 DFT 弛豫结构（泛函视条目而定），晶格常数不等于你的计算设置下的优化结果，使用前请核对。请求在独立科学进程中经官方 REST 接口（`api.materialsproject.org`，请求头 `X-API-KEY`）完成，使用 Python 标准库 urllib 和已有的 pymatgen，不新增依赖；GUI 进程不导入 pymatgen，超时 60 秒，可取消。

## 6. 验证范围

本机Linux／X11已验证真实ASE几何（13个原型样例、FCC晶胞与超胞体积／数目、NaCl配比与最近邻距离、HCP与菱方参数）、输入拒绝、跨Python进程POSCAR交接、缺依赖提示、取消／超时回收，以及实际GTK／原生预览和保存弹窗。

检查使用合成模型与临时目录；不代表材料基态结构、DFT收敛或所有用户化合物均已验证。ASE／新NumPy组合在几何测试中可出现弃用提示，现有Resources回归退出仍见cmatrix析构警告，均未作为本次修复成果。完整GTK已知失败套件、其他平台及Windows重新打包未运行。

Materials Project 导入（2026-12-08，Linux/WSL）：模拟 HTTP 响应的离线测试（查询解析、请求头与参数、排序、三种晶胞与超胞、错误信息不含 key、key 文件权限）及无窗口 GTK 测试（Settings 保存 key、搜索、导入 conventional、保存文件夹）通过；尚未用真实 key 联网测试，也未在 macOS／Windows 或 Windows 打包中验证。

来源：[ASE晶体构建接口](https://docs.ase-lib.org/ase/build/build.html)；[Materials Project API](https://api.materialsproject.org/docs)。
