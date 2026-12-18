# 机器学习力场预优化 / Machine-learned force fields（p4v relax）

`p4v relax` 用机器学习力场（MACE、Meta FAIR Chemistry 的 UMA 等）在本机快速优化结构，得到 VASP 的初始结构。无图形界面，可加 `--json` 供脚本和 AI 助手使用。

> 力场能量不是 VASP 能量：只用优化后的结构，不要把力场能量与 VASP 能量混在同一张能量图里。最终结果仍以 VASP 为准。

## 1. 安装（可选）

每种力场单独一个环境（MACE 与 fairchem 依赖的 e3nn／PyTorch 版本冲突），不影响主程序和科学环境：

```bash
bash install/install-mlip.sh mace --cpu       # → .venv-mace；--cpu 安装 CPU 版 PyTorch（体积小很多）
bash install/install-mlip.sh fairchem --cpu   # → .venv-fairchem（Meta UMA）
```

- 不加 `--cpu` 时 pip 安装默认 PyTorch（Linux 上为 CUDA 版，数 GB），有 NVIDIA GPU 时用。
- 若当前 Python 没有可用的 PyTorch 包，指定较旧版本：`PYTHON=python3.12 bash install/install-mlip.sh mace --cpu`。
- 模型首次使用时自动下载：MACE 存于 `~/.cache/mace`；UMA 存于 Hugging Face 缓存。
- UMA 权重需授权：先在 <https://huggingface.co/facebook/UMA> 同意许可，再登录一次 `.venv-fairchem/bin/hf auth login`。p4vasp 不保存该 token。请自行确认 UMA 许可条款是否适合你的用途；MACE-MP 为 MIT 许可。
- 目前支持 Linux／WSL／macOS；Windows 安装包不包含 PyTorch，所以 MACE 和 UMA 只能从源码运行；EMT（测试势）在 Windows 安装包中可用（1.7.1 起，经自带的模型 worker 运行）。

## 2. 用法

```bash
p4v relax POSCAR                                    # 默认 mace-mp-medium，fmax 0.05 eV/Å
p4v relax CONTCAR --model mace-mp-medium-mpa-0 --fmax 0.03
p4v relax POSCAR --model uma-s-1p1 --task oc20      # 表面＋吸附物
p4v relax POSCAR --model uma-s-1p1 --task omat --cell   # 体相，同时优化晶胞
p4v relax POSCAR --model mace-mp-medium --single    # 只算能量和力，不写文件
p4v relax POSCAR --json                             # 一个 JSON 对象（schema p4vasp-cli/1）
p4v relax --help
```

| 模型 | 后端 | 说明 |
|---|---|---|
| `mace-mp-<名称>` | MACE | 传给 `mace_mp(model=<名称>)`，如 `mace-mp-small`、`mace-mp-medium`、`mace-mp-medium-mpa-0`、`mace-mp-medium-omat-0` |
| `mace-file:<路径>` | MACE | 本地 `.model` 文件 |
| `uma-*`、`esen-*` | fairchem | 必须给 `--task`：`oc20` 表面吸附（RPBE）、`omat` 体相（PBE/PBE+U）、`omol` 分子、`odac` MOF、`omc` 分子晶体 |
| `emt` | ASE | EMT 测试势（Cu、Ag、Au、Ni、Pd、Pt、Al、H、C、N、O），只用于测试 |

模型名称随上游版本变化，以各项目文档为准。

其他参数：`--optimizer BFGS|LBFGS|FIRE`（默认 BFGS）、`--steps`（默认 500）、`--device auto|cpu|cuda`、`--cell`（FrechetCellFilter，仅用于体相）、`-o` 输出路径、`--force` 覆盖。

## 3. 输出

默认写在输入文件所在目录，已存在时不覆盖（加 `--force`）：

- `POSCAR_mlip`：优化后的结构（Direct 坐标，元素顺序不变，selective dynamics 中固定的原子保持固定）。
- `relax_mlip.traj`：ASE 轨迹，可用 `ase gui relax_mlip.traj` 查看。
- `relax_mlip.json`：记录模型、task、后端版本、设备、步数、是否收敛、初末能量及 fmax。

文件名中的 POSCAR／CONTCAR 在轨迹和记录文件名中替换为 relax，因为 ASE 会把含 POSCAR 的文件名当作 VASP 格式读取。`fmax` 只统计可移动原子。未在步数内收敛时仍写出结构，并给出提示（JSON 中为 `converged: false` 和 `warnings`）。

## 4. 注意

- `oc20` 的训练数据为 RPBE、无色散校正；MACE-MP 默认也无色散。弱吸附（如烷烃物理吸附）的几何和能量不可靠。
- 力场只用来缩短 VASP 优化，不能替代 VASP；不同模型或 task 之间的能量也不能直接比较。
- 中断（Ctrl-C）时已写出的轨迹保留。
