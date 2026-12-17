# QRob

QRob (Q-robot) is a toolkit of small command-line helpers for everyday VASP
work: preparing POSCAR, INCAR, KPOINTS and POTCAR inputs, reading OUTCAR and
vasprun.xml results, thermochemistry, and Slurm job checks.

QRob 是一套用于 VASP 日常处理的命令行小工具：准备输入文件、读取计算结果、热化学分析和 Slurm 任务检查。

## Layout

| Folder | What it holds |
| --- | --- |
| `actions_py/` | Python commands ([usage](actions_py/USAGE.md)) |
| `actions_bash/` | Shell and Slurm helpers |
| `brain/` | Shared parsers and parameter data used by the commands |
| `incar_gui/` | A small Flask web page for composing INCAR files ([introduction](incar_gui/INTRODUCTION.md)) |
| `books/` | Reference structures and example calculations |
| `friends/` | Third-party VTST scripts |
| `install/` | Environment file and shell setup snippets |
| `manual/` | Longer and historical documentation |
| `tests/` | Regression tests |

## Getting started

```bash
mkdir -p ~/bin && cd ~/bin
git clone https://github.com/bigbrosci/qrob.git
conda env create -f qrob/install/qrob_env.yml
conda activate qrob
```

Then add the lines in [install/bashrc](install/bashrc) (or
[install/zshrc](install/zshrc)) to your shell profile so the commands are on
your `PATH`. Full steps are in [install/INSTALL.md](install/INSTALL.md), and
an overview is in [manual/qrob.md](manual/qrob.md).

POTCAR files are not included; you need your own licensed POTCAR library.

## Tests

```bash
python -m pytest -q tests
```

## License

[MIT](LICENSE)
