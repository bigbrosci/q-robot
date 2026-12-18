# POTCAR 6.4 / 6.4 赝势库

将自己的 6.4 赝势子目录复制到这里，保留 `种类/POTCAR` 格式。
Copy your own unpacked 6.4 potential directories here, preserving this layout:

```text
database/potpaw_PBE.64/
├── README.md
├── Cu_pv/POTCAR
├── O/POTCAR
└── H/POTCAR
```

其他版本使用并列目录，例如 `database/potpaw_PBE.54/`。不同交换关联类型也应分开，例如 `database/potpaw_LDA.64/`。多套库请在 Generate POTCAR 中选择并保存默认库。
Use sibling directories for other versions or functional families, e.g. `database/potpaw_PBE.54/` or `database/potpaw_LDA.64/`. Save a default library in Generate POTCAR when several are present.

在计算目录运行 `p4v pp`。目录名和可选 `.p4vasp-library.json` 是用户提供的版本标签，不代表已核验发行版本。Git 只跟踪本说明，不上传实际赝势或本地标签。
Run `p4v pp` in a calculation directory. Directory names and optional `.p4vasp-library.json` labels are user-provided, not verified release identities. Only this README is tracked; potentials and local labels stay Git-ignored.

详见 / See [POTCAR guide](../../doc/potcar-zh.md).
