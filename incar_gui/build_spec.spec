# Build from incar_gui with PyInstaller.
import sys
from pathlib import Path

a = Analysis(
    ["app.py"],
    pathex=[str(Path(SPECPATH).parent)],
    datas=[("templates", "templates"), ("static", "static"),
           ("figs", "figs"), ("task_config.json", ".")],
)
pyz = PYZ(a.pure)
if sys.platform == "darwin":
    exe = EXE(pyz, a.scripts, [], exclude_binaries=True,
              name="INCAR_Generator", console=False)
    folder = COLLECT(exe, a.binaries, a.datas, name="INCAR_Generator")
    app = BUNDLE(
        folder,
        name="INCAR_Generator.app",
        bundle_identifier="com.qrobot.incargenerator",
    )
else:
    exe = EXE(pyz, a.scripts, a.binaries, a.datas, [],
              name="INCAR_Generator", console=True)
