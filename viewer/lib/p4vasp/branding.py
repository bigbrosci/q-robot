"""Public identity of the Q-Robot desktop viewer."""

from pathlib import Path
from p4vasp import p4vasp_home

ICON_DIR = Path(p4vasp_home) / 'data' / 'icons'
NAME = 'Q-Robot'
APP_ID = 'io.github.bigbrosci.QRobot'
WEBSITE = 'https://github.com/bigbrosci/q-robot'

DOCS = WEBSITE + '/blob/main/'
VIEWER_GUIDE = DOCS + 'docs/visualization.md'
INSTALL_GUIDE = DOCS + 'install/INSTALL.md'
AGENT_GUIDE = DOCS + 'docs/agents.md'
HISTORY = WEBSITE + '/commits/main/'
