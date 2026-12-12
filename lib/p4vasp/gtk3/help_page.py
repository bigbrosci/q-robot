"""Sidebar "Help": how to use p4vasp, shown in the main window.

Mouse and keyboard in the structure views, the main buttons, and the p4v
command-line tools and scripts.  The text is kept here as data (SECTIONS),
so a test can check it against the code; commands have a Copy button.
"""
from p4vasp.gtk3 import Gtk, Gdk

# (title, kind, rows): kind 'keys' = [(keys, action)], 'commands' = [(command, what it does)],
# 'text' = [paragraph, ...]
SECTIONS = [
    ("Getting started", "text", [
        "Open a VASP folder or file with Open (or File › Load system), or drag it onto the window. "
        "The left buttons then work on the current system, shown at the top.",
        "Show: 3D structure.  Control: view, repeats, sphere size, XDATCAR playback.  Build: edit atoms, "
        "lattice and selective dynamics.  INCAR: make an INCAR.  Analysis: DOS, convergence, vibrations, "
        "STM and the other tools.  AI chat: a summary to paste into a chat.  Models: build bulk, surfaces, "
        "molecules, adsorption and NEB images.",
        "Settings › General: POTCAR library, default sphere size, theme and accent color.  "
        "Settings › Elements: element colors, radii and POTCAR defaults.",
    ]),
    ("Mouse in the structure view", "keys", [
        ("Left drag", "Rotate"),
        ("Ctrl + left drag", "Move the selected atoms (Show, Build); spin the view when nothing is selected"),
        ("Middle drag", "Pan"),
        ("Right drag  /  scroll wheel", "Zoom"),
        ("Shift + left drag", "Select or deselect the atoms in a box"),
        ("Drop files or folders on the window", "Open them (POSCAR, CONTCAR, vasprun.xml, OUTCAR, DOSCAR, XDATCAR, ...)"),
    ]),
    ("Keyboard in the structure view", "keys", [
        ("Space", "Select or deselect the atom under the pointer"),
        ("Esc", "Clear the selection; cancel a box or a drag"),
        ("Delete", "Remove the selected atoms (Show, Build)"),
        ("← → ↑ ↓", "Move the selected atoms in the screen plane (Show, Build)"),
        ("Shift + ← → ↑ ↓", "Rotate the selected atoms about their center of mass (Show, Build)"),
        ("× on an atom", "The atom has at least one fixed coordinate (selective dynamics F)"),
    ]),
    ("Plots (DOS, convergence, ...)", "keys", [
        ("Toolbar above the plot", "Fit all, fit x or y, zoom to a box, move, pick a point, save an image"),
        ("Analysis › Local DOS+bands control", "Choose atoms, orbitals and spin for the local DOS"),
    ]),
    ("Open files from the terminal", "commands", [
        ("p4v", "Open the main window (reads vasprun.xml or DOSCAR in the current folder if present)"),
        ("p4v POSCAR", "Open a structure (also CONTCAR, *.vasp, and *.xyz, *.cif through ASE)"),
        ("p4v vasprun.xml", "Open a calculation: structure, energies, DOS, bands"),
        ("p4v XDATCAR", "Open a trajectory; play it with Control"),
        ("p4v OUTCAR", "Open a frequency calculation; then Analysis › Vibrations"),
        ("p4v --version", "Print the p4vasp version"),
    ]),
    ("Command-line tools (no window)", "commands", [
        ("p4v tools", "List all tools; add --help to any of them"),
        ("p4v energy", "Energy / force table of every calculation below this folder (--csv e.csv)"),
        ("p4v structure .", "Last ionic step as POSCAR_final (--step initial, --step 10, --xyz)"),
        ("p4v minforce .", "Ionic step with the lowest maximal force as POSCAR_minforce"),
        ("p4v extract .", "Rebuild POSCAR, INCAR and KPOINTS from vasprun.xml"),
        ("p4v supercell CONTCAR 2 2 1", "Repeat a structure, keeping species blocks and F flags"),
        ("p4v unselect CONTCAR", "Remove selective dynamics"),
        ("p4v sortz CONTCAR", "Sort atoms by z within each element"),
        ("p4v pp Cu O H", "Write POTCAR (without names: from POSCAR and your saved defaults)"),
        ("p4v DOSCAR 1-4 d both -6 0 out.csv", "d-band analysis without the window (p4v --dos-analysis --help)"),
        ("p4v bulk Cu fcc cubic --a 3.615 -o POSCAR", "Build a bulk cell (p4v bulk --help)"),
        ("p4v relax POSCAR", "Pre-relax with a machine-learned force field (MACE; --model, --task)"),
        ("p4v POSCAR -o top.png --view top", "Save a picture of the structure without opening the window"),
        ("p4v energy . --json", "Any tool with --json prints one JSON object for scripts and AI agents"),
        ("p4vasp-console.exe energy", "Windows exe: use p4vasp-console.exe in place of p4v for the tools above"),
    ]),
    ("Scripts in the p4vasp folder", "commands", [
        ("bin/p4v.sh", "Launcher used by the p4v command on macOS and Linux"),
        ("bin/p4v-windows.cmd", "Launcher on Windows"),
        ("bin/vasp_tools.py", "The p4v tools commands (energy, structure, ...), run with the science Python"),
        ("bin/mlip_relax.py", "The p4v relax command, run with the force-field environment"),
        ("install/install.sh", "Install or update p4vasp (see install/install.md)"),
    ]),
    ("More", "text", [
        "doc/usage_commands.md: all commands with examples.  doc/interface-guide-zh.md: the full interface guide.  "
        "About › About p4vasp: version and credits.  Website: https://p4vasp.github.io  Source: https://github.com/bigbrosci/p4vasp/tree/p4vasp-py3",
    ]),
]


def copy_text(text):
    clipboard = Gtk.Clipboard.get(Gdk.SELECTION_CLIPBOARD)
    clipboard.set_text(text, -1); clipboard.store()


class HelpPage(Gtk.Box):
    def __init__(self):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        self.set_border_width(12)
        title = Gtk.Label(xalign=0); title.set_markup('<b>How to use p4vasp</b>')
        self.pack_start(title, False, False, 0)
        scroll = Gtk.ScrolledWindow()
        scroll.set_policy(Gtk.PolicyType.NEVER, Gtk.PolicyType.AUTOMATIC)
        body = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=4)
        body.set_margin_end(12)
        self.copy_buttons = {}
        for heading, kind, rows in SECTIONS:
            label = Gtk.Label(xalign=0); label.set_markup('<b>%s</b>' % heading)
            label.get_style_context().add_class('analysis-heading')
            body.pack_start(label, False, False, 0)
            if kind == 'text':
                for paragraph in rows:
                    text = Gtk.Label(label=paragraph, xalign=0); text.set_line_wrap(True)
                    text.set_selectable(True)
                    body.pack_start(text, False, False, 2)
                continue
            grid = Gtk.Grid(column_spacing=16, row_spacing=4)
            grid.get_style_context().add_class('help-table')
            for row, (left, right) in enumerate(rows):
                key = Gtk.Label(xalign=0); key.set_selectable(True)
                if kind == 'commands':
                    key.set_markup('<tt>%s</tt>' % left.replace('&', '&amp;').replace('<', '&lt;'))
                    button = Gtk.Button(label='Copy'); button.set_relief(Gtk.ReliefStyle.NONE)
                    button.set_tooltip_text('Copy this command')
                    button.connect('clicked', lambda _b, t=left: copy_text(t))
                    self.copy_buttons[left] = button
                    grid.attach(button, 2, row, 1, 1)
                else:
                    key.set_markup('<b>%s</b>' % left.replace('&', '&amp;'))
                key.set_size_request(300, -1)
                what = Gtk.Label(label=right, xalign=0); what.set_line_wrap(True); what.set_hexpand(True)
                what.get_style_context().add_class('dim-label')
                grid.attach(key, 0, row, 1, 1); grid.attach(what, 1, row, 1, 1)
            body.pack_start(grid, False, False, 2)
        scroll.add(body)
        self.pack_start(scroll, True, True, 0)
