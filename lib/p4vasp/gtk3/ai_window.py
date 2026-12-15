"""1.x window as AI tools (adapter for p4vasp.ai.interface): every menu-bar item, every
sidebar page and the Models tabs ("Sidebar › Models › surface"), and what the window shows
(current system, Show frame, selected atoms).

Ids are the menu path of English item names ("Analysis › DOS + bands"), so they stay the
same whatever the interface language; labels are what the user sees.  Called from the
assistant's worker thread; every GTK call goes through the main loop.
"""
from p4vasp.ai.interface import in_main_thread
from p4vasp.gtk3 import Gtk, GLib

SEP = ' › '


def _name(item):
    name = item.get_name() or ''
    return item.get_label() if not name or name.startswith('Gtk') else name


# Sidebar buttons ("astart <applet class>") by English id, whatever the interface language.
SIDEBAR = {'StructureWindowApplet': 'Show', 'StructureWindowControlApplet': 'Control', 'BuilderApplet': 'Build',
           'IncarApplet': 'INCAR', 'AnalysisApplet': 'Analysis', 'ChatContextApplet': 'AI chat',
           'ModelsApplet': 'Models', 'HelpApplet': 'Help'}


class MenuWindow:
    def __init__(self, menubar_source=None, toolbar_source=None):
        self.menubar_source = menubar_source   # callable -> Gtk.MenuBar (tests); else the main frame's
        self.toolbar_source = toolbar_source   # callable -> sidebar Gtk.Toolbar (tests); else the main frame's

    def _menubar(self):
        if self.menubar_source is not None:
            return self.menubar_source()
        from p4vasp.applet import getAppletFrame
        frame = getAppletFrame()
        return getattr(frame, 'menubar', None)

    def _items(self):
        found = []

        def walk(menu, ids, labels):
            for item in menu.get_children():
                if not isinstance(item, Gtk.MenuItem) or isinstance(item, Gtk.SeparatorMenuItem):
                    continue
                if not item.get_visible():
                    continue
                label = (item.get_label() or _name(item) or '').replace('_', '')
                path, shown = ids+[_name(item)], labels+[label]
                if item.get_submenu() is not None:
                    walk(item.get_submenu(), path, shown)
                elif item.get_sensitive():
                    found.append((SEP.join(path), shown, item))
        bar = self._menubar()
        if bar is not None:
            walk(bar, [], [])
        return found

    def _toolbar(self):
        if self.toolbar_source is not None:
            return self.toolbar_source()
        from p4vasp.applet import getAppletFrame
        return getattr(getAppletFrame(), 'toolbar', None)

    def _sidebar(self):
        """(id, label, button, models tab index or None, search words) for the sidebar pages."""
        found = []
        bar = self._toolbar()
        for button in (bar.get_children() if bar is not None else []):
            name = (button.get_name() or '').split()
            if not isinstance(button, Gtk.ToolButton) or len(name) != 2 or name[0] != 'astart' or not button.get_visible():
                continue
            english = SIDEBAR.get(name[1].rsplit('.', 1)[-1], name[1].rsplit('.', 1)[-1])
            label = button.get_label() or english
            found.append(('Sidebar' + SEP + english, label, button, None, 'sidebar page'))
            if english == 'Models':
                from p4vasp.applet.ModelsApplet import TABS
                for index, (title, words) in enumerate(TABS):
                    found.append(('Sidebar' + SEP + 'Models' + SEP + title, title, button, index, words))
        return found

    def commands(self):
        return in_main_thread(GLib.idle_add, lambda: [
            dict(id=key, label=shown[-1], group=SEP.join(shown[:-1]) or 'Menu', keywords=key)
            for key, shown, _ in self._items()] + [
            dict(id=key, label=label, group='Sidebar' + (SEP + 'Models' if tab is not None else ''),
                 keywords=key + ' ' + words) for key, label, _, tab, words in self._sidebar()])

    def run(self, command_id):
        def activate():
            for key, _, item in self._items():
                if key == command_id:
                    item.activate()
                    return 'Opened %s.' % command_id
            for key, _, button, tab, _ in self._sidebar():
                if key == command_id:
                    button.emit('clicked')
                    if tab is not None:
                        show_models_tab(tab)
                    return 'Opened %s.' % command_id
            raise LookupError(command_id)
        return in_main_thread(GLib.idle_add, activate)

    def state(self):
        return in_main_thread(GLib.idle_add, window_state)


def models_applet():
    from p4vasp.applet import applets
    from p4vasp.applet.ModelsApplet import ModelsApplet
    for applet in list(applets()):
        if isinstance(applet, ModelsApplet) and getattr(applet, 'notebook', None) is not None:
            return applet
    return None


def show_models_tab(index, tries=50):
    """Switch the Models page to a tab once the page exists (it is built after the click)."""
    def attempt():
        nonlocal tries
        applet = models_applet()
        if applet is not None:
            applet.notebook.set_current_page(index)
            return False
        tries -= 1
        return tries > 0
    if attempt():
        GLib.timeout_add(100, attempt)


def window_state():
    from p4vasp.SystemPM import getCurrentSystemPM, systemlist
    from p4vasp.Selection import selection
    system = getCurrentSystemPM()
    state = {'open_systems': len(systemlist())}
    if system is None:
        state['current_system'] = None
        return state
    state['current_system'] = {'name': str(getattr(system, 'NAME', '') or ''), 'folder': str(system.PATH)}
    try:
        structure = system.INITIAL_STRUCTURE
        state['atoms'] = len(structure) if structure is not None else 0
    except Exception:
        state['atoms'] = None
    try:
        from p4vasp.applet import applets
        from p4vasp.applet.StructureWindowApplet import StructureWindowApplet
        viewer = applets().findActive(StructureWindowApplet)
        if viewer is not None and viewer.system is system and viewer.swin is not None:
            sequence = viewer.getSequence()
            state['show_frame'] = {'frame': viewer.index+1, 'frames': len(sequence) if sequence is not None else 0}
    except Exception:
        pass
    atoms = sorted({index+1 for index in selection().getAtoms()})
    state['selected_atoms'] = atoms[:200]
    if len(atoms) > 200:
        state['selected_atoms_total'] = len(atoms)
    return state
