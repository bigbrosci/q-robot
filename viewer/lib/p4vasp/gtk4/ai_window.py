"""V2 window as AI tools (adapter for p4vasp.ai.interface): every Ctrl+K function and what
the window shows (open tabs, current structure, selected atoms, sidebar section).

Ids are "group › label" as Ctrl+K shows them.  Called from the assistant's worker thread;
every GTK call goes through the main loop.
"""
import os

from p4vasp.ai.interface import in_main_thread
from p4vasp.gtk4 import GLib

SEP = ' › '


class CommandWindow:
    def __init__(self, window):
        self.window = window

    def _commands(self):
        return [(command.group + SEP + command.label, command) for command in self.window.search.commands]

    def commands(self):
        return in_main_thread(GLib.idle_add, lambda: [
            dict(id=key, label=command.label, group=command.group, keywords=command.keywords)
            for key, command in self._commands()])

    def run(self, command_id):
        def activate():
            for key, command in self._commands():
                if key == command_id:
                    command.run()
                    return 'Opened %s.' % command_id
            raise LookupError(command_id)
        return in_main_thread(GLib.idle_add, activate)

    def state(self):
        return in_main_thread(GLib.idle_add, self._state)

    def _state(self):
        window = self.window
        state = {'open_tabs': window.tabs.get_n_pages(), 'sidebar': window.sections.get_selected_row().section}
        document = window.current_document()
        if document is None:
            state['current_tab'] = None
            return state
        path = document.get('path')
        state['current_tab'] = {'title': str(document.get('title') or ''), 'file': os.path.basename(path) if path else None,
                                'folder': window._folder(document)}
        structure = document.get('structure')
        if structure is not None:
            state['atoms'] = len(structure)
        view = window.current_view()
        if view is not None:
            atoms = [index+1 for index in view.selected_atoms()]
            state['selected_atoms'] = atoms[:200]
            if len(atoms) > 200:
                state['selected_atoms_total'] = len(atoms)
        return state
