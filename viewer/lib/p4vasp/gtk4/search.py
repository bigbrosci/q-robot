"""Ctrl+K function search: type part of a name, Enter runs the first match.

Commands are (label, group, keywords, callback); the window registers them.
"""
from p4vasp.gtk4 import Gtk
from p4vasp.i18n import tr


class Command:
    def __init__(self, label, group, run, keywords=''):
        self.label, self.group, self.run, self.keywords = label, group, run, keywords

    def matches(self, words):
        text = ('%s %s %s' % (self.label, self.group, self.keywords)).lower()
        return all(word in text for word in words)


class CommandSearch(Gtk.SearchEntry):
    """Search entry in the header bar with a result list in a popover."""

    def __init__(self):
        super().__init__(placeholder_text=tr('Search functions (Ctrl+K)'), width_chars=28)
        self.commands = []
        self.results = []
        self.list = Gtk.ListBox(selection_mode=Gtk.SelectionMode.BROWSE)
        self.list.add_css_class('navigation-sidebar')
        self.list.connect('row-activated', lambda box, row: self.run(row.get_index()))
        self.popover = Gtk.Popover(autohide=False, has_arrow=False, position=Gtk.PositionType.BOTTOM)
        self.popover.set_child(self.list)
        self.popover.set_parent(self)
        self.connect('search-changed', lambda *_: self.update())
        self.connect('activate', lambda *_: self.run(0))
        self.connect('stop-search', lambda *_: self.clear())
        self.connect('unrealize', lambda *_: self.popover.popdown())
        self.connect('destroy', lambda *_: self.popover.unparent())

    def add(self, label, group, run, keywords=''):
        self.commands.append(Command(label, group, run, keywords))

    def search(self, text):
        words = text.lower().split()
        return [c for c in self.commands if c.matches(words)] if words else []

    def update(self):
        self.results = self.search(self.get_text())[:12]
        while (row := self.list.get_row_at_index(0)) is not None:
            self.list.remove(row)
        for command in self.results:
            box = Gtk.Box(spacing=12)
            box.append(Gtk.Label(label=command.label, xalign=0, hexpand=True))
            group = Gtk.Label(label=command.group, xalign=1)
            group.add_css_class('dim-label')
            box.append(group)
            self.list.append(box)
        if not self.results and self.get_text().strip():
            self.list.append(Gtk.Label(label=tr('Nothing found'), margin_top=6, margin_bottom=6))
        if self.get_text().strip():
            self.popover.set_size_request(max(320, self.get_width()), -1)
            self.popover.popup()
        else:
            self.popover.popdown()

    def run(self, index):
        if 0 <= index < len(self.results):
            command = self.results[index]
            self.clear()
            command.run()
            return command
        return None

    def clear(self):
        self.set_text('')
        self.results = []
        self.popover.popdown()
