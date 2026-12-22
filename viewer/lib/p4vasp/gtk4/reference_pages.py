"""In-window keyboard reference and offline learning library."""
import json
from pathlib import Path

from gi.repository import Pango
from p4vasp import p4vasp_home
from p4vasp.gtk4 import Adw, GLib, Gtk
from p4vasp.gtk4.help_dialog import SECTIONS
from p4vasp.i18n import language, tr


def label(text, style=None, **kwargs):
    result = Gtk.Label(label=text, xalign=0, wrap=True, wrap_mode=Pango.WrapMode.WORD_CHAR, **kwargs)
    if style:
        result.add_css_class(style)
    return result


def column(spacing=10, margin=0):
    return Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=spacing,
                   margin_start=margin, margin_end=margin, margin_top=margin, margin_bottom=margin)


def scroll(child):
    return Gtk.ScrolledWindow(child=child, vexpand=True, hscrollbar_policy=Gtk.PolicyType.NEVER)


class ShortcutsPage(Gtk.ScrolledWindow):
    """Use the same bindings as F1, grouped by where they work."""

    def __init__(self):
        super().__init__(hscrollbar_policy=Gtk.PolicyType.NEVER)
        content = column(12, 24)
        self.set_child(content)
        content.append(label(tr('Shortcuts'), 'title-1'))
        self.groups = [section for section in SECTIONS if section[1] == 'keys']
        for title, _, rows in self.groups:
            content.append(label(title, 'heading', margin_top=8))
            table = column(spacing=10, margin=14)
            table.set_hexpand(True)
            for key, description in rows:
                row = Gtk.Box(spacing=16)
                keys = label(key, 'heading', valign=Gtk.Align.START)
                keys.set_size_request(210, -1)
                row.append(keys)
                row.append(label(description, hexpand=True, selectable=True))
                table.append(row)
            card = Gtk.Box()
            card.add_css_class('card')
            card.append(table)
            content.append(card)


def load_library():
    path = Path(p4vasp_home) / 'data' / 'resources' / 'learning.json'
    return json.loads(path.read_text(encoding='utf-8'))


class ResourcesPage(Gtk.Box):
    """Searchable category, group and article views with local navigation."""

    def __init__(self):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=14, margin_start=20,
                         margin_end=20, margin_top=18, margin_bottom=12)
        self.library = load_library()
        self.chinese = language() in ('zh_CN', 'zh_TW')
        self.entries = {}
        self.index = {}
        self.by_url = {}
        for category, groups in self.library.items():
            for group, entries in groups.items():
                for entry in entries:
                    key = (category, group, entry['title'])
                    self.entries[key] = entry
                    self.index[key] = ' '.join((*key, tr(category), json.dumps(entry, ensure_ascii=False))).casefold()
                    for url in entry['links'].values():
                        self.by_url.setdefault(url, []).append(key)
        self.history = []
        self.position = -1
        bar = Gtk.Box(spacing=8)
        bar.append(label(tr('Resources'), 'title-1', margin_end=8))
        self.back = Gtk.Button(icon_name='go-previous-symbolic', tooltip_text=tr('Go back'))
        self.forward = Gtk.Button(icon_name='go-next-symbolic', tooltip_text=tr('Go forward'))
        self.back.connect('clicked', lambda *_: self.go(-1))
        self.forward.connect('clicked', lambda *_: self.go(1))
        bar.append(self.back)
        bar.append(self.forward)
        self.search = Gtk.SearchEntry(placeholder_text=tr('Search resources'), hexpand=True)
        self.handler = self.search.connect('search-changed', self.search_changed)
        bar.append(self.search)
        bar.append(Gtk.Button(label=tr('Links'), action_name='win.resources',
                              tooltip_text=tr('Resources (databases, tools, links)')))
        self.append(bar)
        body = Gtk.Box(spacing=16, vexpand=True)
        self.append(body)
        self.navigation = column(3)
        index = scroll(self.navigation)
        index.set_size_request(225, -1)
        body.append(index)
        body.append(Gtk.Separator(orientation=Gtk.Orientation.VERTICAL))
        self.details = Gtk.ScrolledWindow(hexpand=True, hscrollbar_policy=Gtk.PolicyType.NEVER)
        body.append(self.details)
        self.visit(('Lessons',), '')

    def search_changed(self, entry):
        # Replacing selected text first emits an empty search. Wait for
        # the edit to finish before recording the result in Back history.
        GLib.idle_add(self.filter)

    def filter(self):
        query = self.search.get_text().strip()
        if query == self.query:
            return
        matches = self.matches(query)
        target = ('Lessons',)
        if query:
            target = next((k for k in matches if query.casefold() in
                           (k[-1].casefold(), self.entries[k].get('zh_title', '').casefold())),
                          matches[0] if matches else ())
        self.visit(target, query)

    def matches(self, query):
        words = query.casefold().split()
        return [key for key, text in self.index.items() if all(word in text for word in words)]

    def visit(self, key, query=''):
        state = (key, query)
        if self.history and self.history[self.position] == state:
            return
        del self.history[self.position + 1:]
        self.history.append(state)
        self.history = self.history[-100:]
        self.position = len(self.history) - 1
        self.render()

    def go(self, delta):
        if 0 <= self.position + delta < len(self.history):
            self.position += delta
            self.render()

    def link(self, text, key, *, query='', active=False):
        button = Gtk.Button(child=label(text, max_width_chars=26))
        button.add_css_class('suggested-action' if active else 'flat')
        button.connect('clicked', lambda *_: self.visit(key, query))
        return button

    def render(self):
        self.current, self.query = self.history[self.position]
        self.back.set_sensitive(self.position > 0)
        self.forward.set_sensitive(self.position + 1 < len(self.history))
        if self.search.get_text().strip() != self.query:
            with self.search.handler_block(self.handler):
                self.search.set_text(self.query)
        nav = self.navigation
        while nav.get_first_child():
            nav.remove(nav.get_first_child())
        if self.query:
            matches = self.matches(self.query)
            nav.append(label(f"{tr('Resources')} · {len(matches)}", 'heading'))
            for key in matches:
                nav.append(self.link(key[-1], key, query=self.query, active=key == self.current))
        else:
            for name, groups in self.library.items():
                count = sum(map(len, groups.values()))
                active = self.current[0] == name
                nav.append(self.link(f'{tr(name)}  ·  {count}', (name,), active=active))
                if active:
                    for group in groups:
                        if group:
                            button = self.link(group, (name, group), active=self.current == (name, group))
                            button.set_margin_start(14)
                            nav.append(button)
        page = column(12)
        page.set_margin_end(12)
        self.details.set_child(page)
        self.details.get_vadjustment().set_value(0)
        if not self.current:
            page.append(Adw.StatusPage(title=tr('Nothing found'), icon_name='system-search-symbolic'))
        elif len(self.current) == 3:
            self.article(page)
        else:
            self.overview(page)

    def overview(self, page):
        category = self.current[0]
        groups = self.library[category]
        if len(self.current) == 2:
            page.append(self.link(tr(category), (category,)))
            groups = {self.current[1]: groups[self.current[1]]}
        page.append(label(tr(self.current[-1]), 'title-2'))
        if len(self.current) == 1 and all(groups):
            self.branches(page, category, groups)
            return
        for group, entries in groups.items():
            for entry in entries:
                title = entry['title']
                row = self.link(title, (category, group, title))
                line = Gtk.Box(spacing=14)
                line.append(label(title, 'heading', width_chars=20, max_width_chars=26))
                line.append(label(entry['description'], 'dim-label', hexpand=True))
                row.set_child(line)
                page.append(row)

    def branches(self, page, category, groups):
        # Balance the topic branches without large gaps under shorter lists.
        tree = Gtk.Box(spacing=14, homogeneous=True)
        page.append(tree)
        sides = [column(14), column(14)]
        for side in sides:
            tree.append(side)
        heights = [0, 0]
        expanded = sum(map(len, groups.values())) <= 40
        for group, entries in groups.items():
            i = 0 if heights[0] <= heights[1] else 1
            heights[i] += 1 + (len(entries) if expanded else 0)
            card = column()
            card.add_css_class('card')
            sides[i].append(card)
            branch = Gtk.Expander(expanded=expanded, margin_top=12, margin_bottom=12,
                                  margin_start=12, margin_end=12)
            branch.set_label_widget(label(f'{group}  ·  {len(entries)}', 'heading'))
            card.append(branch)
            topics = column(1)
            topics.set_margin_top(6)
            branch.set_child(topics)
            for entry in entries:
                title = entry['title']
                text = entry.get('zh_title', title) if self.chinese else title
                button = self.link(text, (category, group, title))
                button.set_tooltip_text(entry['description'])
                topics.append(button)

    def article(self, page):
        category, group, title = self.current
        entry = self.entries[self.current]
        crumbs = Gtk.Box(spacing=6)
        crumbs.append(self.link(tr(category), (category,)))
        if group:
            crumbs.append(label('›', 'dim-label'))
            crumbs.append(self.link(group, (category, group)))
        page.append(crumbs)
        if self.chinese and 'zh_title' in entry:
            title = entry['zh_title'] + ' · ' + title
        page.append(label(title, 'title-1', selectable=True))
        page.append(label(entry['description'], selectable=True))
        if 'steps' in entry:
            steps = column(12, 14)
            for i, text in enumerate(entry['steps'], 1):
                row = Gtk.Box(spacing=12)
                row.append(label(str(i), 'heading', valign=Gtk.Align.START))
                row.append(label(text, selectable=True))
                steps.append(row)
            card = Gtk.Box()
            card.add_css_class('card')
            card.append(steps)
            page.append(card)
        for heading, value in entry.get('facts', {}).items():
            page.append(label(tr(heading), 'heading'))
            page.append(label(value, selectable=True))
        page.append(label(tr('Links'), 'heading'))
        related = {}
        for name, url in entry['links'].items():
            button = Gtk.LinkButton.new_with_label(url, name)
            button.set_halign(Gtk.Align.START)
            button.get_child().set_wrap(True)
            page.append(button)
            for key in self.by_url[url]:
                if key != self.current:
                    related[key] = key[-1]
        if related:
            page.append(label(tr('Related topics'), 'heading'))
            for key, text in related.items():
                page.append(self.link(text, key))
