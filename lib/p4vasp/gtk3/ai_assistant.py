"""AI chat › Assistant: ask Claude (cloud) or an Ollama model (local) about the current calculation.

Same as the V2 AI assistant panel (since 1.3.0); the assistant itself is the shared,
GTK-free package p4vasp.ai: its tools read the calculation's files (never POTCAR), run
p4vasp functions and open menu items; tools that change files run only after the user
confirms them in the card on this page.

- Conversations belong to the calculation folder of the current system and stay while
  p4vasp runs (STORE), also when the page is closed and opened again; each folder can
  hold several (the Conversation list, + starts one, the bin deletes one).
- Settings (models, effort, local server) are in a separate window (Settings…), so the
  conversation keeps the room.
- Files written by a tool are listed under the answer (Reply.written).
- ask() blocks, so it runs in a worker thread; the reply comes back with
  GLib.idle_add. confirm(tool, arguments) is called in that worker: it shows the
  pending-change card and waits until the user applies or ignores the change (a new
  conversation or closing the page counts as ignore).
- Off by default (~/.p4vasp/ai_settings.json, shared with V2). A changed provider or
  model starts a new conversation for the next question.
- Tools (p4vasp.ai.tools): the calculation files, p4v command-line functions and, through
  gtk3/ai_window.py, every menu-bar item.  Tools that write files show a card with the
  command line and wait for Run / Ignore.
- The cloud provider needs the optional anthropic package (bash install/install-ai.sh);
  the page says so. The key is never shown: `ant auth login`, ANTHROPIC_API_KEY or
  ~/.p4vasp/anthropic_api_key.
"""
from dataclasses import asdict
import os
import threading
import weakref

from p4vasp.gtk3 import Gtk, GLib
from p4vasp.i18n import tr
from p4vasp.ai.chats import Conversation, FolderChats  # noqa: F401 (shared with V2)

PROVIDER_NAMES = (('anthropic', 'Cloud: Claude'), ('openai', 'Cloud: DeepSeek / Qwen (OpenAI-compatible)'),
                  ('ollama', 'Local: Ollama'))
EFFORT_NAMES = (('low', 'Low (fast, fewer tokens)'), ('medium', 'Medium (default)'), ('high', 'High'),
                ('xhigh', 'Extra high'), ('max', 'Maximum (slowest)'))
TOOL_NOTES = {'list_calculation_files': 'Listed the calculation files', 'read_vasp_file': 'Read the file %s',
              'set_incar_tag': 'Proposed INCAR change %s'}


def anthropic_missing():
    """True when the cloud provider's package is not installed (find_spec only, no import)."""
    from p4vasp.ai import sdk
    return sdk.missing()


def missing_note():
    from p4vasp.ai import sdk
    return sdk.missing_message(tr)


def command_text(conversation, tool, arguments):
    """The command a file-changing tool will run (shown on the confirmation card)."""
    assistant = getattr(conversation, 'assistant', None)
    toolbox = getattr(assistant, 'toolbox', None)
    try:
        return toolbox.describe(tool.name, arguments) if toolbox is not None else tool.name
    except Exception:
        return tool.name


def load_settings():
    from p4vasp.ai import settings
    return settings.load()


def save_settings(value):
    from p4vasp.ai import settings
    return settings.save(value)


def describe(settings):
    return '%s · %s' % (tr(dict(PROVIDER_NAMES)[settings.provider]), settings.model)


def heading(text):
    label = Gtk.Label(xalign=0)
    label.set_markup('<b>%s</b>' % GLib.markup_escape_text(tr(text)))
    return label


def caption(text=''):
    label = Gtk.Label(label=text, xalign=0)
    label.set_line_wrap(True)
    label.set_max_width_chars(70)
    label.get_style_context().add_class('dim-label')
    return label


CSS = b"""
.p4v-chat-user { background-color: rgba(53, 132, 228, 0.16); border-radius: 10px; }
.p4v-chat-ai { background-color: rgba(127, 127, 127, 0.10); border-radius: 10px; }
.p4v-chat-who { font-size: smaller; font-weight: bold; }
"""
_css = []


def chat_css():
    """Bubble colours (translucent, so they suit light and dark themes); installed once."""
    if not _css:
        from p4vasp.gtk3 import Gdk
        provider = Gtk.CssProvider()
        provider.load_from_data(CSS)
        screen = Gdk.Screen.get_default()
        if screen is not None:
            Gtk.StyleContext.add_provider_for_screen(screen, provider, Gtk.STYLE_PROVIDER_PRIORITY_APPLICATION)
        _css.append(provider)


def labelled(text, icon):
    button = Gtk.Button(label=text)
    button.set_image(Gtk.Image.new_from_icon_name(icon, Gtk.IconSize.BUTTON))
    button.set_always_show_image(True)
    return button


class Bubble(Gtk.Box):
    """One line of the conversation: the user's on the right in blue, the AI's on the left in grey,
    tool lines and notes dim; get_text() gives the text."""

    def __init__(self, kind, text):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=2)
        self.kind = kind
        self.label = Gtk.Label(label=text, xalign=0)
        self.label.set_line_wrap(True)
        self.label.set_line_wrap_mode(2)  # word or char
        self.label.set_selectable(True)
        if kind in ('user', 'assistant'):
            chat_css()
            who = Gtk.Label(label=tr('You') if kind == 'user' else tr('AI'), xalign=0)
            who.get_style_context().add_class('p4v-chat-who')
            self.pack_start(who, False, False, 0)
            self.set_border_width(0)
            self.get_style_context().add_class('p4v-chat-user' if kind == 'user' else 'p4v-chat-ai')
            self.set_halign(Gtk.Align.END if kind == 'user' else Gtk.Align.START)
            for widget in (who, self.label):
                widget.set_margin_start(10)
                widget.set_margin_end(10)
            who.set_margin_top(6)
            self.label.set_margin_bottom(8)
            if kind == 'user':
                self.set_margin_start(60)
            else:
                self.set_margin_end(30)
        elif kind in ('tool', 'note'):
            self.label.get_style_context().add_class('dim-label')
        elif kind == 'error':
            self.label.set_markup('<span foreground="#c01c28">%s</span>' % GLib.markup_escape_text(text))
        self.pack_start(self.label, False, False, 0)
        self.show_all()

    def get_text(self):
        return self.label.get_text()


STORE = {}                  # calculation folder -> FolderChats, kept while p4vasp runs
LAST_FOLDER = [None]        # folder of the conversation shown last (1.18.1)
PAGES = weakref.WeakSet()   # open assistant pages (a closed sidebar page is rebuilt on return)


def pages_showing(conversation):
    return [page for page in list(PAGES) if page.alive and page.conversation is conversation]


class AssistantPage(Gtk.Box):
    provider_factory = None  # tests: callable(settings) -> provider (no network)

    def __init__(self, folder_source):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=8)
        self.set_border_width(12)
        self.folder_source = folder_source   # callable -> calculation folder or None
        from p4vasp.gtk3.ai_window import MenuWindow
        self.window = MenuWindow()           # menu bar and window state as AI tools
        self.conversation = None
        self.chats = None
        self.syncing = False
        self.alive = True
        title = Gtk.Label(xalign=0)
        title.set_markup('<b>%s</b>' % GLib.markup_escape_text(tr('AI assistant')))
        self.pack_start(title, False, False, 0)

        top = Gtk.Box(spacing=10)
        self.enabled = Gtk.CheckButton(label='Use the AI assistant')
        self.enabled.set_tooltip_text('Off by default; questions go to the model chosen below')
        self.enabled.connect('toggled', lambda *_: self._setting(enabled=self.enabled.get_active()))
        self.provider = Gtk.ComboBoxText()
        for key, name in PROVIDER_NAMES:
            self.provider.append(key, name)
        self.provider.connect('changed', lambda *_: self._setting(provider=self.provider.get_active_id()))
        self.settings_button = Gtk.Button(label='Settings…')
        self.settings_button.set_tooltip_text('Claude effort, DeepSeek/Qwen service and key, local server address and model name')
        self.settings_button.connect('clicked', lambda *_: self.open_settings())
        top.pack_start(self.enabled, False, False, 0)
        top.pack_start(Gtk.Label(label='Model'), False, False, 0)
        top.pack_start(self.provider, False, False, 0)
        top.pack_start(self.settings_button, False, False, 0)
        self.pack_start(top, False, False, 0)
        self.settings_dialog = None
        self.settings_grid = self.settings_section()

        chats = Gtk.Box(spacing=6)
        self.chooser = Gtk.ComboBoxText()
        self.chooser.set_tooltip_text('Earlier conversations of this calculation folder stay here while p4vasp runs')
        self.chooser.connect('changed', lambda *_: self.choose(self.chooser.get_active_id()))
        self.new_button = Gtk.Button(label='+')
        self.new_button.set_tooltip_text('New conversation; earlier ones stay in the list')
        self.new_button.connect('clicked', lambda *_: self.new_conversation())
        self.delete_button = Gtk.Button.new_from_icon_name('user-trash-symbolic', Gtk.IconSize.BUTTON)
        self.delete_button.set_tooltip_text('Delete this conversation')
        self.delete_button.connect('clicked', lambda *_: self.delete_conversation())
        chats.pack_start(Gtk.Label(label='Conversation'), False, False, 0)
        chats.pack_start(self.chooser, True, True, 0)
        chats.pack_start(self.new_button, False, False, 0)
        self.copy_button = labelled('Copy all', 'edit-copy-symbolic')
        self.copy_button.set_tooltip_text('Copy the whole conversation')
        self.copy_button.connect('clicked', lambda *_: self.copy_all())
        self.save_button = labelled('Save conversation', 'document-save-symbolic')
        self.save_button.set_tooltip_text('Save the whole conversation as a file in the p4vasp_ai/chats folder')
        self.save_button.connect('clicked', lambda *_: self.save_conversation())
        chats.pack_start(self.delete_button, False, False, 0)
        chats.pack_start(self.copy_button, False, False, 0)
        chats.pack_start(self.save_button, False, False, 0)
        self.pack_start(chats, False, False, 0)
        self.state = caption()
        self.state.set_selectable(True)
        self.pack_start(self.state, False, False, 0)

        self.transcript = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        self.transcript.set_border_width(8)
        self.scroller = Gtk.ScrolledWindow()
        self.scroller.set_policy(Gtk.PolicyType.NEVER, Gtk.PolicyType.AUTOMATIC)
        self.scroller.set_shadow_type(Gtk.ShadowType.IN)
        self.scroller.add(self.transcript)
        self.pack_start(self.scroller, True, True, 0)

        self.card = Gtk.Frame()
        inner = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
        inner.set_border_width(8)
        self.card_title = Gtk.Label(xalign=0)
        self.card_title.set_line_wrap(True)
        self.card_body = Gtk.Label(xalign=0)
        self.card_body.set_line_wrap(True)
        self.card_body.set_selectable(True)
        buttons = Gtk.Box(spacing=6)
        self.ignore_button = Gtk.Button(label='Ignore')
        self.ignore_button.connect('clicked', lambda *_: self.answer(False))
        self.confirm_button = Gtk.Button(label='Apply change')
        self.confirm_button.get_style_context().add_class('suggested-action')
        self.confirm_button.connect('clicked', lambda *_: self.answer(True))
        buttons.pack_end(self.confirm_button, False, False, 0)
        buttons.pack_end(self.ignore_button, False, False, 0)
        # a long preview (generated INCAR) scrolls inside the card; the buttons stay visible
        self.card_scroller = Gtk.ScrolledWindow()
        self.card_scroller.set_policy(Gtk.PolicyType.NEVER, Gtk.PolicyType.AUTOMATIC)
        self.card_scroller.set_propagate_natural_height(True)
        self.card_scroller.set_max_content_height(160)
        self.card_scroller.add(self.card_body)
        for widget in (self.card_title, self.card_scroller, buttons):
            inner.pack_start(widget, False, False, 0)
        self.card.add(inner)
        self.card.set_no_show_all(True)
        inner.show_all()
        self.pack_start(self.card, False, False, 0)

        line = Gtk.Box(spacing=6)
        self.entry = Gtk.Entry()
        self.entry.set_placeholder_text('Ask about this calculation (Enter sends)')
        self.entry.connect('activate', lambda *_: self.send())
        self.entry.connect('changed', lambda *_: self.update_controls())
        self.spinner = Gtk.Spinner()
        self.send_button = Gtk.Button(label='Send')
        self.send_button.get_style_context().add_class('suggested-action')
        self.send_button.connect('clicked', lambda *_: self.send())
        line.pack_start(self.entry, True, True, 0)
        from p4vasp.gtk3.suggestion_marks import badge
        self.suggestion_mark = badge('windows_chinese')   # Chinese input on Windows (万里云-激发态, 2026-12-16)
        if self.suggestion_mark is not None:
            line.pack_start(self.suggestion_mark, False, False, 0)
        line.pack_start(self.spinner, False, False, 0)
        line.pack_start(self.send_button, False, False, 0)
        self.pack_start(line, False, False, 0)
        PAGES.add(self)
        self.connect('map', lambda *_: self.refresh())
        self.connect('destroy', lambda *_: self.shutdown())
        self.refresh()

    # ---- settings -----------------------------------------------------------------------
    def settings_section(self):
        from p4vasp.ai.providers import MODELS, OPENAI_PRESETS
        self.models = list(MODELS)
        grid = Gtk.Grid(column_spacing=10, row_spacing=6)
        grid.set_border_width(6)
        intro = caption('The assistant reads INCAR, KPOINTS, POSCAR, CONTCAR, OUTCAR, OSZICAR and vasprun.xml in the calculation folder (never POTCAR) and changes INCAR only after you confirm each change.')
        grid.attach(intro, 0, 0, 3, 1)
        self.claude_model = Gtk.ComboBoxText()
        self.claude_model.connect('changed', lambda *_: self._setting(anthropic_model=self.claude_model.get_active_id()))
        self.effort = Gtk.ComboBoxText()
        for key, name in EFFORT_NAMES:
            self.effort.append(key, name)
        self.effort.set_tooltip_text('How thoroughly the model works; higher is slower and uses more tokens')
        self.effort.connect('changed', lambda *_: self._setting(effort=self.effort.get_active_id()))
        self.key_info = caption()
        self.key_info.set_selectable(True)
        self.service = Gtk.ComboBoxText()
        for key, name, _url, _model in OPENAI_PRESETS:
            self.service.append(key, name)
        self.service.append('custom', 'Other (type the address)')
        self.service.connect('changed', lambda *_: self.choose_service(self.service.get_active_id()))
        self.openai_url = Gtk.Entry()
        self.openai_model = Gtk.Entry()
        self.openai_key = Gtk.Entry()
        self.openai_key.set_visibility(False)
        self.openai_key.set_placeholder_text('Paste a new key here, then Apply')
        self.openai_key.set_tooltip_text('Saved in ~/.p4vasp/api_keys.json, readable only by you; never shown again')
        self.openai_info = caption()
        self.openai_info.set_selectable(True)
        self.url = Gtk.Entry()
        self.ollama_model = Gtk.Entry()
        for entry in (self.openai_url, self.openai_model, self.openai_key, self.url, self.ollama_model):
            entry.connect('activate', lambda *_: self.apply_local())
        rows = ((None, heading('Claude')), (None, caption('Always the cheapest Claude model, with prompt caching: the tools and earlier turns of a conversation are billed at about a tenth on later questions.')),
                ('Claude model', self.claude_model), ('Effort', self.effort), (None, self.key_info),
                (None, heading('DeepSeek, Qwen and other OpenAI-compatible services')),
                ('Service', self.service), ('Server address', self.openai_url), ('Model name', self.openai_model),
                ('API key', self.openai_key), (None, self.openai_info),
                (None, heading('Local: Ollama')),
                ('Server address', self.url), ('Local model name', self.ollama_model),
                (None, caption('A model running in Ollama (ollama.com) that supports tool calling; no key, and nothing leaves the computer when the address is this machine.')))
        for row, (label, widget) in enumerate(rows, 1):
            if label is None:
                grid.attach(widget, 0, row, 3, 1)
                continue
            grid.attach(Gtk.Label(label=label, xalign=0), 0, row, 1, 1)
            widget.set_hexpand(True)
            grid.attach(widget, 1, row, 2, 1)
        apply_button = Gtk.Button(label='Apply')
        apply_button.set_tooltip_text('Save the addresses, model names and key typed above')
        apply_button.set_halign(Gtk.Align.END)
        grid.attach(apply_button, 2, len(rows)+1, 1, 1)
        apply_button.connect('clicked', lambda *_: self.apply_local())
        return grid

    def choose_service(self, key):
        """A preset fills the address and model name (the user can still edit them)."""
        from p4vasp.ai.providers import OPENAI_PRESETS
        if self.syncing or key in (None, 'custom'):
            return False
        for preset, _name, url, model in OPENAI_PRESETS:
            if preset == key:
                return self._setting(openai_url=url, openai_model=model)
        return False

    def open_settings(self):
        """The settings window (made on first use, hidden when closed)."""
        if self.settings_dialog is None:
            dialog = Gtk.Dialog(title='AI assistant settings', modal=False)
            dialog.set_default_size(560, -1)
            dialog.add_button('Close', Gtk.ResponseType.CLOSE)
            dialog.get_content_area().set_border_width(10)
            dialog.get_content_area().pack_start(self.settings_grid, True, True, 0)
            dialog.connect('response', lambda d, *_: (self.apply_local(), d.hide()))
            dialog.connect('delete-event', lambda d, *_: d.hide() or True)
            self.settings_dialog = dialog
        toplevel = self.get_toplevel()
        if isinstance(toplevel, Gtk.Window):
            self.settings_dialog.set_transient_for(toplevel)
        self.refresh()
        self.settings_dialog.show_all()
        self.settings_dialog.present()
        return self.settings_dialog

    def apply_local(self):
        key = self.openai_key.get_text().strip()
        settings = load_settings()
        saved = self._setting(ollama_url=self.url.get_text().strip(),
                              ollama_model=self.ollama_model.get_text().strip() or settings.ollama_model,
                              openai_url=self.openai_url.get_text().strip().rstrip('/') or settings.openai_url,
                              openai_model=self.openai_model.get_text().strip() or settings.openai_model)
        if saved and key:
            from p4vasp.ai.settings import save_key
            try:
                save_key(load_settings().openai_url, key)
                self.openai_key.set_text('')
            except (OSError, ValueError) as error:
                self.note = tr('Not saved: %s') % tr(str(error))
            self.refresh()
        return saved

    def _setting(self, **values):
        if self.syncing:
            return False
        settings = load_settings()
        for key, value in values.items():
            setattr(settings, key, value)
        saved = True
        try:
            save_settings(settings)
            self.note = ''
        except (OSError, ValueError) as error:
            self.note = tr('Not saved: %s') % tr(str(error))
            saved = False
        self.refresh()
        return saved

    def load_controls(self, settings):
        self.syncing = True
        try:
            self.enabled.set_active(settings.enabled)
            self.provider.set_active_id(settings.provider)
            ids = [m for m, _ in self.models]
            if settings.anthropic_model not in ids:
                self.models.append((settings.anthropic_model, settings.anthropic_model))  # saved by hand
            self.claude_model.remove_all()
            for model, name in self.models:
                self.claude_model.append(model, '%s (%s)' % (name, model))
            self.claude_model.set_active_id(settings.anthropic_model)
            self.effort.set_active_id(settings.effort)
            from p4vasp.ai.providers import preset_of
            self.service.set_active_id(preset_of(settings.openai_url))
            for entry, value in ((self.openai_url, settings.openai_url), (self.openai_model, settings.openai_model)):
                if not entry.has_focus():
                    entry.set_text(value)
            if not self.url.has_focus():
                self.url.set_text(settings.ollama_url)
            if not self.ollama_model.has_focus():
                self.ollama_model.set_text(settings.ollama_model)
        finally:
            self.syncing = False
        from p4vasp.ai.settings import key_path, saved_api_key
        lines = []
        if anthropic_missing():
            lines.append(missing_note())
        if os.environ.get('ANTHROPIC_API_KEY'):
            lines.append(tr('Key: from the ANTHROPIC_API_KEY environment variable.'))
        elif saved_api_key():
            lines.append(tr('Key: from %s.') % key_path())
        else:
            lines.append(tr('Sign in once with `ant auth login` in a terminal (recommended), or set ANTHROPIC_API_KEY, or put the key in %s (readable only by you). p4vasp never shows the key.') % key_path())
        self.key_info.set_text('\n'.join(lines))
        from p4vasp.ai.settings import key_env, keys_path, openai_key
        key, source = openai_key(settings.openai_url)
        from p4vasp.ai.settings import key_entry_hint
        self.openai_key.set_placeholder_text(key_entry_hint(settings.openai_url))
        if key:
            self.openai_info.set_text(tr('Key: from %s.') % source)
        else:
            self.openai_info.set_text(tr('No key yet: get one from the service\'s website, paste it above and press Apply (kept in %s, readable only by you), or set %s.')
                                      % (keys_path(), key_env(settings.openai_url)))

    # ---- the current conversation ------------------------------------------------------------
    def folder(self):
        try:
            folder = self.folder_source() if self.folder_source else None
        except Exception:
            folder = None
        from p4vasp.ai.chats import chat_folder
        folder = chat_folder(folder if folder and os.path.isdir(folder) else None, LAST_FOLDER[0])
        if folder:
            LAST_FOLDER[0] = folder
        return folder

    def refresh(self):
        """System or settings changed: show the folder's conversation and the state line."""
        if not self.alive:
            return
        settings = load_settings()
        self.load_controls(settings)
        folder = self.folder()
        self.chats = STORE.setdefault(folder, FolderChats(folder)) if folder else None
        conversation = self.chats.current if self.chats else None
        if conversation is not self.conversation:
            self.conversation = conversation
            self.show_entries()
        self.fill_chooser()
        lines = [self.note] if getattr(self, 'note', '') else []
        if not settings.enabled:
            lines.append(tr('Off. Turn it on above; nothing is sent until you ask.'))
        else:
            lines.append(tr('Model in use: %s') % describe(settings))
            if settings.provider == 'anthropic':
                if anthropic_missing():
                    lines.append(missing_note())
                lines.append(tr('Questions and the files the model reads are sent to Anthropic. POTCAR is never read.'))
            elif settings.provider == 'openai':
                lines.append(tr('Questions and the files the model reads are sent to %s. POTCAR is never read.') % settings.openai_url)
            else:
                lines.append(tr('Runs on %s; nothing leaves the computer if that is this machine.') % settings.ollama_url)
        lines.append(tr('Folder: %s') % folder if folder else
                     tr('Open a calculation file (or a structure saved in its folder) to ask about it.'))
        self.state.set_text('\n'.join(lines))
        self.show_pending()
        self.update_controls()

    def update_controls(self):
        settings = load_settings()
        conversation = self.conversation
        ready = bool(settings.enabled and conversation and not conversation.busy and conversation.pending is None
                     and not (settings.provider == 'anthropic' and anthropic_missing() and self.provider_factory is None))
        self.entry.set_sensitive(ready)
        self.send_button.set_sensitive(ready and bool(self.entry.get_text().strip()))
        self.new_button.set_sensitive(bool(conversation and conversation.entries))
        self.delete_button.set_sensitive(bool(conversation and (conversation.entries or len(self.chats.items) > 1)))
        self.copy_button.set_sensitive(bool(conversation and conversation.entries))
        self.save_button.set_sensitive(bool(conversation and conversation.entries))
        self.chooser.set_sensitive(bool(self.chats))
        if conversation is not None and conversation.busy:
            self.spinner.start()
        else:
            self.spinner.stop()

    # ---- conversations ---------------------------------------------------------------------
    def fill_chooser(self):
        self.syncing, was = True, self.syncing
        try:
            self.chooser.remove_all()
            for item in (self.chats.items if self.chats else []):
                self.chooser.append(str(item.number), item.title(tr('(empty)'))+(' …' if item.busy else ''))
            if self.conversation is not None:
                self.chooser.set_active_id(str(self.conversation.number))
        finally:
            self.syncing = was

    def choose(self, number):
        if self.syncing or not self.chats or number is None:
            return
        if self.chats.choose(number) is not self.conversation:
            self.refresh()

    def new_conversation(self):
        if self.chats is None:
            return
        self.chats.new()
        self.refresh()

    def delete_conversation(self):
        conversation = self.conversation
        if conversation is None:
            return
        self._release(conversation)  # a question still running is answered into the deleted conversation
        self.chats.delete(conversation)
        self.refresh()

    # ---- transcript ---------------------------------------------------------------------
    def show_entries(self):
        for child in self.transcript.get_children():
            self.transcript.remove(child)
        for kind, text in (self.conversation.entries if self.conversation else []):
            self._bubble(kind, text)

    def _bubble(self, kind, text):
        bubble = Bubble(kind, text)
        self.transcript.pack_start(bubble, False, False, 0)
        GLib.idle_add(self._scroll_down)
        return bubble

    def copy_all(self):
        """The whole conversation to the clipboard (Markdown text)."""
        from p4vasp.ai.chats import transcript
        from p4vasp.gtk3 import Gdk
        if self.conversation is None or not self.conversation.entries:
            return ''
        text = transcript(self.conversation, describe(load_settings()), tr)
        clipboard = Gtk.Clipboard.get(Gdk.SELECTION_CLIPBOARD)
        clipboard.set_text(text, -1)
        clipboard.store()
        self.note = tr('The whole conversation was copied.')
        self.refresh()
        return text

    def save_conversation(self):
        """Save the whole conversation as Markdown in <folder>/p4vasp_ai/chats/ (never overwrites)."""
        from p4vasp.ai.chats import save
        if self.conversation is None or not self.conversation.entries:
            return None
        try:
            path = save(self.conversation, describe(load_settings()), tr)
        except OSError as error:
            self.note = tr('Not saved: %s') % error
            self.refresh()
            return None
        self.note = tr('Conversation saved as %s') % path
        self.refresh()
        return path

    def _scroll_down(self):
        adjustment = self.scroller.get_vadjustment()
        adjustment.set_value(adjustment.get_upper())
        return False

    def add(self, conversation, kind, text):
        conversation.entries.append((kind, text))
        for page in pages_showing(conversation):  # also a page reopened since the question
            page._bubble(kind, text)
            if kind == 'user':
                page.fill_chooser()

    # ---- asking ---------------------------------------------------------------------------
    def make_assistant(self, conversation, settings):
        from p4vasp.ai import Assistant
        provider = self.provider_factory(settings) if self.provider_factory else None
        confirm = lambda tool, arguments, c=conversation: self.confirm(c, tool, arguments)  # noqa: E731
        return Assistant(settings, conversation.folder, confirm, provider=provider, interface=self.window)

    def send(self, text=None):
        text = (text if text is not None else self.entry.get_text()).strip()
        conversation = self.conversation
        settings = load_settings()
        if not text or conversation is None or conversation.busy or not settings.enabled:
            return False
        if conversation.assistant is None or conversation.made_with != asdict(settings):
            if conversation.assistant is not None:
                self.add(conversation, 'note', tr('Settings changed: a new conversation with %s') % describe(settings))
            try:
                conversation.assistant = self.make_assistant(conversation, settings)
            except Exception as error:
                self.add(conversation, 'error', tr(str(error)))
                return False
            conversation.made_with = asdict(settings)
        self.entry.set_text('')
        self.add(conversation, 'user', text)
        conversation.busy = True
        self.update_controls()
        assistant = conversation.assistant

        def work():
            try:
                reply, failure = assistant.ask(text), None
            except Exception as error:  # a provider bug must not leave the page busy
                reply, failure = None, error
            GLib.idle_add(self._answered, conversation, assistant, reply, failure)
        threading.Thread(target=work, daemon=True).start()
        return True

    def _answered(self, conversation, assistant, reply, failure):
        conversation.busy = False
        if conversation.assistant is not assistant:
            return False  # the conversation was deleted meanwhile
        if failure is not None:
            self.add(conversation, 'error', tr('The assistant failed: %s') % failure)
        else:
            for name, arguments, is_error in reply.tool_calls:
                self.add(conversation, 'tool', self.tool_note(name, arguments, is_error))
            if getattr(reply, 'written', None):
                self.add(conversation, 'note', tr('Saved in %s: %s') % (conversation.folder, ', '.join(reply.written)))
            if reply.error:
                self.add(conversation, 'error', tr(reply.error))
            else:
                self.add(conversation, 'assistant', reply.text or tr('(no text in the reply)'))
        for page in pages_showing(conversation):
            page.fill_chooser()
            page.update_controls()
        return False

    @staticmethod
    def tool_note(name, arguments, is_error):
        arguments = arguments if isinstance(arguments, dict) else {}
        if name == 'read_vasp_file':
            text = tr(TOOL_NOTES[name]) % arguments.get('name', '?')
        elif name == 'open_interface_function':
            text = tr('Opened %s') % arguments.get('id', '?')
        elif name == 'set_incar_tag':
            text = tr(TOOL_NOTES[name]) % ('%s = %s' % (str(arguments.get('tag', '?')).upper(), arguments.get('value', '')))
        else:
            text = tr(TOOL_NOTES[name]) if name in TOOL_NOTES else tr('Used %s') % name
        return '· '+text+(tr(' (failed)') if is_error else '')

    # ---- confirming a change (called in the worker thread) -------------------------------------
    def confirm(self, conversation, tool, arguments):
        event = threading.Event()
        pending = dict(tool=tool, arguments=dict(arguments), event=event, answer=False,
                       command=command_text(conversation, tool, arguments))

        def show():
            if conversation.assistant is None:
                event.set()
            else:
                conversation.pending = pending
                for page in pages_showing(conversation):
                    page.show_pending()
                    page.update_controls()
            return False
        GLib.idle_add(show)
        event.wait()
        return pending['answer']

    def show_pending(self):
        pending = self.conversation.pending if self.conversation else None
        self.card.set_visible(pending is not None)
        if pending is None:
            return
        arguments = pending['arguments']
        if pending['tool'].name != 'set_incar_tag':
            self.confirm_button.set_label(tr('Run'))
            self.card_title.set_markup('<b>%s</b>' % GLib.markup_escape_text(tr('Run a p4vasp function')))
            self.card_body.set_text('\n'.join((pending['command'], tr(
                'New files go into the calculation folder; nothing is overwritten.'))))
            return
        self.confirm_button.set_label(tr('Apply change'))
        tag, value = str(arguments.get('tag', '')).strip().upper(), str(arguments.get('value', '')).strip()
        current = self.current_value(tag)
        title = tr('Change INCAR: %s = %s') % (tag, value) if value else tr('Remove %s from INCAR') % tag
        self.card_title.set_markup('<b>%s</b>' % GLib.markup_escape_text(title))
        lines = [tr('Current value: %s') % (current if current is not None else tr('not set'))]
        if arguments.get('reason'):
            lines.append(tr('Reason given by the model: %s') % arguments['reason'])
        lines.append(tr('A copy of the current INCAR is kept as INCAR.before-ai.'))
        self.card_body.set_text('\n'.join(lines))

    def current_value(self, tag):
        path = os.path.join(self.conversation.folder, 'INCAR') if self.conversation else None
        try:
            with open(path, encoding='utf-8', errors='replace') as handle:
                for line in handle:
                    key, _, value = line.partition('=')
                    if key.strip().upper() == tag:
                        return value.split('!')[0].split('#')[0].strip()
        except (OSError, TypeError):
            return None
        return None

    def answer(self, accepted):
        conversation = self.conversation
        pending = conversation.pending if conversation else None
        if pending is None:
            return
        conversation.pending = None
        pending['answer'] = bool(accepted)
        arguments = pending['arguments']
        what = (pending['command'] if pending['tool'].name != 'set_incar_tag' else
                '%s = %s' % (str(arguments.get('tag', '')).upper(), arguments.get('value', '')))
        self.add(conversation, 'note', (tr('You applied: %s') if accepted else tr('You ignored: %s')) % what)
        pending['event'].set()
        self.show_pending()
        self.update_controls()

    @staticmethod
    def _release(conversation):
        conversation.assistant = None
        if conversation.pending is not None:
            conversation.pending['event'].set()  # answer stays False: ignored
            conversation.pending = None

    def shutdown(self):
        """The page closes (another sidebar page was chosen): conversations stay in STORE; a change
        waiting for confirmation waits until the page is shown again."""
        self.alive = False
        PAGES.discard(self)
        if self.settings_dialog is not None:
            self.settings_dialog.destroy()
            self.settings_dialog = None
