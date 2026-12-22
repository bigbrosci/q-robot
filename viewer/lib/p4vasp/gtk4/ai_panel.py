"""AI 助手 (stage 4): chat with Claude (cloud) or an Ollama model (local) about the current calculation.

The assistant itself is p4vasp.ai (no GTK): tools read the calculation's files, run p4v
functions and open Ctrl+K functions (gtk4/ai_window.py); tools that change files run only
after the user confirms them on the card (the command is shown; Run / Ignore).

- Conversations per calculation folder (the folder of the current tab, or of the
  calculation an analysis tab belongs to); switching tabs switches folder. A folder can
  hold several (p4vasp.ai.chats, shared with 1.x): the Conversation list switches, + starts
  one and keeps the earlier ones, the bin deletes one.
- Files a tool wrote are listed under the answer (Reply.written).
- ask() blocks, so it runs in a worker thread; the reply comes back with
  GLib.idle_add. confirm(tool, arguments) is called in that worker: it shows a
  "pending change" card in the panel and waits until the user confirms or ignores
  it (a new conversation or closing the window counts as ignore).
- Off by default (p4vasp.ai.settings, ~/.p4vasp/ai_settings.json); the switch here
  and Settings › AI assistant both change it. A changed provider or model starts a
  new conversation for the next question.
- The cloud provider needs the optional anthropic package; without it the panel says
  how to install it. The key is never shown: `ant auth login`, ANTHROPIC_API_KEY or
  ~/.p4vasp/anthropic_api_key.
"""
from dataclasses import asdict
import os
import threading

from p4vasp.gtk4 import GLib, Gtk
from p4vasp.gtk4.model_panel import caption
from p4vasp.i18n import tr
from p4vasp.ai.chats import Conversation, FolderChats  # noqa: F401 (shared with 1.x)

PROVIDER_NAMES = (('anthropic', tr('Cloud: Claude')), ('openai', tr('Cloud: DeepSeek / Qwen (OpenAI-compatible)')),
                  ('ollama', tr('Local: Ollama')))
TOOL_NOTES = {'list_calculation_files': tr('Listed the calculation files'), 'read_vasp_file': tr('Read the file %s'),
              'set_incar_tag': tr('Proposed INCAR change %s')}


def anthropic_missing():
    """True when the cloud provider's package is not installed (find_spec only, no import)."""
    from p4vasp.ai import sdk
    return sdk.missing()


def missing_note():
    """How to install the package (bash install/install-ai.sh), translated."""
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
    """'Cloud: Claude · claude-opus-5-5' for the status line."""
    name = dict(PROVIDER_NAMES)[settings.provider]
    return '%s · %s' % (name, settings.model)


CSS = """
.p4v-chat-user { background-color: alpha(@accent_bg_color, 0.16); border-radius: 10px; }
.p4v-chat-ai { background-color: alpha(currentColor, 0.07); border-radius: 10px; }
"""
_css = []


def chat_css():
    """Bubble colours (translucent: light and dark themes); installed once."""
    if not _css:
        from p4vasp.gtk4 import Gdk
        provider = Gtk.CssProvider()
        provider.load_from_string(CSS) if hasattr(provider, 'load_from_string') else provider.load_from_data(CSS.encode(), -1)
        display = Gdk.Display.get_default()
        if display is not None:
            Gtk.StyleContext.add_provider_for_display(display, provider, Gtk.STYLE_PROVIDER_PRIORITY_APPLICATION)
        _css.append(provider)


class Bubble(Gtk.Box):
    """One line of the conversation: the user's on the right (accent tint), the AI's on the left (grey),
    tool lines and notes dim; get_text() gives the text."""

    def __init__(self, kind, text):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=2, margin_start=10, margin_end=10)
        self.kind = kind
        self.label = Gtk.Label(label=text, xalign=0, wrap=True, selectable=True)
        self.label.set_wrap_mode(2)  # word or char
        if kind in ('user', 'assistant'):
            chat_css()
            who = Gtk.Label(label=tr('You') if kind == 'user' else tr('AI'), xalign=0, margin_top=6)
            who.add_css_class('caption-heading')
            self.append(who)
            self.add_css_class('p4v-chat-user' if kind == 'user' else 'p4v-chat-ai')
            self.set_halign(Gtk.Align.END if kind == 'user' else Gtk.Align.START)
            for widget in (who, self.label):
                widget.set_margin_start(10)
                widget.set_margin_end(10)
            self.label.set_margin_bottom(8)
            if kind == 'user':
                self.set_margin_start(40)
            else:
                self.set_margin_end(20)
        elif kind in ('tool', 'note'):
            self.label.add_css_class('dim-label')
            self.label.add_css_class('caption')
        elif kind == 'error':
            self.label.add_css_class('error')
        self.append(self.label)

    def get_text(self):
        return self.label.get_text()


class AiPanel(Gtk.Box):
    provider_factory = None  # tests: callable(settings) -> provider (no network)

    def __init__(self, window):
        super().__init__(orientation=Gtk.Orientation.VERTICAL, spacing=8, margin_top=12, margin_bottom=10,
                         margin_start=12, margin_end=12)
        self.window = window
        from p4vasp.gtk4.ai_window import CommandWindow
        self.commands = CommandWindow(window)   # Ctrl+K functions and window state as AI tools
        self.conversations = {}   # calculation folder -> FolderChats
        self.chats = None
        self.syncing = False
        self.conversation = None
        title = Gtk.Label(label=tr('AI assistant'), xalign=0)
        title.add_css_class('title-3')
        self.append(title)

        controls = Gtk.Box(spacing=10, margin_start=12, margin_end=6, margin_top=8, margin_bottom=8)
        self.enabled_row = Gtk.Switch(valign=Gtk.Align.CENTER, tooltip_text=tr('Use the AI assistant'))
        self.enabled_row.connect('notify::active', lambda *_: self._setting(enabled=self.enabled_row.get_active()))
        controls.append(Gtk.Label(label=tr('Use the AI assistant'), mnemonic_widget=self.enabled_row))
        controls.append(self.enabled_row)
        self.provider_row = Gtk.DropDown(model=Gtk.StringList.new([n for _, n in PROVIDER_NAMES]),
                                         tooltip_text=tr('Model'))
        controls.append(Gtk.Label(label=tr('Model'), hexpand=True, xalign=1, mnemonic_widget=self.provider_row))
        controls.append(self.provider_row)
        self.provider_row.connect('notify::selected', lambda *_: self._setting(provider=PROVIDER_NAMES[self.provider_row.get_selected()][0]))
        settings_button = Gtk.Button(icon_name='emblem-system-symbolic', valign=Gtk.Align.CENTER,
                                     tooltip_text=tr('Model, effort, local server address (Settings › AI assistant)'))
        settings_button.add_css_class('flat')
        settings_button.connect('clicked', lambda *_: window.show_settings('ai'))
        controls.append(settings_button)
        card = Gtk.Box()
        card.add_css_class('card')
        card.append(controls)
        self.append(card)
        self.state = caption('')
        self.state.set_selectable(True)
        self.append(self.state)

        chats = Gtk.Box(spacing=6)
        chats.append(Gtk.Label(label=tr('Conversation')))
        self.chooser = Gtk.DropDown(hexpand=True, tooltip_text=tr('Earlier conversations of this calculation folder stay here while Q-Robot runs'))
        self.chooser.connect('notify::selected', lambda *_: self.choose(self.chooser.get_selected()))
        self.new_button = Gtk.Button(icon_name='list-add-symbolic', tooltip_text=tr('New conversation; earlier ones stay in the list'))
        self.new_button.connect('clicked', lambda *_: self.new_conversation())
        self.delete_button = Gtk.Button(icon_name='user-trash-symbolic', tooltip_text=tr('Delete this conversation'))
        self.delete_button.connect('clicked', lambda *_: self.delete_conversation())
        self.summary_button = Gtk.Button(icon_name='structure-copy-symbolic', action_name='win.ai-summary',
                                         tooltip_text=tr('Copy structure summary for AI…'))
        self.copy_button = Gtk.Button(icon_name='edit-copy-symbolic', tooltip_text=tr('Copy the whole conversation'))
        self.copy_button.connect('clicked', lambda *_: self.copy_all())
        self.save_button = Gtk.Button(icon_name='document-save-symbolic',
                                      tooltip_text=tr('Save the whole conversation as a file in the p4vasp_ai folder'))
        self.save_button.connect('clicked', lambda *_: self.save_conversation())
        for widget in (self.chooser, self.new_button, self.delete_button,
                       self.summary_button, self.copy_button, self.save_button):
            chats.append(widget)
        self.append(chats)

        self.transcript = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, margin_top=4, margin_bottom=4)
        self.scroller = Gtk.ScrolledWindow(vexpand=True, hscrollbar_policy=Gtk.PolicyType.NEVER, child=self.transcript)
        self.scroller.add_css_class('card')
        self.append(self.scroller)

        self.card = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6, visible=False)
        self.card.add_css_class('card')
        for side in ('top', 'bottom', 'start', 'end'):
            getattr(self.card, 'set_margin_'+side)(0)
        self.card_title = Gtk.Label(xalign=0, wrap=True, margin_top=8, margin_start=10, margin_end=10)
        self.card_title.add_css_class('heading')
        self.card_body = Gtk.Label(xalign=0, wrap=True, selectable=True, margin_start=10, margin_end=10)
        buttons = Gtk.Box(spacing=6, halign=Gtk.Align.END, margin_bottom=8, margin_end=10)
        self.ignore_button = Gtk.Button(label=tr('Ignore'))
        self.ignore_button.connect('clicked', lambda *_: self.answer(False))
        self.confirm_button = Gtk.Button(label=tr('Apply change'))
        self.confirm_button.add_css_class('suggested-action')
        self.confirm_button.connect('clicked', lambda *_: self.answer(True))
        buttons.append(self.ignore_button)
        buttons.append(self.confirm_button)
        # a long preview (generated INCAR) scrolls inside the card; the buttons stay visible
        self.card_scroller = Gtk.ScrolledWindow(hscrollbar_policy=Gtk.PolicyType.NEVER, propagate_natural_height=True,
                                                max_content_height=160, child=self.card_body)
        for widget in (self.card_title, self.card_scroller, buttons):
            self.card.append(widget)
        self.append(self.card)

        line = Gtk.Box(spacing=6)
        self.entry = Gtk.Entry(hexpand=True, placeholder_text=tr('Ask about this calculation (Enter sends)'))
        self.entry.connect('activate', lambda *_: self.send())
        self.entry.connect('changed', lambda *_: self.update_controls())
        self.send_button = Gtk.Button(icon_name='mail-send-symbolic', tooltip_text=tr('Send'))
        self.send_button.add_css_class('suggested-action')
        self.send_button.connect('clicked', lambda *_: self.send())
        self.spinner = Gtk.Spinner()
        line.append(self.entry)
        from p4vasp.gtk4.suggestion_marks import badge
        self.suggestion_mark = badge('windows_chinese')   # Chinese input on Windows (万里云-激发态, 2026-12-16)
        if self.suggestion_mark is not None:
            line.append(self.suggestion_mark)
        line.append(self.spinner)
        line.append(self.send_button)
        self.append(line)
        self.syncing = False
        self.connect('map', lambda *_: None if window.community else self.refresh())
        window.connect('close-request', lambda *_: self.shutdown() or False)

    # ---- settings -----------------------------------------------------------------------
    def _setting(self, **values):
        if self.syncing:
            return
        settings = load_settings()
        for key, value in values.items():
            setattr(settings, key, value)
        try:
            save_settings(settings)
        except (OSError, ValueError) as error:
            self.window.toast(tr('Not saved: %s') % error)
        self.refresh()

    # ---- the current conversation ------------------------------------------------------------
    def folder(self):
        document = self.window.analysis_document()
        if document is None or not (document.get('path') or document.get('folder')):
            return None
        folder = self.window._folder(document)
        return folder if folder and os.path.isdir(folder) else None

    def refresh(self):
        """Tab or settings changed: show the folder's conversation and the state line."""
        settings = load_settings()
        self.syncing = True
        self.enabled_row.set_active(settings.enabled)
        self.provider_row.set_selected([k for k, _ in PROVIDER_NAMES].index(settings.provider))
        self.syncing = False
        folder = self.folder()
        self.chats = self.conversations.setdefault(folder, FolderChats(folder)) if folder else None
        conversation = self.chats.current if self.chats else None
        if conversation is not self.conversation:
            self.conversation = conversation
            self.show_entries()
        self.fill_chooser()
        lines = []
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
            items = self.chats.items if self.chats else []
            self.chooser.set_model(Gtk.StringList.new([c.title(tr('(empty)'))+(' …' if c.busy else '') for c in items]))
            if self.conversation in items:
                self.chooser.set_selected(items.index(self.conversation))
        finally:
            self.syncing = was

    def choose(self, index):
        if self.syncing or not self.chats or not 0 <= index < len(self.chats.items):
            return
        if self.chats.items[index] is not self.conversation:
            self.chats.current = self.chats.items[index]
            # Not from inside the dropdown's own selection signal: refresh() replaces its model.
            GLib.idle_add(lambda: self.refresh() and False)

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
        while (child := self.transcript.get_first_child()) is not None:
            self.transcript.remove(child)
        for kind, text in (self.conversation.entries if self.conversation else []):
            self._bubble(kind, text)

    def _bubble(self, kind, text):
        bubble = Bubble(kind, text)
        self.transcript.append(bubble)
        GLib.idle_add(self._scroll_down)
        return bubble

    def copy_all(self):
        """The whole conversation to the clipboard (Markdown text)."""
        from p4vasp.ai.chats import transcript
        if self.conversation is None or not self.conversation.entries:
            return ''
        text = transcript(self.conversation, describe(load_settings()), tr)
        self.get_clipboard().set(text)
        self._toast(tr('The whole conversation was copied.'))
        return text

    def save_conversation(self):
        """Save the whole conversation as Markdown in <folder>/p4vasp_ai/chats/ (never overwrites)."""
        from p4vasp.ai.chats import save
        if self.conversation is None or not self.conversation.entries:
            return None
        try:
            path = save(self.conversation, describe(load_settings()), tr)
        except OSError as error:
            self._toast(tr('Not saved: %s') % error)
            return None
        self._toast(tr('Conversation saved as %s') % path)
        return path

    def _toast(self, text):
        self.last_message = text
        toast = getattr(self.window, 'toast', None)
        if toast is not None:
            toast(text)

    def _scroll_down(self):
        adjustment = self.scroller.get_vadjustment()
        adjustment.set_value(adjustment.get_upper())
        return GLib.SOURCE_REMOVE

    def add(self, conversation, kind, text):
        conversation.entries.append((kind, text))
        if conversation is self.conversation:
            self._bubble(kind, text)
            if kind == 'user':
                self.fill_chooser()

    # ---- asking ---------------------------------------------------------------------------
    def make_assistant(self, conversation, settings):
        from p4vasp.ai import Assistant
        provider = self.provider_factory(settings) if self.provider_factory else None
        confirm = lambda tool, arguments, c=conversation: self.confirm(c, tool, arguments)  # noqa: E731
        return Assistant(settings, conversation.folder, confirm, provider=provider, interface=self.commands)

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
                reply = assistant.ask(text)
                failure = None
            except Exception as error:  # a provider bug must not leave the panel busy
                reply, failure = None, error
            GLib.idle_add(self._answered, conversation, assistant, reply, failure)
        threading.Thread(target=work, daemon=True).start()
        return True

    def _answered(self, conversation, assistant, reply, failure):
        conversation.busy = False
        if conversation.assistant is not assistant:
            return GLib.SOURCE_REMOVE  # the conversation was deleted meanwhile (or the window closed)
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
        if conversation is self.conversation:
            self.fill_chooser()
            self.update_controls()
        return GLib.SOURCE_REMOVE

    @staticmethod
    def tool_note(name, arguments, is_error):
        arguments = arguments if isinstance(arguments, dict) else {}
        if name == 'read_vasp_file':
            text = TOOL_NOTES[name] % arguments.get('name', '?')
        elif name == 'open_interface_function':
            text = tr('Opened %s') % arguments.get('id', '?')
        elif name == 'set_incar_tag':
            text = TOOL_NOTES[name] % ('%s = %s' % (str(arguments.get('tag', '?')).upper(), arguments.get('value', '')))
        else:
            text = TOOL_NOTES[name] if name in TOOL_NOTES else tr('Used %s') % name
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
                if conversation is self.conversation:
                    self.show_pending()
                    self.update_controls()
            return GLib.SOURCE_REMOVE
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
            self.card_title.set_text(tr('Run a Q-Robot function'))
            self.card_body.set_text('\n'.join((pending['command'], tr(
                'New files go into the calculation folder; nothing is overwritten.'))))
            return
        self.confirm_button.set_label(tr('Apply change'))
        tag, value = str(arguments.get('tag', '')).strip().upper(), str(arguments.get('value', '')).strip()
        current = self.current_value(tag)
        if value:
            self.card_title.set_text(tr('Change INCAR: %s = %s') % (tag, value))
        else:
            self.card_title.set_text(tr('Remove %s from INCAR') % tag)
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
        for chats in self.conversations.values():
            for conversation in chats.items:
                self._release(conversation)
