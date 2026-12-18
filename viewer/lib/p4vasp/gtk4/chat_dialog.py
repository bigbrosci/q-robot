"""V2 复制给 AI 的结构摘要 (1.x Edit › AI chat, ChatContextApplet).

The text is the 1.x format (p4vasp.chat_context.format_context, English, for
pasting into any chat): composition and cell by default, optionally the full
POSCAR and the INCAR. Nothing is uploaded; phase 4 puts this into the AI panel.
"""
from p4vasp.gtk4 import Adw, Gtk
from p4vasp.i18n import tr


def frame_source(view):
    """1.x-style description of the frame the tab shows."""
    key, step = view.frame
    if key == 'initial':
        return 'Initial structure'
    if key == 'final':
        return 'Final structure'
    return 'Trajectory frame %d (1-based)' % (step+1)


def incar_text(document):
    """INCAR of the calculation (vasprun.xml parameters or the INCAR file), or None."""
    system = document.get('system')
    if system is None:
        return None
    try:
        incar = system.INCAR
    except Exception:
        return None
    text = str(incar).strip() if incar is not None else ''
    return text or None


class ChatContextDialog(Adw.Dialog):
    def __init__(self, window):
        super().__init__(title=tr('Structure summary to copy to an AI'), content_width=680, content_height=620)
        self.window = window
        self.structure, self.source, self.incar = None, 'No structure loaded', None
        self.text = ''
        note = Gtk.Label(xalign=0, wrap=True,
                         label=tr('Copies a summary of the structure shown in the current tab; paste it into ChatGPT, Claude or another chat and add your question. By default only composition and cell, no atom coordinates; a full POSCAR uses more tokens. Q-Robot uploads nothing.'))
        note.add_css_class('dim-label')
        group = Adw.PreferencesGroup()
        self.full = Adw.SwitchRow(title=tr('Include full POSCAR'), subtitle=tr('All atom coordinates (without the periodic copies drawn for display)'))
        self.with_incar = Adw.SwitchRow(title=tr('Include INCAR'), subtitle=tr('Calculation parameters (vasprun.xml or the INCAR file)'))
        for row in (self.full, self.with_incar):
            row.connect('notify::active', lambda *_: self.refresh())
            group.add(row)
        self.preview = Gtk.TextView(editable=False, monospace=True, wrap_mode=Gtk.WrapMode.WORD_CHAR,
                                    top_margin=8, bottom_margin=8, left_margin=8, right_margin=8)
        scroll = Gtk.ScrolledWindow(child=self.preview, vexpand=True)
        scroll.add_css_class('card')
        self.status = Gtk.Label(xalign=0, wrap=True, hexpand=True)
        self.status.add_css_class('dim-label')
        refresh = Gtk.Button(icon_name='view-refresh-symbolic', tooltip_text=tr('Read the current tab and frame again'))
        refresh.connect('clicked', lambda *_: self.capture())
        self.copy_button = Gtk.Button(label=tr('Copy'))
        self.copy_button.add_css_class('suggested-action')
        self.copy_button.connect('clicked', lambda *_: self.copy())
        bottom = Gtk.Box(spacing=8)
        bottom.append(self.status)
        bottom.append(refresh)
        bottom.append(self.copy_button)
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=10, margin_start=16, margin_end=16,
                      margin_top=6, margin_bottom=14)
        for child in (note, group, scroll, bottom):
            box.append(child)
        self.toasts = Adw.ToastOverlay(child=box)
        view = Adw.ToolbarView(content=self.toasts)
        view.add_top_bar(Adw.HeaderBar())
        self.set_child(view)
        self.capture()

    def capture(self):
        """Snapshot the current tab's shown frame (and its INCAR when asked)."""
        from p4vasp.Structure import Structure
        view = self.window.current_view()
        self.document = getattr(view, 'document', None)
        try:
            structure = self.window.frame_structure(view) if view is not None else None
            self.structure = Structure(structure) if structure is not None else None
            self.source = ('%s of %s' % (frame_source(view), self.document['title'])) if view is not None else 'No structure loaded'
        except Exception as error:
            self.structure, self.source = None, 'Cannot read the current tab: %s' % error
        self.incar = None
        self.incar_read = False
        has_system = self.document is not None and self.document.get('system') is not None
        self.with_incar.set_sensitive(has_system)
        if not has_system:
            self.with_incar.set_active(False)
        self.full.set_sensitive(self.structure is not None)
        self.refresh()

    def refresh(self):
        from p4vasp.chat_context import format_context
        incar = None
        if self.with_incar.get_active():
            if not self.incar_read:  # read only when asked, once per capture
                self.incar, self.incar_read = incar_text(self.document), True
            incar = self.incar
        try:
            self.text = format_context(self.structure, self.source,
                                       self.full.get_active() and self.structure is not None, incar)
        except Exception as error:
            self.text = ''
            self.preview.get_buffer().set_text('')
            self.copy_button.set_sensitive(False)
            self.status.set_text(tr('Cannot make the summary: %s') % error)
            return False
        self.preview.get_buffer().set_text(self.text)
        self.copy_button.set_sensitive(True)
        missing = tr('; no INCAR found for this calculation') if self.with_incar.get_active() and incar is None else ''
        self.status.set_text(tr('%d characters (the token count depends on the model)%s.') % (len(self.text), missing))
        return True

    def copy(self):
        if not self.text:
            return False
        self.get_clipboard().set(self.text)
        self.toasts.add_toast(Adw.Toast(title=tr('Copied. Paste it into the chat and write your question.'), timeout=3))
        return True
