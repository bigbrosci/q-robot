"""Welcome page, community details, tutorials and credits."""
from pathlib import Path

import p4vasp
from p4vasp import community_data as data
from p4vasp import suggestions
from p4vasp.gtk4 import Adw, GLib, Gtk
from p4vasp.i18n import punct, tr
from p4vasp.qrobot_version import VERSION
from p4vasp.welcome_art import draw_welcome

PREVIEWS = {
    'model': (tr('Modeling'), tr('Build surfaces, supercells and adsorption models.')),
    'input': (tr('Inputs Prep.'), tr('Prepare calculation folders from your structures.')),
    'run': (tr('Run'), tr('Choose an optimization method and run local calculations.')),
    'analysis': (tr('Analysis'), tr('Explore relaxation results, NEB paths and electronic properties.')),
    'ai': (tr('AI assistant'), tr('Discuss structures and calculations with an AI assistant.')),
}


def license_message(code):
    return {
        'configuration': tr('Check the pilot verification file and local permissions.'),
        'dependency': tr('Install cryptography in the viewer environment.'),
        'device': tr('This code belongs to another installation.'),
        'shorter': tr('This code expires earlier than your current license.'),
        'clock': tr('Check the computer date and time.'),
        'expired': tr('Your annual license has expired. Register for another year to continue.'),
    }.get(code, tr('Invalid activation code.'))


def renewal_dialog(window):
    from p4vasp.pilot import LicenseError
    enabled = window.pilot is not None
    heading = tr('Renew Professional')
    body = tr('Enter a renewal code to extend your license.') if window.grant else license_message('expired')
    note = tr('License activation is coming soon. Contact Support for updates.')
    if enabled:
        try:
            registration = window.pilot.registration_id()
            note = tr('Send this registration ID to the issuer. Paste your annual activation code below.')
        except LicenseError as error:
            enabled = False
            note = license_message(str(error))
    dialog = Adw.AlertDialog(heading=heading, body=body + '\n\n' + note)
    box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8)
    if enabled:
        line = Gtk.Box(spacing=4)
        dialog.registration = Gtk.Entry(text=registration, editable=False, hexpand=True)
        line.append(dialog.registration)
        copy = Gtk.Button(icon_name='edit-copy-symbolic', tooltip_text=tr('Copy registration ID'))
        copy.connect('clicked', lambda button: button.get_clipboard().set(registration))
        line.append(copy)
        box.append(line)
    dialog.key = Gtk.PasswordEntry(placeholder_text=tr('Activation code'), sensitive=enabled)
    box.append(dialog.key)
    dialog.set_extra_child(box)
    dialog.add_response('cancel', tr('Cancel'))
    dialog.add_response('support', tr('Support'))
    dialog.add_response('activate', tr('Activate'))
    dialog.set_response_enabled('activate', False)
    dialog.key.connect('changed', lambda field: dialog.set_response_enabled(
        'activate', enabled and bool(field.get_text().strip())))
    dialog.set_response_appearance('activate' if enabled else 'support', Adw.ResponseAppearance.SUGGESTED)
    dialog.set_close_response('cancel')

    def respond(_, response):
        code = dialog.key.get_text().strip()
        dialog.key.set_text('')
        if response == 'support':
            window.select_section('support')
        elif response == 'activate' and enabled and code:
            try:
                grant = window.pilot.activate(code)
            except LicenseError as error:
                window.toast(license_message(str(error)))
            else:
                window.enable_professional(grant, None)
    dialog.connect('response', respond)
    return dialog


HINT = tr('Drag files or folders here, press Ctrl+O, or run qr POSCAR')


def daily_quote():
    """(text, source) of today's quote, as on the 1.x startup screen."""
    from p4vasp.daily_quotes import load_quotes, load_schedule, quote_for_day
    quote = quote_for_day(load_quotes(), schedule=load_schedule())
    return quote.get('text', ''), '—— '+quote.get('source', '') if quote.get('source') else ''


class WelcomeView(Gtk.DrawingArea):
    """Logo, daily quote and opening instructions."""

    def __init__(self):
        super().__init__(hexpand=True)
        self.professional = False
        self.quote = daily_quote()
        data.load_chinese_font()
        self.logo_box = None
        self.set_draw_func(self._draw)
        self.welcome_mark_box = None
        self.set_has_tooltip(True)
        self.connect('query-tooltip', self._tooltip)

    def page(self, open_button):
        content = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, valign=Gtk.Align.CENTER,
                          margin_top=16, margin_bottom=16)
        content.append(self)
        open_button.set_halign(Gtk.Align.CENTER)
        open_button.set_size_request(150, 42)
        open_button.set_margin_top(20)
        open_button.add_css_class('suggested-action')
        content.append(open_button)
        hint = Gtk.Label(label=HINT, wrap=True, justify=Gtk.Justification.CENTER,
                         margin_top=12, margin_start=16, margin_end=16)
        hint.add_css_class('dim-label')
        content.append(hint)
        return Gtk.ScrolledWindow(child=content, hscrollbar_policy=Gtk.PolicyType.NEVER)

    def do_get_request_mode(self):
        return Gtk.SizeRequestMode.HEIGHT_FOR_WIDTH

    def do_measure(self, orientation, for_size):
        if orientation == Gtk.Orientation.HORIZONTAL:
            return 0, 0, -1, -1
        height = self._render(None, for_size if for_size > 0 else 640)
        return height, height, -1, -1

    def _draw(self, area, cr, width, height):
        self.logo_box = self._render(cr, width)

    def _render(self, cr, width):
        edition = 'Q-Robot Professional' if self.professional else tr('Community Edition')
        return draw_welcome(self, cr, *self.quote, width=width,
                            subtitle_text=edition + ' · v' + VERSION,
                            quote_mark=suggestions.marked('english_quotes'))

    def mark_tooltip(self, x, y):
        """Text for the ⓘ after the daily quote (who suggested English quotes), or None."""
        box = self.welcome_mark_box
        if not box or not (box[0] <= x <= box[0]+box[2] and box[1] <= y <= box[1]+box[3]):
            return None
        return suggestions.tooltip('english_quotes', tr)

    def _tooltip(self, widget, x, y, keyboard, tooltip):
        text = None if keyboard else self.mark_tooltip(x, y)
        if text:
            tooltip.set_text(text)
        return bool(text)


class ActivationPage(Gtk.ScrolledWindow):
    """Offline registration instructions, also available without a configured issuer."""

    def __init__(self, window):
        super().__init__(hscrollbar_policy=Gtk.PolicyType.NEVER, vexpand=True, hexpand=True)
        self.window = window
        self.connect('map', self.refresh)
        self.connect('unmap', lambda *_: self.code.set_text(''))

    def refresh(self, *_):
        from p4vasp import pilot

        content = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=10,
                          margin_top=20, margin_bottom=20, margin_start=18, margin_end=18)
        self.set_child(Adw.Clamp(child=content, maximum_size=700, tightening_threshold=540))
        self.get_vadjustment().set_value(0)
        title = Gtk.Label(label=tr('Activate Q-Robot Professional'), xalign=0, wrap=True)
        title.add_css_class('title-1')
        content.append(title)
        content.append(Gtk.Label(label=tr('One year of offline access for up to three installations.'),
                                 wrap=True, xalign=0))

        def step(number, heading, detail=None):
            card = Gtk.Box(orientation=Gtk.Orientation.VERTICAL)
            card.add_css_class('card')
            box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=7,
                          margin_start=18, margin_end=18, margin_top=12, margin_bottom=12)
            header = Gtk.Label(label=f'{number}   {heading}', xalign=0, wrap=True)
            header.add_css_class('heading')
            box.append(header)
            if detail:
                box.append(Gtk.Label(label=detail, xalign=0, wrap=True))
            card.append(box)
            content.append(card)
            return box

        first = step(1, tr('Purchase or renew your license'))
        self.support = Gtk.Button(label=tr('Support'), halign=Gtk.Align.START)
        self.support.connect('clicked', lambda *_: self.window.select_section('support'))
        first.append(self.support)

        second = step(2, tr('Copy your registration ID'))
        try:
            registration = (self.window.pilot.registration_id() if self.window.pilot
                            else pilot.registration_id(pilot.client_home()))
        except pilot.LicenseError as error:
            registration = ''
            second.append(Gtk.Label(label=license_message(str(error)), xalign=0, wrap=True))
        line = Gtk.Box(spacing=8)
        self.registration = Gtk.Entry(text=registration, editable=False, hexpand=True)
        self.copy_id = Gtk.Button(label=tr('Copy ID'), sensitive=bool(registration),
                                  tooltip_text=tr('Copy registration ID'))

        def copy_id(button):
            button.get_clipboard().set(registration)
            self.window.toast(tr('Copied'))

        self.copy_id.connect('clicked', copy_id)
        line.append(self.registration)
        line.append(self.copy_id)
        second.append(line)

        step(3, tr('Send your ID to the issuer'),
             tr('Send the registration ID privately to the person who issued your license.'))
        step(4, tr('Wait for your activation code'),
             tr('The issuer will send a separate code for each installation.'))
        fifth = step(5, tr('Activate on this computer'),
                     tr('Paste the full code beginning with QR1- below. Q-Robot verifies it offline.'))
        line = Gtk.Box(spacing=8)
        self.code = Gtk.PasswordEntry(placeholder_text=tr('Activation code'), hexpand=True)
        self.paste = Gtk.Button(label=tr('Paste'), tooltip_text=tr('Paste activation code'))
        self.submit = Gtk.Button(label=tr('Activate'), sensitive=False)
        self.submit.add_css_class('suggested-action')
        self.error = Gtk.Label(xalign=0, wrap=True, visible=False)
        self.error.add_css_class('error')

        def changed(entry):
            self.error.set_visible(False)
            self.submit.set_sensitive(bool(entry.get_text().strip()))

        self.code.connect('changed', changed)
        self.code.connect('activate', lambda *_: self.apply_code())
        self.paste.connect('clicked', self.paste_code)
        self.submit.connect('clicked', lambda *_: self.apply_code())
        line.append(self.code)
        line.append(self.paste)
        line.append(self.submit)
        fifth.append(line)
        fifth.append(self.error)

    def paste_code(self, button):
        entry = self.code

        def received(clipboard, result):
            try:
                text = (clipboard.read_text_finish(result) or '').strip()
            except GLib.Error:
                text = ''
            if entry is not self.code or not entry.get_mapped():
                return
            if text:
                entry.set_text(text)
                entry.grab_focus()
            else:
                self.error.set_text(tr('Copy an activation code first.'))
                self.error.set_visible(True)

        button.get_clipboard().read_text_async(None, received)

    def apply_code(self):
        from p4vasp.pilot import LicenseError
        if not self.submit.get_sensitive():
            return
        if not self.window.pilot or not self.window.pilot.public.is_file():
            self.error.set_text(tr('Activation is not configured. Ask Support for the activation-enabled version.'))
            self.error.set_visible(True)
            self.code.grab_focus()
            return
        code = self.code.get_text().strip()
        self.code.set_text('')
        try:
            grant = self.window.pilot.activate(code)
        except LicenseError as error:
            self.error.set_text(license_message(str(error)))
            self.error.set_visible(True)
            self.code.grab_focus()
            return
        self.window.enable_professional(grant, None)
        self.window.toast(tr('Q-Robot Professional is active.'))


class SupportPage(Gtk.ScrolledWindow):
    """The contact images are decoded only when Support is opened."""

    def __init__(self, window):
        super().__init__(hscrollbar_policy=Gtk.PolicyType.NEVER)
        self.window = window
        self.codes = []
        self.connect('map', self.populate)

    def populate(self, *_):
        if self.get_child() is not None:
            return
        from gi.repository import GdkPixbuf
        from p4vasp.gtk4 import Gdk
        root = Path(p4vasp.p4vasp_home)/'data'/'support'
        box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=18, margin_top=24, margin_bottom=24,
                      margin_start=16, margin_end=16, valign=Gtk.Align.CENTER)
        title = Gtk.Label(label=tr('Support'))
        title.add_css_class('title-1')
        box.append(title)
        grid = Gtk.Grid(column_homogeneous=True, column_spacing=16, row_spacing=16)
        box.append(grid)
        for index, (name, detail, number, filename, crop) in enumerate(data.CONTACTS):
            card = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=6)
            card.add_css_class('card')
            heading = Gtk.Label(label=name, margin_top=12)
            heading.add_css_class('heading')
            card.append(heading)
            try:
                original = GdkPixbuf.Pixbuf.new_from_file(str(root/filename))
                code = original.new_subpixbuf(*crop) if crop else original
                texture = Gdk.Texture.new_for_pixbuf(code)
                image = Gtk.Picture(paintable=texture, width_request=166, height_request=166)
                zoom = Gtk.Button(child=image, tooltip_text=name, halign=Gtk.Align.CENTER)
                zoom.add_css_class('flat')
                zoom.connect('clicked', lambda _, t=texture, n=name: self.enlarge(t, n))
                self.codes.append(zoom)
                card.append(zoom)
            except GLib.Error:
                pass  # Keep contact text available if an asset is missing.
            footer = Gtk.Box(spacing=4, halign=Gtk.Align.CENTER, margin_bottom=10)
            footer.append(Gtk.Label(label=number or detail, selectable=True))
            if number:
                footer.append(copy_button(number))
            card.append(footer)
            grid.attach(card, index % 2, index // 2, 1, 1)
        self.set_child(Adw.Clamp(child=box, maximum_size=640))

    def enlarge(self, texture, name):
        dialog = Adw.Dialog(title=name, content_width=460, content_height=510)
        picture = Gtk.Picture(paintable=texture, margin_start=16, margin_end=16, margin_bottom=16)
        view = Adw.ToolbarView(content=picture)
        view.add_top_bar(Adw.HeaderBar())
        dialog.set_child(view)
        dialog.present(self.window)


def copy_button(number):
    button = Gtk.Button(icon_name='edit-copy-symbolic', valign=Gtk.Align.CENTER,
                        tooltip_text=tr('Copy group number ')+number)
    button.connect('clicked', lambda b: b.get_clipboard().set(number))
    return button


def community_dialog():
    """Text contacts with copy buttons for group numbers."""
    data.load_chinese_font()
    dialog = Adw.Dialog(title=tr('Help and community'), content_width=480)
    contacts = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE, margin_top=16, margin_bottom=16,
                           margin_start=16, margin_end=16)
    contacts.add_css_class('boxed-list')
    dialog.cards = []
    for name, detail, number, _, _ in data.CONTACTS:
        row = Adw.ActionRow(title=name, subtitle=detail + (' · ' + number if number else ''))
        row.copy_button = None
        if number:
            button = copy_button(number)
            row.add_suffix(button)
            row.copy_button = button
        contacts.append(row)
        dialog.cards.append(row)
    view = Adw.ToolbarView()
    view.add_top_bar(Adw.HeaderBar())
    view.set_content(Gtk.ScrolledWindow(child=contacts, propagate_natural_height=True))
    dialog.set_child(view)
    return dialog


def acknowledgments():
    """Rows of data/acknowledgments.json (1.x About › Acknowledgment), oldest first, as text lines."""
    import json
    rows = json.loads((Path(p4vasp.p4vasp_home)/'data/acknowledgments.json').read_text(encoding='utf-8'))
    lines = []
    for row in sorted(rows, key=lambda r: (not r.get('date'), r.get('date', ''))):   # undated last
        parts = [part for part in ((tr('Donation ')+row['donate']) if row.get('donate') else '',
                                   (tr('Suggestion: ')+row['suggestion']) if row.get('suggestion') else '') if part]
        qq = tr(' (QQ %s)') % row['qq'] if row.get('qq') else ''
        line = punct('%s%s — %s') % (row.get('who', ''), qq, punct('; ').join(parts))
        lines.append(punct('%s, %s') % (line, row['date']) if row.get('date') else line)
    return lines


def about_dialog():
    """关于: version, authors and credits (p4vasp.about, as 1.x), GPL, and the 1.x Acknowledgment table."""
    from p4vasp import about
    from p4vasp.branding import APP_ID, NAME, WEBSITE
    dialog = Adw.AboutDialog(application_name=NAME, version=VERSION,
                             comments=tr('Crystal and molecular visualization'), website=WEBSITE,
                             issue_url=WEBSITE + '/issues',
                             developer_name='Bigbrosci', developers=['Bigbrosci', 'Whitehare2023'],
                             copyright=GLib.markup_escape_text('%s\n%s' % (about.ORIGINAL_NOTICE, about.NEW_NOTICE)),  # shown as markup
                             license_type=Gtk.License.GPL_2_0, application_icon=APP_ID,
                             debug_info=tr('Q-Robot home: %s\nSource: %s') % (p4vasp.p4vasp_home, WEBSITE))
    dialog.add_credit_section(tr('Original project'), ['Orest Dubay'])
    dialog.add_credit_section(tr('Python 3 port'), ['Bigbrosci', 'Whitehare2023'])
    try:
        dialog.acknowledgments = acknowledgments()
    except Exception:
        dialog.acknowledgments = []
    if dialog.acknowledgments:
        dialog.add_acknowledgement_section(tr('Thanks to everyone who donated or made suggestions'), dialog.acknowledgments)
    return dialog
