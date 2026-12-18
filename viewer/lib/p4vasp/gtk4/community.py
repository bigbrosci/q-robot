"""V2 welcome page and community dialogs (QR codes, tutorial links).

Data and images are shared with 1.x through p4vasp.community_data; the welcome
picture is the 1.x drawing (p4vasp.welcome_art).
"""
from pathlib import Path

import p4vasp
from p4vasp import community_data as data
from p4vasp import suggestions
from p4vasp.gtk4 import Adw, Gdk, GLib, Gtk
from p4vasp.i18n import punct, tr
from p4vasp.welcome_art import draw_welcome
from gi.repository import GdkPixbuf  # noqa: E402  (2.0, required by community_data)

HINT = tr('Open a structure: click Open at the top left, drag files or folders into the window, or run p4v POSCAR')


def daily_quote():
    """(text, source) of today's quote, as on the 1.x startup screen."""
    from p4vasp.daily_quotes import load_quotes, load_schedule, quote_for_day
    quote = quote_for_day(load_quotes(), schedule=load_schedule())
    return quote.get('text', ''), '—— '+quote.get('source', '') if quote.get('source') else ''


class WelcomeView(Gtk.DrawingArea):
    """Logo, daily quote, the three QR codes (click to enlarge) and the open hint."""

    def __init__(self, open_contact):
        super().__init__(hexpand=True, vexpand=True)
        self.quote = daily_quote()
        self.qr_codes = data.welcome_qr_codes()
        self.welcome_qr_boxes = []
        self.open_contact = open_contact
        self.set_draw_func(self._draw)
        click = Gtk.GestureClick(button=1)
        click.connect('released', self._click)
        self.add_controller(click)
        self.welcome_mark_box = None
        self.set_has_tooltip(True)
        self.connect('query-tooltip', self._tooltip)

    def get_allocated_width(self):
        return self.get_width()

    def get_allocated_height(self):
        return self.get_height()

    def _draw(self, area, cr, width, height):
        draw_welcome(self, cr, self.quote[0], self.quote[1], hint=HINT, qr_codes=self.qr_codes,
                     badge_text='2', subtitle_text=tr('VASP visualization and analysis'),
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

    def contact_at(self, x, y):
        for left, top, w, h, index in self.welcome_qr_boxes:
            if left <= x <= left+w and top <= y <= top+h:
                return self.qr_codes[index]['title']
        return None

    def _click(self, gesture, n, x, y):
        title = self.contact_at(x, y)
        if title:
            self.open_contact(title)


def _texture(pixbuf):
    return Gdk.Texture.new_for_pixbuf(pixbuf)


def _image(filename, crop):
    original = GdkPixbuf.Pixbuf.new_from_file(str(Path(p4vasp.p4vasp_home)/'figures'/filename))
    return data.qr_image(original, crop)


def _copy(widget, text):
    widget.get_clipboard().set(text)


def _card(name, detail, filename, crop, size):
    """Picture + caption (+ copy button for a QQ group)."""
    box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=8, halign=Gtk.Align.CENTER)
    picture = Gtk.Picture.new_for_paintable(_texture(_image(filename, crop)))
    picture.set_size_request(size, size)
    picture.set_can_shrink(True)
    picture.add_css_class('card')
    box.append(picture)
    label = Gtk.Label(label=detail, wrap=True, justify=Gtk.Justification.CENTER, max_width_chars=24)
    box.append(label)
    box.copy_button = None
    number = data.QQ_NUMBERS.get(filename)
    if number:
        button = Gtk.Button(label=tr('Copy group number ')+number, halign=Gtk.Align.CENTER)
        button.add_css_class('pill')
        button.connect('clicked', lambda b: _copy(b, number))
        box.append(button)
        box.copy_button = button
    box.title = name
    return box


def contact_dialog(title):
    """One QR code, large (welcome-page click)."""
    data.load_chinese_font()
    for name, detail, filename, crop in data.CONTACTS:
        if name == title:
            dialog = Adw.Dialog(title=name, content_width=420)
            view = Adw.ToolbarView()
            view.add_top_bar(Adw.HeaderBar())
            card = _card(name, detail, filename, crop, 340)
            card.set_margin_top(12)
            card.set_margin_bottom(24)
            card.set_margin_start(24)
            card.set_margin_end(24)
            view.set_content(card)
            dialog.set_child(view)
            dialog.card = card
            return dialog
    raise KeyError(title)


def community_dialog():
    """帮助与社区: every contact in CONTACTS, with group numbers to copy."""
    data.load_chinese_font()
    dialog = Adw.Dialog(title=tr('Help and community'), content_width=860, content_height=620)
    flow = Gtk.FlowBox(selection_mode=Gtk.SelectionMode.NONE, max_children_per_line=5,
                       min_children_per_line=2, row_spacing=18, column_spacing=18, homogeneous=True)
    for margin in ('top', 'bottom', 'start', 'end'):
        getattr(flow, 'set_margin_'+margin)(18)
    dialog.cards = []
    for name, detail, filename, crop in data.CONTACTS:
        card = _card(name, detail, filename, crop, 180)
        flow.append(card)
        dialog.cards.append(card)
    scroller = Gtk.ScrolledWindow(hscrollbar_policy=Gtk.PolicyType.NEVER, vexpand=True)
    scroller.set_child(flow)
    view = Adw.ToolbarView()
    view.add_top_bar(Adw.HeaderBar())
    view.set_content(scroller)
    dialog.set_child(view)
    return dialog


def tutorial_dialog():
    """使用教程: links to the author's website (.com, and .cn for China)."""
    dialog = Adw.AlertDialog(heading=tr('p4vasp tutorials'),
                             body=tr("Tutorials and release notes are on the author's website; click the link to open it in your default browser."))
    box = Gtk.Box(orientation=Gtk.Orientation.VERTICAL, spacing=4)
    dialog.links = []
    for url, text in data.WEBSITES:
        link = Gtk.LinkButton.new_with_label(url, text)
        box.append(link)
        dialog.links.append(link)
    dialog.set_extra_child(box)
    dialog.add_response('close', tr('Close'))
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
    from p4vasp.version import VERSION as version
    dialog = Adw.AboutDialog(application_name='p4vasp', version=version+tr(' (V2 development version)'),
                             comments=tr('VASP visualization and analysis'), website=about.HOMEPAGE,
                             issue_url='https://github.com/p4vasp/p4vasp/issues',
                             developer_name='Bigbrosci', developers=['Bigbrosci', 'Whitehare2023'],
                             copyright=GLib.markup_escape_text('%s\n%s' % (about.ORIGINAL_NOTICE, about.NEW_NOTICE)),  # shown as markup
                             license_type=Gtk.License.GPL_2_0, application_icon='applications-science',
                             debug_info=tr('p4vasp home: %s\nSource: %s') % (p4vasp.p4vasp_home, about.SOURCE))
    dialog.add_credit_section(tr('Original project (http://www.p4vasp.at)'), ['Orest Dubay'])
    dialog.add_credit_section(tr('Python 3 port'), ['Bigbrosci', 'Whitehare2023'])
    try:
        dialog.acknowledgments = acknowledgments()
    except Exception:
        dialog.acknowledgments = []
    if dialog.acknowledgments:
        dialog.add_acknowledgement_section(tr('Thanks to everyone who donated or made suggestions'), dialog.acknowledgments)
    return dialog
