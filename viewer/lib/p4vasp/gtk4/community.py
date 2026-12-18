"""Welcome page, community details, tutorials and credits."""
from pathlib import Path

import p4vasp
from p4vasp import community_data as data
from p4vasp import suggestions
from p4vasp.gtk4 import Adw, GLib, Gtk
from p4vasp.i18n import punct, tr
from p4vasp.welcome_art import draw_welcome


HINT = tr('Open a structure: click Open at the top left, drag files or folders into the window, or run qr POSCAR').replace(' qr POSCAR', '\nqr POSCAR')


def daily_quote():
    """(text, source) of today's quote, as on the 1.x startup screen."""
    from p4vasp.daily_quotes import load_quotes, load_schedule, quote_for_day
    quote = quote_for_day(load_quotes(), schedule=load_schedule())
    return quote.get('text', ''), '—— '+quote.get('source', '') if quote.get('source') else ''


class WelcomeView(Gtk.DrawingArea):
    """Logo, daily quote and opening instructions."""

    def __init__(self):
        super().__init__(hexpand=True, vexpand=True)
        self.quote = daily_quote()
        data.load_chinese_font()
        self.logo_box = None
        self.set_draw_func(self._draw)
        self.welcome_mark_box = None
        self.set_has_tooltip(True)
        self.connect('query-tooltip', self._tooltip)

    def get_allocated_width(self):
        return self.get_width()

    def get_allocated_height(self):
        return self.get_height()

    def _draw(self, area, cr, width, height):
        self.logo_box = draw_welcome(self, cr, *self.quote, hint=HINT,
                                     subtitle_text=tr('Crystal and molecular visualization'),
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


def community_dialog():
    """Text contacts with copy buttons for group numbers."""
    data.load_chinese_font()
    dialog = Adw.Dialog(title=tr('Help and community'), content_width=480)
    contacts = Gtk.ListBox(selection_mode=Gtk.SelectionMode.NONE, margin_top=16, margin_bottom=16,
                           margin_start=16, margin_end=16)
    contacts.add_css_class('boxed-list')
    dialog.cards = []
    for name, detail, number in data.CONTACTS:
        row = Adw.ActionRow(title=name, subtitle=detail + (' · ' + number if number else ''))
        row.copy_button = None
        if number:
            button = Gtk.Button(icon_name='edit-copy-symbolic', valign=Gtk.Align.CENTER,
                                tooltip_text=tr('Copy group number ')+number)
            button.connect('clicked', lambda b, value=number: b.get_clipboard().set(value))
            row.add_suffix(button)
            row.copy_button = button
        contacts.append(row)
        dialog.cards.append(row)
    view = Adw.ToolbarView()
    view.add_top_bar(Adw.HeaderBar())
    view.set_content(Gtk.ScrolledWindow(child=contacts, propagate_natural_height=True))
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
    from p4vasp.branding import APP_ID, NAME, WEBSITE
    dialog = Adw.AboutDialog(application_name=NAME,
                             comments=tr('Crystal and molecular visualization'), website=WEBSITE,
                             issue_url=WEBSITE + '/issues',
                             developer_name='Bigbrosci', developers=['Bigbrosci', 'Whitehare2023'],
                             copyright=GLib.markup_escape_text('%s\n%s' % (about.ORIGINAL_NOTICE, about.NEW_NOTICE)),  # shown as markup
                             license_type=Gtk.License.GPL_2_0, application_icon=APP_ID,
                             debug_info=tr('Q-Robot home: %s\nSource: %s') % (p4vasp.p4vasp_home, WEBSITE))
    dialog.add_credit_section(tr('Original project (http://www.p4vasp.at)'), ['Orest Dubay'])
    dialog.add_credit_section(tr('Python 3 port'), ['Bigbrosci', 'Whitehare2023'])
    try:
        dialog.acknowledgments = acknowledgments()
    except Exception:
        dialog.acknowledgments = []
    if dialog.acknowledgments:
        dialog.add_acknowledgement_section(tr('Thanks to everyone who donated or made suggestions'), dialog.acknowledgments)
    return dialog
