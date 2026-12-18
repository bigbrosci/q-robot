"""Draw the Q-Robot welcome logo, quote and opening instructions."""
import math
from functools import lru_cache
from p4vasp.branding import APP_ID, ICON_DIR

import cairo
from gi.repository import Pango, PangoCairo

ACCENT = (.16, .45, .78)       # Cell frame and information mark
INK = (.16, .18, .22)
MUTED = (.42, .45, .50)


@lru_cache(maxsize=1)
def _robot():
    return cairo.ImageSurface.create_from_png(str(ICON_DIR / (APP_ID + '.png')))


def draw_robot(cr, left, top, size):
    icon = _robot()
    cr.save()
    cr.translate(left, top)
    cr.scale(size / icon.get_width(), size / icon.get_height())
    cr.set_source_surface(icon, 0, 0)
    cr.get_source().set_filter(cairo.FILTER_BEST)
    cr.paint()
    cr.restore()


def _layout(widget, text, size, *, bold=False, italic=False, width=None, center=True):
    layout = widget.create_pango_layout(text)
    from p4vasp.windows_text import ui_family
    font = Pango.FontDescription(ui_family('Sans'))
    font.set_absolute_size(size*Pango.SCALE)
    if bold: font.set_weight(Pango.Weight.BOLD)
    if italic: font.set_style(Pango.Style.ITALIC)
    layout.set_font_description(font)
    if width is not None:
        layout.set_width(int(width*Pango.SCALE))
        layout.set_wrap(Pango.WrapMode.WORD_CHAR)
    if center: layout.set_alignment(Pango.Alignment.CENTER)
    return layout


def _size(layout):
    w, h = layout.get_pixel_size()
    return w, h


def draw_welcome(widget, cr, quote_body='', quote_source='',
                 hint='Open a structure: File › Open, drag files here, or run qr POSCAR',
                 subtitle_text='Crystal and molecular visualization', quote_mark=False):
    """Draw logo, subtitle, daily quote and hint centred in the widget; returns the logo box.

    quote_mark: draw a ⓘ after the quote's source (developed from a user's suggestion); its box is
    widget.welcome_mark_box (x, y, width, height) or None, for the tooltip.
    """
    width, height = widget.get_allocated_width(), widget.get_allocated_height()
    scale = max(.55, min(1.25, min(width/640., height/480.)))
    text_width = max(160., min(560.*scale, width-48.))

    from p4vasp.branding import NAME
    title = _layout(widget, NAME, 46*scale, bold=True, center=False)
    from p4vasp.i18n import tr  # drawn with Pango, so not covered by the widget hooks
    subtitle = _layout(widget, tr(subtitle_text), 13*scale, width=text_width)
    quote = _layout(widget, quote_body, 16*scale, italic=True, width=text_width) if quote_body else None
    source = _layout(widget, quote_source, 13*scale, width=text_width) if quote_source else None
    tip = _layout(widget, tr(hint), 12*scale, width=text_width)
    icon_size = 96*scale
    tw, th = _size(title)
    mark_width = icon_size + 18*scale + tw
    mark_height = max(icon_size, th)
    blocks = [mark_height, 10*scale, _size(subtitle)[1]]
    if quote: blocks += [34*scale, _size(quote)[1]]
    if source: blocks += [8*scale, _size(source)[1]]
    blocks += [30*scale, _size(tip)[1]]
    top = max(12., (height-sum(blocks))/2)

    # Logo: robot + wordmark on one line.
    left = (width-mark_width)/2
    draw_robot(cr, left, top+(mark_height-icon_size)/2, icon_size)
    x = left+icon_size+18*scale
    cr.set_source_rgb(*INK)
    cr.move_to(x, top+(mark_height-th)/2)
    PangoCairo.show_layout(cr, title)
    logo = (left, top, mark_width, mark_height)

    y = top+mark_height+10*scale
    widget.welcome_mark_box = None
    last = source or quote
    for layout, color, gap in ((subtitle, MUTED, 0), (quote, INK, 34*scale), (source, MUTED, 8*scale)):
        if layout is None: continue
        y += gap
        cr.set_source_rgb(*color)
        cr.move_to((width-text_width)/2, y)
        PangoCairo.show_layout(cr, layout)
        if quote_mark and layout is last:
            # Small circled i, superscript-like, right after the last line of the source.
            it = layout.get_iter()
            while it.next_line(): pass
            line = it.get_line_extents()[1]   # last line, layout coordinates (Pango units)
            r = 7*scale
            cx = (width-text_width)/2+(line.x+line.width)/Pango.SCALE+r+3*scale
            cy = y+line.y/Pango.SCALE+r*.75   # raised like a superscript
            cr.save()
            cr.new_path()
            cr.set_source_rgb(*ACCENT); cr.set_line_width(max(1., 1.3*scale))
            cr.arc(cx, cy, r, 0, 2*math.pi); cr.stroke()
            mark = _layout(widget, 'i', 11*scale, bold=True, center=False)
            mw, mh = _size(mark)
            cr.move_to(cx-mw/2, cy-mh/2); PangoCairo.show_layout(cr, mark)
            cr.restore()
            widget.welcome_mark_box = (cx-r-3, cy-r-3, 2*r+6, 2*r+6)
        y += _size(layout)[1]
    y += 30*scale
    cr.set_source_rgb(*MUTED)
    cr.move_to((width-text_width)/2, y)
    PangoCairo.show_layout(cr, tip)
    return logo
