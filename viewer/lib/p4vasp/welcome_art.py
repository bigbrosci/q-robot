"""Welcome screen drawing (1.x GTK3 startup view and V2 GTK4 welcome page): p4vasp-py3 logo, the daily quote
and, under it, the community QR codes (QQ群, 公众号, 大师兄科研群; user request 2026-12-13).

Logo and text are drawn with Cairo and Pango, so they stay sharp at any HiDPI scale; the QR
codes are the user's images from figures/, scaled for the device pixels.
"""
import math

import cairo
from gi.repository import Pango, PangoCairo

ACCENT = (.16, .45, .78)       # "py3" badge and cell frame
INK = (.16, .18, .22)
MUTED = (.42, .45, .50)
COPPER = (.80, .50, .25)
BLUE = (.30, .55, .85)


def _sphere(cr, x, y, r, color):
    red, green, blue = color
    gradient = cairo.RadialGradient(x-r*.3, y-r*.3, r*.05, x, y, r)
    gradient.add_color_stop_rgb(0, min(1, red*.6+.4), min(1, green*.6+.4), min(1, blue*.6+.4))
    gradient.add_color_stop_rgb(.65, red, green, blue)
    gradient.add_color_stop_rgb(1, red*.45, green*.45, blue*.45)
    cr.set_source(gradient)
    cr.arc(x, y, r, 0, 2*math.pi)
    cr.fill()


def draw_crystal(cr, cx, cy, size):
    """Body-centred cubic cell in an oblique projection, back atoms first."""
    s, d = size*.62, size*.30  # front edge, depth offset
    corner = lambda i, j, k: (cx-s/2+i*s+k*d-d/2, cy+s/2-j*s-k*d+d/2)
    edges = [((0, 0, 0), (1, 0, 0)), ((0, 1, 0), (1, 1, 0)), ((0, 0, 1), (1, 0, 1)), ((0, 1, 1), (1, 1, 1)),
             ((0, 0, 0), (0, 1, 0)), ((1, 0, 0), (1, 1, 0)), ((0, 0, 1), (0, 1, 1)), ((1, 0, 1), (1, 1, 1)),
             ((0, 0, 0), (0, 0, 1)), ((1, 0, 0), (1, 0, 1)), ((0, 1, 0), (0, 1, 1)), ((1, 1, 0), (1, 1, 1))]
    cr.set_source_rgb(*ACCENT)
    cr.set_line_width(max(1., size*.018))
    for a, b in edges:
        cr.move_to(*corner(*a)); cr.line_to(*corner(*b))
    cr.stroke()
    radius = size*.085
    for k in (1, 0):  # back face, then centre atom, then front face
        for i in (0, 1):
            for j in (0, 1):
                _sphere(cr, *corner(i, j, k), radius, COPPER)
        if k == 1:
            _sphere(cr, *corner(.5, .5, .5), radius*1.25, BLUE)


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


def _qr_source(qr, size):
    """The QR pixbuf at size device pixels, cached; smooth filter so the modules stay scannable."""
    from gi.repository import GdkPixbuf  # version already chosen by the GTK3 or GTK4 package
    cache = qr.setdefault('scaled', {})
    if size not in cache:
        cache.clear()
        cache[size] = qr['pixbuf'].scale_simple(size, size, GdkPixbuf.InterpType.HYPER)
    return cache[size]


def draw_welcome(widget, cr, quote_body='', quote_source='',
                 hint='Open a structure: File › Open, drag files here, or run p4v POSCAR', qr_codes=(),
                 badge_text='py3', subtitle_text='VASP visualization and analysis · Python 3', quote_mark=False):
    """Draw logo, subtitle, daily quote, QR codes and hint centred in the widget; returns the logo box.

    qr_codes: dicts with 'pixbuf' (square QR image) and 'label'.  Their on-screen boxes are kept
    in widget.welcome_qr_boxes as (x, y, width, height, index) for click handling.
    quote_mark: draw a ⓘ after the quote's source (developed from a user's suggestion); its box is
    widget.welcome_mark_box (x, y, width, height) or None, for the tooltip.
    """
    width, height = widget.get_allocated_width(), widget.get_allocated_height()
    scale = max(.55, min(1.25, min(width/640., height/480.)))
    text_width = max(160., min(560.*scale, width-48.))

    title = _layout(widget, 'p4vasp', 46*scale, bold=True, center=False)
    badge = _layout(widget, badge_text, 20*scale, bold=True, center=False)
    from p4vasp.i18n import tr  # drawn with Pango, so not covered by the widget hooks
    subtitle = _layout(widget, tr(subtitle_text), 13*scale, width=text_width)
    quote = _layout(widget, quote_body, 16*scale, italic=True, width=text_width) if quote_body else None
    source = _layout(widget, quote_source, 13*scale, width=text_width) if quote_source else None
    tip = _layout(widget, tr(hint), 12*scale, width=text_width)
    qr_size = round(min(110*scale, (text_width-2*24*scale)/3)) if qr_codes else 0
    qr_labels = [_layout(widget, qr['label'], 12*scale, width=qr_size+24*scale) for qr in qr_codes]
    qr_label_height = max([_size(label)[1] for label in qr_labels] or [0])

    crystal = 96*scale
    tw, th = _size(title); bw, bh = _size(badge)
    pad_x, pad_y = 9*scale, 3*scale
    mark_width = crystal + 18*scale + tw + 10*scale + bw + 2*pad_x
    mark_height = max(crystal, th)
    blocks = [mark_height, 10*scale, _size(subtitle)[1]]
    if quote: blocks += [34*scale, _size(quote)[1]]
    if source: blocks += [8*scale, _size(source)[1]]
    if qr_codes: blocks += [24*scale, qr_size+6*scale+qr_label_height]
    blocks += [30*scale, _size(tip)[1]]
    top = max(12., (height-sum(blocks))/2)

    # Logo: crystal + wordmark + badge on one line.
    left = (width-mark_width)/2
    draw_crystal(cr, left+crystal/2, top+mark_height/2, crystal)
    x = left+crystal+18*scale
    cr.set_source_rgb(*INK)
    cr.move_to(x, top+(mark_height-th)/2)
    PangoCairo.show_layout(cr, title)
    bx, by = x+tw+10*scale, top+(mark_height-th)/2+th*.62-bh/2-pad_y
    w_badge, h_badge, r = bw+2*pad_x, bh+2*pad_y, (bh+2*pad_y)/2
    cr.new_sub_path()
    cr.arc(bx+w_badge-r, by+r, r, -math.pi/2, math.pi/2)
    cr.arc(bx+r, by+r, r, math.pi/2, 3*math.pi/2)
    cr.close_path()
    cr.set_source_rgb(*ACCENT); cr.fill()
    cr.set_source_rgb(1, 1, 1)
    cr.move_to(bx+pad_x, by+pad_y)
    PangoCairo.show_layout(cr, badge)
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
    widget.welcome_qr_boxes = []
    if qr_codes:
        y += 24*scale
        gap = 24*scale
        x = (width-(len(qr_codes)*qr_size+(len(qr_codes)-1)*gap))/2
        factor = max(1, widget.get_scale_factor())
        from gi.repository import Gdk  # Gdk 3.0 in 1.x, 4.0 in V2
        for index, (qr, label) in enumerate(zip(qr_codes, qr_labels)):
            cr.save()
            cr.set_source_rgb(1, 1, 1)  # quiet zone stays white in dark mode too
            cr.rectangle(x-4*scale, y-4*scale, qr_size+8*scale, qr_size+8*scale); cr.fill()
            cr.translate(x, y); cr.scale(1/factor, 1/factor)
            Gdk.cairo_set_source_pixbuf(cr, _qr_source(qr, qr_size*factor), 0, 0)
            cr.paint()
            cr.restore()
            cr.set_source_rgb(*MUTED)
            cr.move_to(x-12*scale, y+qr_size+6*scale)
            PangoCairo.show_layout(cr, label)
            widget.welcome_qr_boxes.append((x, y, qr_size, qr_size, index))
            x += qr_size+gap
        y += qr_size+6*scale+qr_label_height
    y += 30*scale
    cr.set_source_rgb(*MUTED)
    cr.move_to((width-text_width)/2, y)
    PangoCairo.show_layout(cr, tip)
    return logo
