"""Simple line plots saved as PNG with pycairo only (no GTK, no matplotlib).

Used by ``p4v analyze plot`` (DOS, band structure, convergence, local potential).  A figure
is a list of panels stacked vertically; each panel has series of (x, y) lines, optional
horizontal / vertical marker lines with labels, x tick labels (k-point names) and axis
labels.  The file is created with exclusive mode, so an existing file is never replaced.
"""
import math

COLORS = ((0.12, 0.40, 0.75), (0.85, 0.33, 0.10), (0.20, 0.60, 0.25), (0.60, 0.25, 0.65),
          (0.80, 0.60, 0.05), (0.10, 0.60, 0.65), (0.55, 0.35, 0.20), (0.35, 0.35, 0.35))


def nice_ticks(low, high, count=6):
    if not (math.isfinite(low) and math.isfinite(high)) or high <= low:
        return [low]
    raw = (high-low)/max(count-1, 1)
    power = 10**math.floor(math.log10(raw))
    step = next(m*power for m in (1, 2, 2.5, 5, 10) if m*power >= raw)
    first = math.ceil(low/step-1e-9)*step
    ticks, value = [], first
    while value <= high+step*1e-9:
        ticks.append(0.0 if abs(value) < step*1e-9 else value)
        value += step
    return ticks


def _range(values, pad=0.05):
    values = [v for v in values if v is not None and math.isfinite(v)]
    if not values:
        return 0.0, 1.0
    low, high = min(values), max(values)
    if high == low:
        span = abs(low)*.1 or 1.0
        return low-span, high+span
    span = high-low
    return low-span*pad, high+span*pad


def _label(value):
    text = ('%.6g' % value)
    return '0' if text in ('-0', '0') else text


def render(path, panels, size=(1000, 700), title=None):
    """Draw the panels and write a new PNG (never overwrites); returns the absolute path."""
    import cairo
    width, height = size
    surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, width, height)
    cr = cairo.Context(surface)
    cr.set_source_rgb(1, 1, 1)
    cr.paint()
    cr.select_font_face('Sans', cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
    top = 0
    if title:
        cr.set_font_size(18)
        cr.set_source_rgb(0, 0, 0)
        extent = cr.text_extents(title)
        cr.move_to((width-extent.width)/2, 28)
        cr.show_text(title)
        top = 40
    gap = 10
    each = (height-top-gap*(len(panels)-1))/len(panels)
    for index, panel in enumerate(panels):
        _panel(cr, panel, 0, top+index*(each+gap), width, each)
    surface.flush()
    from pathlib import Path
    target = Path(path)
    with open(target, 'xb') as stream:  # 'x': fails if the file exists
        surface.write_to_png(stream)
    return target.resolve()


def _panel(cr, panel, x0, y0, width, height):
    left, right, top, bottom = 90, 30 + (150 if panel.get('legend_outside') else 0), 15, 55
    pw, ph = width-left-right, height-top-bottom
    series = panel.get('series', [])
    xs = [v for s in series for v in s['x']]
    ys = [v for s in series for v in s['y']]
    xlim = panel.get('xlim') or _range(xs, 0)
    ylim = panel.get('ylim') or _range(ys + [y for y, _ in panel.get('hlines', [])])
    if xlim[1] <= xlim[0]:
        xlim = (xlim[0]-1, xlim[0]+1)
    if ylim[1] <= ylim[0]:
        ylim = (ylim[0]-1, ylim[0]+1)

    def X(v):
        return x0+left+(v-xlim[0])/(xlim[1]-xlim[0])*pw

    def Y(v):
        return y0+top+ph-(v-ylim[0])/(ylim[1]-ylim[0])*ph
    cr.set_font_size(13)
    # grid and ticks
    cr.set_line_width(1)
    yticks = [t for t in nice_ticks(*ylim) if ylim[0] <= t <= ylim[1]]
    for t in yticks:
        cr.set_source_rgb(.9, .9, .9)
        cr.move_to(X(xlim[0]), Y(t)); cr.line_to(X(xlim[1]), Y(t)); cr.stroke()
        cr.set_source_rgb(0, 0, 0)
        text = _label(t)
        extent = cr.text_extents(text)
        cr.move_to(x0+left-8-extent.width, Y(t)+extent.height/2)
        cr.show_text(text)
    xticks = panel.get('xticks')
    if xticks is None:
        xticks = [(t, _label(t)) for t in nice_ticks(*xlim) if xlim[0] <= t <= xlim[1]
                  and (not panel.get('integer_x') or t == int(t))]
    for t, text in xticks:
        cr.set_source_rgb(.9, .9, .9) if not panel.get('xticks') else cr.set_source_rgb(.55, .55, .55)
        cr.move_to(X(t), Y(ylim[0])); cr.line_to(X(t), Y(ylim[1])); cr.stroke()
        cr.set_source_rgb(0, 0, 0)
        extent = cr.text_extents(text)
        cr.move_to(X(t)-extent.width/2, Y(ylim[0])+18)
        cr.show_text(text)
    # marker lines
    cr.set_dash([6, 4])
    for y, text in panel.get('hlines', []):
        if ylim[0] <= y <= ylim[1]:
            cr.set_source_rgb(.4, .4, .4)
            cr.move_to(X(xlim[0]), Y(y)); cr.line_to(X(xlim[1]), Y(y)); cr.stroke()
            if text:
                cr.move_to(X(xlim[1])-cr.text_extents(text).width-4, Y(y)-4); cr.show_text(text)
    for x, text in panel.get('vlines', []):
        if xlim[0] <= x <= xlim[1]:
            cr.set_source_rgb(.4, .4, .4)
            cr.move_to(X(x), Y(ylim[0])); cr.line_to(X(x), Y(ylim[1])); cr.stroke()
            if text:
                cr.move_to(X(x)+4, Y(ylim[1])+14); cr.show_text(text)
    cr.set_dash([])
    # series, clipped to the plot area
    cr.save()
    cr.rectangle(X(xlim[0]), Y(ylim[1]), pw, ph)
    cr.clip()
    for number, s in enumerate(series):
        color = s.get('color') or COLORS[number % len(COLORS)]
        cr.set_source_rgb(*color)
        cr.set_line_width(s.get('width', 1.6))
        cr.set_dash([5, 3] if s.get('dashed') else [])
        started = False
        for x, y in zip(s['x'], s['y']):
            if x is None or y is None or not (math.isfinite(x) and math.isfinite(y)):
                started = False
                continue
            (cr.line_to if started else cr.move_to)(X(x), Y(y))
            started = True
        cr.stroke()
        if s.get('markers'):
            for x, y in zip(s['x'], s['y']):
                if x is not None and y is not None:
                    cr.arc(X(x), Y(y), 3, 0, 2*math.pi); cr.fill()
    cr.restore()
    cr.set_dash([])
    # frame and axis labels
    cr.set_source_rgb(0, 0, 0)
    cr.set_line_width(1.2)
    cr.rectangle(X(xlim[0]), Y(ylim[1]), pw, ph)
    cr.stroke()
    cr.set_font_size(14)
    if panel.get('xlabel'):
        extent = cr.text_extents(panel['xlabel'])
        cr.move_to(x0+left+(pw-extent.width)/2, y0+top+ph+42)
        cr.show_text(panel['xlabel'])
    if panel.get('ylabel'):
        extent = cr.text_extents(panel['ylabel'])
        cr.save()
        cr.move_to(x0+22, y0+top+(ph+extent.width)/2)
        cr.rotate(-math.pi/2)
        cr.show_text(panel['ylabel'])
        cr.restore()
    labelled = [(n, s) for n, s in enumerate(series) if s.get('label')]
    if labelled:
        cr.set_font_size(12)
        lx = X(xlim[1])+12 if panel.get('legend_outside') else X(xlim[1])-150
        ly = Y(ylim[1])+16
        for n, s in labelled[:12]:
            cr.set_source_rgb(*(s.get('color') or COLORS[n % len(COLORS)]))
            cr.set_line_width(2.5)
            cr.move_to(lx, ly-4); cr.line_to(lx+22, ly-4); cr.stroke()
            cr.set_source_rgb(0, 0, 0)
            cr.move_to(lx+28, ly); cr.show_text(s['label'])
            ly += 17
