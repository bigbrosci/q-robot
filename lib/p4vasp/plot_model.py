"""Line plots for V2 analysis pages: data model, Cairo drawing and file export, without GTK.

Decision of 2026-12-13 (user: 按建议): V2 draws its own plots with Cairo (no
piddle / graph.py, no matplotlib). A Plot holds named series; draw() renders it
into any Cairo context for a view range (xmin, xmax, ymin, ymax), so the GTK
widget, PNG, SVG and PDF export share one drawing. Text uses PangoCairo when
it is available (Chinese labels), else Cairo's own text.
"""
import csv
import io
import math

PALETTE = ((0.13, 0.40, 0.80), (0.90, 0.45, 0.10), (0.15, 0.60, 0.30), (0.80, 0.15, 0.20),
           (0.50, 0.30, 0.70), (0.45, 0.35, 0.25), (0.85, 0.35, 0.65), (0.40, 0.40, 0.40))
MARGIN = dict(left=100, right=28, top=50, bottom=72)
FONT = 'Sans'
# Font sizes in points (user 2026-12-13: large axis labels and tick numbers).
SIZES = dict(tick=13, label=15, title=15, note=12, legend=13)


class Series:
    def __init__(self, name, x, y, color=None, points=True, line=True):
        if len(x) != len(y):
            raise ValueError('x and y differ in length')
        self.name, self.x, self.y = name, [float(v) for v in x], [float(v) for v in y]
        self.color, self.points, self.line = color, points, line


class Plot:
    def __init__(self, title='', xlabel='', ylabel='', series=(), note=''):
        self.title, self.xlabel, self.ylabel, self.note = title, xlabel, ylabel, note
        self.series = list(series)

    def color(self, index):
        series = self.series[index]
        return series.color if series.color is not None else PALETTE[index % len(PALETTE)]

    def extent(self):
        """(xmin, xmax, ymin, ymax) of all finite data, padded; a sensible box when empty or flat."""
        xs = [v for s in self.series for v in s.x if math.isfinite(v)]
        ys = [v for s in self.series for v in s.y if math.isfinite(v)]
        return padded(xs, 0.02) + padded(ys, 0.06)

    def csv(self):
        """All series as columns: x and y of each series (series may differ in x)."""
        stream = io.StringIO()
        writer = csv.writer(stream, lineterminator='\n')
        header = []
        for s in self.series:
            header += ['%s: %s' % (s.name, self.xlabel or 'x'), '%s: %s' % (s.name, self.ylabel or 'y')]
        writer.writerow(header)
        for row in range(max((len(s.x) for s in self.series), default=0)):
            values = []
            for s in self.series:
                values += [repr(s.x[row]), repr(s.y[row])] if row < len(s.x) else ['', '']
            writer.writerow(values)
        return stream.getvalue()


def padded(values, fraction):
    if not values:
        return (0., 1.)
    low, high = min(values), max(values)
    if high - low < 1e-12*max(1., abs(high)):
        width = max(abs(high)*0.05, 1e-3) if high else 1.
        return (low-width, high+width)
    margin = (high-low)*fraction
    return (low-margin, high+margin)


def ticks(low, high, count=6):
    """Nice tick values covering [low, high]."""
    if not (math.isfinite(low) and math.isfinite(high)) or high <= low:
        return []
    raw = (high-low)/max(count, 1)
    power = 10**math.floor(math.log10(raw))
    step = next(m*power for m in (1, 2, 2.5, 5, 10) if m*power >= raw)
    first = math.ceil(low/step - 1e-9)
    values = []
    k = first
    while k*step <= high + step*1e-9 and len(values) < 50:
        values.append(k*step)
        k += 1
    return values


def tick_label(value, step):
    """Enough decimals for the tick step (2.5 → one decimal, 0.02 → two)."""
    if abs(value) < step*1e-6:
        value = 0.
    digits = max(0, -math.floor(math.log10(step)+1e-9))
    if round(step*10**digits, 6) % 1:
        digits += 1
    return '%.*f' % (min(digits, 10), value)


class Frame:
    """Mapping between data and device coordinates for one drawing."""

    def __init__(self, width, height, view):
        self.width, self.height = width, height
        self.xmin, self.xmax, self.ymin, self.ymax = view
        self.left, self.top = MARGIN['left'], MARGIN['top']
        self.right = max(self.left+10, width-MARGIN['right'])
        self.bottom = max(self.top+10, height-MARGIN['bottom'])

    def to_device(self, x, y):
        return (self.left + (x-self.xmin)/(self.xmax-self.xmin)*(self.right-self.left),
                self.bottom - (y-self.ymin)/(self.ymax-self.ymin)*(self.bottom-self.top))

    def to_data(self, px, py):
        return (self.xmin + (px-self.left)/(self.right-self.left)*(self.xmax-self.xmin),
                self.ymin + (self.bottom-py)/(self.bottom-self.top)*(self.ymax-self.ymin))

    def inside(self, px, py):
        return self.left <= px <= self.right and self.top <= py <= self.bottom


def text(ctx, value, x, y, align=0., valign=0., bold=False, rotate=False, size=SIZES['tick']):
    """Draw text with its anchor (align, valign in 0..1) at x, y."""
    ctx.save()
    try:
        import gi
        gi.require_version('Pango', '1.0')
        gi.require_version('PangoCairo', '1.0')
        from gi.repository import Pango, PangoCairo
        layout = PangoCairo.create_layout(ctx)
        description = Pango.FontDescription.from_string('%s%s %g' % (FONT, ' Bold' if bold else '', size))
        layout.set_font_description(description)
        layout.set_text(value, -1)
        width, height = layout.get_pixel_size()
        ctx.translate(x, y)
        if rotate:
            ctx.rotate(-math.pi/2)
        ctx.move_to(-width*align, -height*valign)
        PangoCairo.show_layout(ctx, layout)
    except (ImportError, ValueError):
        ctx.set_font_size(size*4/3)
        extents = ctx.text_extents(value)
        ctx.translate(x, y)
        if rotate:
            ctx.rotate(-math.pi/2)
        ctx.move_to(-extents.width*align, extents.height*(1-valign))
        ctx.show_text(value)
    ctx.restore()


def draw(ctx, width, height, plot, view=None):
    """Render plot into ctx (device units = pixels / points); returns the Frame used."""
    view = view or plot.extent()
    frame = Frame(width, height, view)
    ctx.set_source_rgb(1, 1, 1)
    ctx.paint()
    ctx.set_line_width(1)
    xticks, yticks = ticks(frame.xmin, frame.xmax, 7), ticks(frame.ymin, frame.ymax, 6)
    # grid
    ctx.set_source_rgb(0.92, 0.92, 0.92)
    for x in xticks:
        px, _ = frame.to_device(x, frame.ymin)
        ctx.move_to(px, frame.top)
        ctx.line_to(px, frame.bottom)
    for y in yticks:
        _, py = frame.to_device(frame.xmin, y)
        ctx.move_to(frame.left, py)
        ctx.line_to(frame.right, py)
    ctx.stroke()
    # series, clipped to the plot area
    ctx.save()
    ctx.rectangle(frame.left, frame.top, frame.right-frame.left, frame.bottom-frame.top)
    ctx.clip()
    for index, series in enumerate(plot.series):
        ctx.set_source_rgb(*plot.color(index))
        points = [frame.to_device(x, y) for x, y in zip(series.x, series.y) if math.isfinite(x) and math.isfinite(y)]
        if series.line and len(points) > 1:
            ctx.set_line_width(1.6)
            ctx.move_to(*points[0])
            for point in points[1:]:
                ctx.line_to(*point)
            ctx.stroke()
        if series.points and len(points) <= 2000:
            for px, py in points:
                ctx.arc(px, py, 2.6, 0, 2*math.pi)
                ctx.fill()
    ctx.restore()
    # axes, ticks and labels
    ctx.set_source_rgb(0.2, 0.2, 0.2)
    ctx.set_line_width(1)
    ctx.rectangle(frame.left, frame.top, frame.right-frame.left, frame.bottom-frame.top)
    ctx.stroke()
    xstep = xticks[1]-xticks[0] if len(xticks) > 1 else 1.
    ystep = yticks[1]-yticks[0] if len(yticks) > 1 else 1.
    for x in xticks:
        px, _ = frame.to_device(x, frame.ymin)
        ctx.move_to(px, frame.bottom)
        ctx.line_to(px, frame.bottom+6)
        ctx.stroke()
        text(ctx, tick_label(x, xstep), px, frame.bottom+8, .5, 0.)
    for y in yticks:
        _, py = frame.to_device(frame.xmin, y)
        ctx.move_to(frame.left-6, py)
        ctx.line_to(frame.left, py)
        ctx.stroke()
        text(ctx, tick_label(y, ystep), frame.left-9, py, 1., .5)
    if plot.xlabel:
        text(ctx, plot.xlabel, (frame.left+frame.right)/2, height-8, .5, 1., size=SIZES['label'])
    if plot.ylabel:
        text(ctx, plot.ylabel, 8, (frame.top+frame.bottom)/2, .5, 0., rotate=True, size=SIZES['label'])
    if plot.title:
        text(ctx, plot.title, (frame.left+frame.right)/2, 10, .5, 0., bold=True, size=SIZES['title'])
    if plot.note:
        text(ctx, plot.note, frame.right, frame.top-6, 1., 1., size=SIZES['note'])
    legend(ctx, frame, plot)
    return frame


def legend(ctx, frame, plot):
    named = [(i, s.name) for i, s in enumerate(plot.series) if s.name]
    if len(named) < 2:
        return
    x, y = frame.right-10, frame.top+10
    for row, (index, name) in enumerate(named):
        py = y + row*24
        ctx.set_source_rgb(*plot.color(index))
        ctx.rectangle(x-160, py+9, 18, 4)
        ctx.fill()
        ctx.set_source_rgb(0.15, 0.15, 0.15)
        text(ctx, name, x-136, py, 0., 0., size=SIZES['legend'])


def nearest(plot, frame, px, py, radius=12):
    """(series index, point index, distance) of the data point closest to a device position, or None."""
    best = None
    for index, series in enumerate(plot.series):
        for k, (x, y) in enumerate(zip(series.x, series.y)):
            if not (math.isfinite(x) and math.isfinite(y)):
                continue
            dx, dy = frame.to_device(x, y)
            distance = math.hypot(dx-px, dy-py)
            if distance <= radius and (best is None or distance < best[2]):
                best = (index, k, distance)
    return best


def zoom(view, center, factor, axes='xy'):
    """View scaled by factor (< 1 zooms in) about center (data coordinates)."""
    xmin, xmax, ymin, ymax = view
    cx, cy = center
    if 'x' in axes:
        xmin, xmax = cx+(xmin-cx)*factor, cx+(xmax-cx)*factor
    if 'y' in axes:
        ymin, ymax = cy+(ymin-cy)*factor, cy+(ymax-cy)*factor
    return (xmin, xmax, ymin, ymax)


def export(plot, path, view=None, width=960, height=600):
    """Write PNG (2x pixels), SVG or PDF by the file extension; returns the format."""
    import cairo
    path = str(path)
    kind = path.rsplit('.', 1)[-1].lower() if '.' in path else ''
    if kind == 'png':
        surface = cairo.ImageSurface(cairo.FORMAT_ARGB32, width*2, height*2)
        ctx = cairo.Context(surface)
        ctx.scale(2, 2)
        draw(ctx, width, height, plot, view)
        surface.write_to_png(path)
    elif kind in ('svg', 'pdf'):
        surface = (cairo.SVGSurface if kind == 'svg' else cairo.PDFSurface)(path, width, height)
        draw(cairo.Context(surface), width, height, plot, view)
        surface.finish()
    elif kind == 'csv':
        with open(path, 'w', encoding='utf-8', newline='') as stream:
            stream.write(plot.csv())
    else:
        raise ValueError('文件名要以 .png、.svg、.pdf 或 .csv 结尾')
    return kind
