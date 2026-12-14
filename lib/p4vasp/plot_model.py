"""Line plots for V2 analysis pages: data model, Cairo drawing and file export, without GTK.

Decision of 2026-12-13 (user: 按建议): V2 draws its own plots with Cairo (no
piddle / graph.py, no matplotlib). A Plot holds named series; draw() renders it
into any Cairo context for a view range (xmin, xmax, ymin, ymax), so the GTK
widget, PNG, SVG and PDF export share one drawing. Text uses PangoCairo when
it is available (Chinese labels), else Cairo's own text.
A Plot can also carry an Image (STM): a periodic colour map on a skewed cell,
drawn under the series with equal axis scales and a colour bar.
"""
import csv
import io
import math
from p4vasp.i18n import tr

PALETTE = ((0.13, 0.40, 0.80), (0.90, 0.45, 0.10), (0.15, 0.60, 0.30), (0.80, 0.15, 0.20),
           (0.50, 0.30, 0.70), (0.45, 0.35, 0.25), (0.85, 0.35, 0.65), (0.40, 0.40, 0.40))
MARGIN = dict(left=100, right=28, top=58, bottom=72)  # top: title, then the note under it
FONT = 'Sans'
# Font sizes in points (user 2026-12-13: large axis labels and tick numbers).
SIZES = dict(tick=13, label=15, title=15, note=12, legend=13)
SIDE_FRACTION = 0.3  # width share of the side panel (DOS beside bands)
COLORBAR = 96  # room at the right for the colour bar of an image
# 1.x STM contrast functions (cp4vasp VisSlideDrawer clamps) of x = (value − lo)/(hi − lo)
CLAMPS = (('threshold', tr('Linear clipping')), ('cos', tr('Cosine')), ('atan', tr('Arcus tangens')), ('fermi', tr('Fermi')))


class Series:
    """One curve. weights: per-point values drawn as marker radius weight*size_scale (fat bands)."""

    def __init__(self, name, x, y, color=None, points=True, line=True, weights=None, size_scale=1.,
                 dash=False, legend=True, marker=None):
        if len(x) != len(y) or (weights is not None and len(weights) != len(x)):
            raise ValueError('x and y differ in length')
        self.name, self.x, self.y = name, [float(v) for v in x], [float(v) for v in y]
        self.color, self.points, self.line = color, points, line
        self.weights = None if weights is None else [float(v) for v in weights]
        self.size_scale, self.dash, self.legend = size_scale, dash, legend
        self.marker = marker  # radius (px) of outlined circles instead of small dots (atoms on an image)


def clamp(x, kind):
    """1.x contrast function of x = (value − lo)/(hi − lo), numpy array in, 0…1 out."""
    import numpy as np
    if kind == 'cos':
        return 0.5+0.5*np.sin(np.pi*(np.clip(x, 0., 1.)-0.5))
    if kind == 'atan':
        return 0.5+np.arctan(4*x-2)/np.pi
    if kind == 'fermi':
        with np.errstate(over='ignore'):
            return 1./(1.+np.exp(2.-4.*x))
    return np.clip(x, 0., 1.)


class Image:
    """Values on a periodic in-plane grid: values[i, j] at (i/N)·u + (j/M)·v (Å), repeated
    repeat = (n1, n2) times, shown in grey from lo (black) to hi (white) through the contrast
    function; inverse swaps lo and hi (1.x STM)."""

    def __init__(self, values, u, v, repeat=(1, 1), lo=None, hi=None, contrast='threshold', inverse=False,
                 label=''):
        import numpy as np
        self.values = np.asarray(values, dtype=float)
        self.u, self.v, self.repeat = tuple(map(float, u)), tuple(map(float, v)), tuple(int(n) for n in repeat)
        self.lo = float(self.values.min()) if lo is None else float(lo)
        self.hi = float(self.values.max()) if hi is None else float(hi)
        self.contrast, self.inverse, self.label = contrast, inverse, label

    def levels(self, values):
        """Grey level 0…1 of values."""
        import numpy as np
        lo, hi = (self.hi, self.lo) if self.inverse else (self.lo, self.hi)
        span = hi-lo if hi != lo else 1.
        return clamp((np.asarray(values, dtype=float)-lo)/span, self.contrast)

    def surface(self):
        """Cairo image surface: pixel (i, j) = values[i, j]."""
        import cairo
        import numpy as np
        grey = (np.clip(self.levels(self.values), 0., 1.)*255+0.5).astype(np.uint32).T  # rows = j
        n, m = self.values.shape
        surface = cairo.ImageSurface(cairo.FORMAT_RGB24, n, m)
        surface.flush()
        rows = np.frombuffer(surface.get_data(), dtype=np.uint32).reshape(m, surface.get_stride()//4)
        rows[:, :n] = (grey << 16) | (grey << 8) | grey  # native-endian 0x00RRGGBB
        surface.mark_dirty()
        return surface

    def corners(self, cells=None):
        n1, n2 = cells or self.repeat
        (ux, uy), (vx, vy) = self.u, self.v
        return [(0., 0.), (n1*ux, n1*uy), (n1*ux+n2*vx, n1*uy+n2*vy), (n2*vx, n2*vy)]

    def value_at(self, x, y):
        """Value of the nearest grid point to (x, y) (periodic)."""
        (ux, uy), (vx, vy) = self.u, self.v
        det = ux*vy-uy*vx
        if not det:
            return None
        p, q = (x*vy-y*vx)/det, (ux*y-uy*x)/det
        n, m = self.values.shape
        return float(self.values[int(round(p*n)) % n, int(round(q*m)) % m])


class Plot:
    """Series plus axis texts. limits: fixed (xmin, xmax, ymin, ymax), None = from the data;
    xticks: [(x, label)] instead of automatic ticks (band paths); vlines / hlines: dashed
    reference lines [(value, label)]; side: a second Plot drawn on the right sharing y (bands + DOS)."""

    def __init__(self, title='', xlabel='', ylabel='', series=(), note='', limits=None, xticks=None,
                 vlines=(), hlines=(), side=None, image=None):
        self.title, self.xlabel, self.ylabel, self.note = title, xlabel, ylabel, note
        self.image = image  # an Image under the series; axes then have equal scales
        self.series = list(series)
        self.limits = tuple(limits) if limits else (None, None, None, None)
        self.xticks, self.vlines, self.hlines, self.side = xticks, list(vlines), list(hlines), side

    def color(self, index):
        series = self.series[index]
        return series.color if series.color is not None else PALETTE[index % len(PALETTE)]

    def extent(self, ylimits=None):
        """(xmin, xmax, ymin, ymax): the fixed limits, else the finite data (inside the other
        axis' fixed limits), padded; a sensible box when empty or flat."""
        xmin, xmax, ymin, ymax = self.limits
        if ylimits is not None:
            ymin, ymax = ylimits

        def inside(value, low, high):
            return math.isfinite(value) and (low is None or value >= low) and (high is None or value <= high)
        points = [(x, y) for s in self.series for x, y in zip(s.x, s.y) if math.isfinite(x) and math.isfinite(y)]
        xs = [x for x, y in points if inside(y, ymin, ymax)]+[x for x, _ in self.vlines if math.isfinite(x)]
        ys = [y for x, y in points if inside(x, xmin, xmax)]+[y for y, _ in self.hlines if math.isfinite(y)]
        if self.image is not None:
            corners = self.image.corners()
            xs += [x for x, _ in corners]
            ys += [y for _, y in corners]
        px, py = padded(xs, 0.02), padded(ys, 0.06)
        return (px[0] if xmin is None else xmin, px[1] if xmax is None else xmax,
                py[0] if ymin is None else ymin, py[1] if ymax is None else ymax)

    def csv(self):
        """All series as columns: x and y (and weight) of each series, the side plot's after."""
        stream = io.StringIO()
        writer = csv.writer(stream, lineterminator='\n')
        columns = []
        if self.image is not None:  # one cell of the image: grid point positions and values
            image = self.image
            n, m = image.values.shape
            (ux, uy), (vx, vy) = image.u, image.v
            cells = [(i, j) for j in range(m) for i in range(n)]
            columns += [(tr('Image: %s') % (self.xlabel or 'x'), [i/n*ux+j/m*vx for i, j in cells]),
                        (tr('Image: %s') % (self.ylabel or 'y'), [i/n*uy+j/m*vy for i, j in cells]),
                        (tr('Image: %s') % (image.label or tr('value')), [float(image.values[i, j]) for i, j in cells])]
        for plot in (self, self.side):
            for s in (plot.series if plot is not None else ()):
                columns.append(('%s: %s' % (s.name, plot.xlabel or 'x'), s.x))
                columns.append(('%s: %s' % (s.name, plot.ylabel or 'y'), s.y))
                if s.weights is not None:
                    columns.append((tr('%s: weight') % s.name, s.weights))
        writer.writerow([name for name, _ in columns])
        for row in range(max((len(values) for _, values in columns), default=0)):
            writer.writerow([repr(values[row]) if row < len(values) else '' for _, values in columns])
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

    def __init__(self, width, height, view, left=None, right=None):
        self.width, self.height = width, height
        self.xmin, self.xmax, self.ymin, self.ymax = view
        self.left, self.top = MARGIN['left'] if left is None else left, MARGIN['top']
        self.right = max(self.left+10, width-MARGIN['right'] if right is None else right)
        self.bottom = max(self.top+10, height-MARGIN['bottom'])

    def to_device(self, x, y):
        return (self.left + (x-self.xmin)/(self.xmax-self.xmin)*(self.right-self.left),
                self.bottom - (y-self.ymin)/(self.ymax-self.ymin)*(self.bottom-self.top))

    def to_data(self, px, py):
        return (self.xmin + (px-self.left)/(self.right-self.left)*(self.xmax-self.xmin),
                self.ymin + (self.bottom-py)/(self.bottom-self.top)*(self.ymax-self.ymin))

    def inside(self, px, py):
        return self.left <= px <= self.right and self.top <= py <= self.bottom


def measure(ctx, value, size):
    """(width, height) of a text in device units."""
    try:
        import gi
        gi.require_version('Pango', '1.0')
        gi.require_version('PangoCairo', '1.0')
        from gi.repository import Pango, PangoCairo
        layout = PangoCairo.create_layout(ctx)
        layout.set_font_description(Pango.FontDescription.from_string('%s %g' % (FONT, size)))
        layout.set_text(value, -1)
        return layout.get_pixel_size()
    except (ImportError, ValueError):
        ctx.save()
        ctx.set_font_size(size*4/3)
        extents = ctx.text_extents(value)
        ctx.restore()
        return extents.width, extents.height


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
    """Render plot into ctx (device units = pixels / points); returns the Frame of the main panel."""
    view = view or plot.extent()
    ctx.set_source_rgb(1, 1, 1)
    ctx.paint()
    if plot.image is not None:
        frame = equal_frame(Frame(width, height, view, right=width-MARGIN['right']-COLORBAR))
        colorbar(ctx, frame, plot.image)
    elif plot.side is None:
        frame = Frame(width, height, view)
    else:
        left, gap = MARGIN['left'], 14
        split = left + (width-left-MARGIN['right']-gap)*(1-SIDE_FRACTION)
        frame = Frame(width, height, view, right=split)
        side_view = plot.side.extent(ylimits=view[2:])[:2]+tuple(view[2:])
        panel(ctx, Frame(width, height, side_view, left=split+gap), plot.side, height, ylabels=False, legends=False)
    panel(ctx, frame, plot, height)
    if plot.title:
        text(ctx, plot.title, (MARGIN['left']+width-MARGIN['right'])/2, 10, .5, 0., bold=True, size=SIZES['title'])
    if plot.note:  # over the plot's right edge (an image has its colour bar further right)
        text(ctx, plot.note, frame.right if plot.image is not None else width-MARGIN['right'], MARGIN['top']-6,
             1., 1., size=SIZES['note'])
    return frame


def equal_frame(frame):
    """The frame with its data range widened so both axes have the same scale (Å per pixel)."""
    sx = (frame.right-frame.left)/(frame.xmax-frame.xmin)
    sy = (frame.bottom-frame.top)/(frame.ymax-frame.ymin)
    scale = min(sx, sy)
    cx, cy = (frame.xmin+frame.xmax)/2, (frame.ymin+frame.ymax)/2
    half_x, half_y = (frame.right-frame.left)/scale/2, (frame.bottom-frame.top)/scale/2
    return Frame(frame.width, frame.height, (cx-half_x, cx+half_x, cy-half_y, cy+half_y),
                 left=frame.left, right=frame.right)


def draw_image(ctx, frame, image):
    """The image, periodic, filling repeat cells; the first cell outlined."""
    import cairo
    n, m = image.values.shape
    (ux, uy), (vx, vy) = image.u, image.v
    sx = (frame.right-frame.left)/(frame.xmax-frame.xmin)
    sy = (frame.bottom-frame.top)/(frame.ymax-frame.ymin)
    # pattern pixel (p, q) has its centre (p+½, q+½) on grid point (p, q)
    matrix = cairo.Matrix(sx*ux/n, -sy*uy/n, sx*vx/m, -sy*vy/m,
                          frame.left-frame.xmin*sx-0.5*sx*(ux/n+vx/m), frame.bottom+frame.ymin*sy+0.5*sy*(uy/n+vy/m))
    matrix.invert()
    pattern = cairo.SurfacePattern(image.surface())
    pattern.set_extend(cairo.EXTEND_REPEAT)
    pattern.set_filter(cairo.FILTER_BILINEAR)
    pattern.set_matrix(matrix)
    ctx.set_source(pattern)
    for x, y in image.corners():
        ctx.line_to(*frame.to_device(x, y))
    ctx.close_path()
    ctx.fill()
    ctx.set_source_rgba(1., 0.85, 0.2, 0.9)
    ctx.set_line_width(1.2)
    for x, y in image.corners((1, 1)):
        ctx.line_to(*frame.to_device(x, y))
    ctx.close_path()
    ctx.stroke()


def colorbar(ctx, frame, image):
    """Grey bar from lo (bottom) to hi (top) through the contrast function, with its values."""
    import numpy as np
    left, width = frame.right+18, 16
    steps = 96
    values = np.linspace(image.lo, image.hi, steps)
    levels = image.levels(values)
    span = (frame.bottom-frame.top)/steps
    for k, level in enumerate(levels):
        ctx.set_source_rgb(float(level), float(level), float(level))
        ctx.rectangle(left, frame.bottom-(k+1)*span, width, span+0.5)
        ctx.fill()
    ctx.set_source_rgb(0.2, 0.2, 0.2)
    ctx.set_line_width(1)
    ctx.rectangle(left, frame.top, width, frame.bottom-frame.top)
    ctx.stroke()
    text(ctx, '%.4g' % image.hi, left+width/2, frame.top-4, .5, 1., size=SIZES['note'])
    text(ctx, '%.4g' % image.lo, left+width/2, frame.bottom+4, .5, 0., size=SIZES['note'])
    if image.label:
        text(ctx, image.label, left+width+8, (frame.top+frame.bottom)/2, .5, 0., rotate=True, size=SIZES['note'])


def panel(ctx, frame, plot, height, ylabels=True, legends=True):
    """Grid, reference lines, series, box, ticks, axis labels and legend of one panel."""
    ctx.set_line_width(1)
    if plot.xticks is not None:
        xticks = [(x, label) for x, label in plot.xticks if frame.xmin <= x <= frame.xmax]
    else:
        values = ticks(frame.xmin, frame.xmax, max(2, min(7, int((frame.right-frame.left)/80))))
        step = values[1]-values[0] if len(values) > 1 else 1.
        xticks = [(x, tick_label(x, step)) for x in values]
    yvalues = ticks(frame.ymin, frame.ymax, 6)
    ystep = yvalues[1]-yvalues[0] if len(yvalues) > 1 else 1.
    # grid (band-path ticks get darker lines)
    ctx.set_source_rgb(0.92, 0.92, 0.92)
    for y in yvalues:
        _, py = frame.to_device(frame.xmin, y)
        ctx.move_to(frame.left, py)
        ctx.line_to(frame.right, py)
    if plot.xticks is None:
        for x, _ in xticks:
            px, _ = frame.to_device(x, frame.ymin)
            ctx.move_to(px, frame.top)
            ctx.line_to(px, frame.bottom)
    ctx.stroke()
    ctx.save()
    ctx.rectangle(frame.left, frame.top, frame.right-frame.left, frame.bottom-frame.top)
    ctx.clip()
    if plot.image is not None:
        draw_image(ctx, frame, plot.image)
    if plot.xticks is not None:
        ctx.set_source_rgb(0.55, 0.55, 0.55)
        for x, _ in xticks:
            px, _ = frame.to_device(x, frame.ymin)
            ctx.move_to(px, frame.top)
            ctx.line_to(px, frame.bottom)
        ctx.stroke()
    # dashed reference lines (E_F)
    ctx.set_source_rgb(0.45, 0.45, 0.45)
    ctx.set_dash([6, 4])
    for x, _ in plot.vlines:
        px, _ = frame.to_device(x, frame.ymin)
        ctx.move_to(px, frame.top)
        ctx.line_to(px, frame.bottom)
    for y, _ in plot.hlines:
        _, py = frame.to_device(frame.xmin, y)
        ctx.move_to(frame.left, py)
        ctx.line_to(frame.right, py)
    ctx.stroke()
    ctx.set_dash([])
    # series, clipped to the plot area
    for index, series in enumerate(plot.series):
        ctx.set_source_rgb(*plot.color(index))
        visible = [k for k, (x, y) in enumerate(zip(series.x, series.y)) if math.isfinite(x) and math.isfinite(y)]
        points = [frame.to_device(series.x[k], series.y[k]) for k in visible]
        if series.line and len(points) > 1:
            ctx.set_line_width(1.6)
            ctx.set_dash([5, 3] if series.dash else [])
            ctx.move_to(*points[0])
            for point in points[1:]:
                ctx.line_to(*point)
            ctx.stroke()
            ctx.set_dash([])
        if series.weights is not None:
            ctx.set_source_rgba(*plot.color(index), 0.55)
            for k, (px, py) in zip(visible, points):
                radius = series.weights[k]*series.size_scale
                if radius > 0.3:
                    ctx.arc(px, py, radius, 0, 2*math.pi)
                    ctx.fill()
        elif series.marker:
            for px, py in points:
                ctx.new_path()
                ctx.arc(px, py, series.marker, 0, 2*math.pi)
                ctx.set_source_rgb(*plot.color(index))
                ctx.fill_preserve()
                ctx.set_source_rgb(0.1, 0.1, 0.1)
                ctx.set_line_width(1.2)
                ctx.stroke()
        elif series.points and len(points) <= 2000:
            for px, py in points:
                ctx.arc(px, py, 2.6, 0, 2*math.pi)
                ctx.fill()
    ctx.restore()
    ctx.set_source_rgb(0.3, 0.3, 0.3)
    for row, (x, label) in enumerate(plot.vlines):  # one row each, so close lines do not overlap
        if label and frame.xmin <= x <= frame.xmax:
            text(ctx, label, frame.to_device(x, 0)[0]+4, frame.bottom-4-row*22, 0., 1., size=SIZES['note'])
    for row, (y, label) in enumerate(plot.hlines):
        if label and frame.ymin <= y <= frame.ymax:
            text(ctx, label, frame.left+4+row*90, frame.to_device(0, y)[1]-2, 0., 1., size=SIZES['note'])  # legend is at the right
    # axes, ticks and labels
    ctx.set_source_rgb(0.2, 0.2, 0.2)
    ctx.set_line_width(1)
    ctx.rectangle(frame.left, frame.top, frame.right-frame.left, frame.bottom-frame.top)
    ctx.stroke()
    for x, label in xticks:
        px, _ = frame.to_device(x, frame.ymin)
        ctx.move_to(px, frame.bottom)
        ctx.line_to(px, frame.bottom+6)
        ctx.stroke()
        text(ctx, label, px, frame.bottom+8, .5, 0.)
    for y in yvalues:
        _, py = frame.to_device(frame.xmin, y)
        ctx.move_to(frame.left-6, py)
        ctx.line_to(frame.left, py)
        ctx.stroke()
        if ylabels:
            text(ctx, tick_label(y, ystep), frame.left-9, py, 1., .5)
    if plot.xlabel:
        text(ctx, plot.xlabel, (frame.left+frame.right)/2, height-8, .5, 1., size=SIZES['label'])
    if plot.ylabel and ylabels:
        text(ctx, plot.ylabel, 8, (frame.top+frame.bottom)/2, .5, 0., rotate=True, size=SIZES['label'])
    if legends:
        legend(ctx, frame, plot)


def legend(ctx, frame, plot):
    named = [(i, s.name) for i, s in enumerate(plot.series) if s.name and s.legend]
    if len(named) < (1 if plot.image is not None else 2):  # atoms on an image are named even alone
        return
    widest = max(measure(ctx, name, SIZES['legend'])[0] for _, name in named)
    width = widest+36
    x, y = frame.right-10-width, frame.top+10
    ctx.set_source_rgba(1, 1, 1, 0.85)  # keeps the names readable over curves
    ctx.rectangle(x-6, y-4, width+12, len(named)*24+8)
    ctx.fill()
    for row, (index, name) in enumerate(named):
        py = y + row*24
        ctx.set_source_rgb(*plot.color(index))
        if plot.series[index].marker:
            ctx.new_path()  # no line from the previous text
            ctx.arc(x+9, py+11, 6, 0, 2*math.pi)
            ctx.fill_preserve()
            ctx.set_source_rgb(0.1, 0.1, 0.1)
            ctx.set_line_width(1.2)
            ctx.stroke()
        else:
            for start, length in (((0, 7), (11, 7)) if plot.series[index].dash else ((0, 18),)):
                ctx.rectangle(x+start, py+9, length, 4)  # dashed curves get a dashed swatch
            ctx.fill()
        ctx.set_source_rgb(0.15, 0.15, 0.15)
        text(ctx, name, x+24, py, 0., 0., size=SIZES['legend'])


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
        raise ValueError(tr('The file name must end in .png, .svg, .pdf or .csv'))
    return kind
