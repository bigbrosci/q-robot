"""Modern line icons for the main sidebar and the structure toolbar.

Each icon is vector-drawn with Cairo on a 24×24 grid (no image files), so it
stays sharp at any HiDPI scale and follows light/dark mode on every redraw.
Only the picture changes: buttons, names, tooltips and callbacks stay as they were.

Settings › General › Icons can choose "Classic" (the original p4vasp pictures in
data/glade2): replace_icon then leaves the Glade picture in place, Icon draws the
original picture where p4vasp had one (CLASSIC_FILES), and style_sidebar switches the
main sidebar at once.
"""
import math

from p4vasp.gtk3 import Gtk

TAU = 2 * math.pi


def colors():
    from p4vasp.viewer_theme import palette
    theme = palette(); dark = theme.get('dark', False); accent = tuple(theme['accent'])
    return dict(ink=(.86, .89, .94) if dark else (.20, .25, .33),
                accent=accent,
                soft=accent + ((.22,) if dark else (.14,)),
                warm=(1., .62, .26) if dark else (.95, .50, .10))


# --- small helpers (24-unit grid) ----------------------------------------------
def _line(cr, *points):
    cr.move_to(*points[0])
    for point in points[1:]:
        cr.line_to(*point)


def _rounded(cr, x, y, w, h, r):
    cr.new_sub_path()
    cr.arc(x+w-r, y+r, r, -math.pi/2, 0); cr.arc(x+w-r, y+h-r, r, 0, math.pi/2)
    cr.arc(x+r, y+h-r, r, math.pi/2, math.pi); cr.arc(x+r, y+r, r, math.pi, 1.5*math.pi)
    cr.close_path()


def _dot(cr, x, y, r, color):
    cr.new_path(); cr.arc(x, y, r, 0, TAU); cr.set_source_rgba(*color); cr.fill()


def _stroke(cr, color):
    cr.set_source_rgba(*color); cr.stroke()


def _fill(cr, color):
    cr.set_source_rgba(*color); cr.fill()


def _cube(cr, c, front=(4, 9, 11, 11), depth=(5, -5)):
    x, y, w, h = front; dx, dy = depth
    cr.rectangle(x, y, w, h)
    _line(cr, (x, y), (x+dx, y+dy), (x+w+dx, y+dy), (x+w, y))
    _line(cr, (x+w+dx, y+dy), (x+w+dx, y+h+dy), (x+w, y+h))
    _stroke(cr, c['ink'])


def _axes(cr, c, first, second):
    # Origin dot with two labeled axes: horizontal (first) and vertical (second).
    _line(cr, (5, 19), (19, 19)); _line(cr, (16, 16), (19, 19), (16, 22)); _stroke(cr, c['accent'])
    _line(cr, (5, 19), (5, 5)); _line(cr, (2, 8), (5, 5), (8, 8)); _stroke(cr, c['ink'])
    _dot(cr, 5, 19, 1.8, c['ink'])
    _text(cr, first, 15, 14.5, 7.5, c['accent']); _text(cr, second, 9, 7, 7.5, c['ink'])


def _text(cr, text, x, y, size, color):
    cr.select_font_face('Sans', 0, 1); cr.set_font_size(size)
    extents = cr.text_extents(text)
    cr.move_to(x - extents.x_bearing - extents.width/2, y - extents.y_bearing - extents.height/2)
    cr.set_source_rgba(*color); cr.show_text(text); cr.new_path()


def _magnifier(cr, c):
    cr.new_path(); cr.arc(10, 10, 6.5, 0, TAU); _stroke(cr, c['ink'])
    cr.set_line_width(2.6); _line(cr, (15, 15), (20.5, 20.5)); _stroke(cr, c['ink']); cr.set_line_width(1.8)


# --- icons --------------------------------------------------------------------
def draw_open(cr, c):
    _line(cr, (3, 7), (3, 19), (19, 19), (21, 11), (7.5, 11), (5, 19)); _stroke(cr, c['ink'])
    _line(cr, (3, 7), (3, 5), (9, 5), (11, 7), (18, 7), (18, 11)); _stroke(cr, c['ink'])


def draw_show(cr, c):
    # A small molecule: three atoms joined by bonds.
    _line(cr, (7, 16), (12, 8), (18, 15)); _stroke(cr, c['ink'])
    _dot(cr, 12, 8, 3.6, c['accent']); _dot(cr, 7, 16, 3, c['ink']); _dot(cr, 18, 15, 2.6, c['warm'])


def draw_control(cr, c):
    for y, knob in ((6, 15), (12, 8), (18, 13)):
        _line(cr, (3, y), (21, y)); _stroke(cr, c['ink'])
        cr.new_path(); cr.arc(knob, y, 2.4, 0, TAU); cr.set_source_rgba(*c['accent']); cr.fill_preserve()
        cr.set_line_width(1.2); _stroke(cr, c['ink']); cr.set_line_width(1.8)


def draw_build(cr, c):
    # Atoms on a grid with a "+" (build a structure).
    for x, y in ((6, 18), (12, 18), (6, 12)):
        _dot(cr, x, y, 2.6, c['ink'])
    _line(cr, (6, 18), (12, 18)); _line(cr, (6, 18), (6, 12)); _stroke(cr, c['ink'])
    cr.set_line_width(2.4); _line(cr, (17, 4), (17, 12)); _line(cr, (13, 8), (21, 8)); _stroke(cr, c['accent'])
    cr.set_line_width(1.8)


def draw_incar(cr, c):
    _line(cr, (6, 3), (14, 3), (19, 8), (19, 21), (6, 21)); cr.close_path(); _stroke(cr, c['ink'])
    _line(cr, (14, 3), (14, 8), (19, 8)); _stroke(cr, c['ink'])
    for y, w in ((12, 8), (15, 6), (18, 7)):
        _line(cr, (9, y), (9+w, y)); _stroke(cr, c['accent'] if y == 12 else c['ink'])


def draw_dos(cr, c):
    _line(cr, (3, 3), (3, 21), (21, 21)); _stroke(cr, c['ink'])
    cr.move_to(4, 19)
    cr.curve_to(7, 19, 7, 7, 9.5, 7); cr.curve_to(12, 7, 11, 16, 13.5, 16)
    cr.curve_to(16, 16, 16, 10, 18, 10); cr.curve_to(19.5, 10, 20, 17, 21, 18)
    _stroke(cr, c['accent'])
    cr.set_dash([1.5, 2.]); _line(cr, (13.5, 4), (13.5, 20)); _stroke(cr, c['ink']); cr.set_dash([])


def draw_vibrations(cr, c):
    _dot(cr, 12, 12, 3.2, c['accent'])
    for side in (-1, 1):
        cr.new_path(); cr.arc(12, 12, 6.5, -0.6 + (0 if side > 0 else math.pi), 0.6 + (0 if side > 0 else math.pi)); _stroke(cr, c['ink'])
        cr.new_path(); cr.arc(12, 12, 10, -0.5 + (0 if side > 0 else math.pi), 0.5 + (0 if side > 0 else math.pi)); _stroke(cr, c['ink'])


def draw_stm(cr, c):
    # Tip above a corrugated surface.
    _line(cr, (12, 13), (8, 3), (16, 3)); cr.close_path(); _fill(cr, c['ink'])
    cr.move_to(2, 19)
    for x in range(2, 22, 5):
        cr.curve_to(x+1.2, 15, x+3.8, 15, x+5, 19)
    _stroke(cr, c['accent'])
    cr.set_dash([1.2, 1.8]); _line(cr, (12, 14), (12, 16.5)); _stroke(cr, c['ink']); cr.set_dash([])


def draw_models(cr, c):
    _cube(cr, c, (4, 9, 11, 11), (5, -5))
    _dot(cr, 9.5, 14.5, 2.4, c['accent']); _dot(cr, 17, 7.5, 1.8, c['warm'])


def draw_ai(cr, c):
    # Chat bubble with a sparkle (ask an AI about the model).
    _rounded(cr, 3, 4, 15, 11, 3.5); _stroke(cr, c['ink'])
    _line(cr, (7, 15), (6, 20), (11.5, 15)); _stroke(cr, c['ink'])
    for x in (7.5, 10.5, 13.5):
        _dot(cr, x, 9.5, 1.2, c['ink'])
    cr.move_to(19.5, 2.5)
    for x, y in ((20.4, 5.1), (23, 6), (20.4, 6.9), (19.5, 9.5), (18.6, 6.9), (16, 6), (18.6, 5.1)):
        cr.line_to(x, y)
    cr.close_path(); _fill(cr, c['accent'])


def draw_analysis(cr, c):
    # Bar chart under a magnifier: the Analysis page.
    for x, top in ((4, 14), (8.5, 9), (13, 12)):
        cr.rectangle(x, top, 3, 20 - top); _fill(cr, c['soft']); cr.rectangle(x, top, 3, 20 - top); _stroke(cr, c['ink'])
    cr.new_path(); cr.arc(16.5, 8.5, 4.5, 0, TAU); _stroke(cr, c['accent'])
    _line(cr, (19.7, 11.7), (22, 14)); _stroke(cr, c['accent'])


def draw_convergence(cr, c):
    # A decaying curve settling onto a dashed target line.
    _line(cr, (3, 3), (3, 21), (21, 21)); _stroke(cr, c['ink'])
    cr.move_to(4.5, 5); cr.curve_to(8, 15, 11, 16.5, 20.5, 17); _stroke(cr, c['accent'])
    cr.set_dash([1.5, 2.]); _line(cr, (4, 17.3), (21, 17.3)); _stroke(cr, c['ink']); cr.set_dash([])


def draw_kpoints(cr, c):
    # Hexagonal Brillouin zone with a path through high-symmetry points.
    points = [(12 + 9 * math.cos(TAU * k / 6), 12 + 9 * math.sin(TAU * k / 6)) for k in range(6)]
    _line(cr, *points); cr.close_path(); _stroke(cr, c['ink'])
    _line(cr, (12, 12), points[0], (16.5, 19.8), (12, 12)); _stroke(cr, c['accent'])
    for x, y in ((12, 12), points[0], (16.5, 19.8)):
        _dot(cr, x, y, 1.6, c['accent'])


def draw_help(cr, c):
    # Question mark in a circle: the Help page.
    cr.new_path(); cr.arc(12, 12, 9.5, 0, TAU); _stroke(cr, c['ink'])
    cr.new_path(); cr.arc(12, 9.5, 3.2, math.pi * 1.05, math.pi * 2.25)
    cr.line_to(12, 14.2); _stroke(cr, c['accent'])
    _dot(cr, 12, 17.6, 1.4, c['accent'])


def draw_front(cr, c):
    _axes(cr, c, 'X', 'Y')


def draw_bottom(cr, c):
    _axes(cr, c, 'X', 'Z')


def draw_ortho(cr, c):
    _cube(cr, c, (5, 9, 10, 10), (4, -4))


def draw_persp(cr, c):
    # Back face smaller than the front: perspective.
    cr.rectangle(3.5, 8.5, 12, 12)
    cr.rectangle(11, 4, 7, 7)
    _line(cr, (3.5, 8.5), (11, 4)); _line(cr, (15.5, 8.5), (18, 4))
    _line(cr, (15.5, 20.5), (18, 11)); _stroke(cr, c['ink'])
    cr.set_dash([1.5, 1.5]); _line(cr, (3.5, 20.5), (11, 11)); _stroke(cr, c['accent']); cr.set_dash([])


def draw_home(cr, c):
    _line(cr, (3, 11.5), (12, 4), (21, 11.5)); _stroke(cr, c['ink'])
    _line(cr, (5.5, 10), (5.5, 20), (18.5, 20), (18.5, 10)); _stroke(cr, c['ink'])
    _rounded(cr, 10, 14, 4, 6, 1); _fill(cr, c['accent'])


def draw_zoom_in(cr, c):
    _magnifier(cr, c); _line(cr, (7, 10), (13, 10)); _line(cr, (10, 7), (10, 13)); _stroke(cr, c['accent'])


def draw_zoom_out(cr, c):
    _magnifier(cr, c); _line(cr, (7, 10), (13, 10)); _stroke(cr, c['accent'])


def draw_zoom_11(cr, c):
    _magnifier(cr, c); _text(cr, '1:1', 10, 10, 6.5, c['accent'])


def _cell(cr, c, color=None):
    _line(cr, (4, 8), (16, 8), (20, 4)); _line(cr, (4, 8), (8, 4), (20, 4))
    cr.rectangle(4, 8, 12, 12); _line(cr, (16, 20), (20, 16), (20, 4)); _stroke(cr, color or c['ink'])


def draw_center_cell(cr, c):
    _cell(cr, c); _dot(cr, 12, 12, 2.6, c['accent'])
    cr.set_line_width(1.2); _line(cr, (12, 6.5), (12, 9)); _line(cr, (12, 15), (12, 17.5)); _stroke(cr, c['accent'])


def draw_to_cell(cr, c):
    _cell(cr, c)
    _dot(cr, 10, 14, 2.3, c['accent'])
    cr.set_line_width(1.5); _line(cr, (22, 22), (13.5, 16.5)); _line(cr, (14, 20), (13.5, 16.5), (17, 16.2)); _stroke(cr, c['accent'])
    cr.set_line_width(1.8)


def draw_repeat_cell(cr, c):
    """Cell replication: a 2 × 2 block of cells, the home cell drawn bold."""
    for x, y in ((3, 12), (12, 12), (3, 3), (12, 3)):
        cr.rectangle(x, y, 9, 9)
    cr.set_line_width(1.2); _stroke(cr, c['ink'])
    cr.rectangle(3, 12, 9, 9); cr.set_line_width(2.4); _stroke(cr, c['accent']); cr.set_line_width(1.8)


def draw_show_cell(cr, c):
    _cell(cr, c, c['accent'])


def draw_hide_cell(cr, c):
    cr.set_dash([2., 2.]); _cell(cr, c); cr.set_dash([])
    cr.set_line_width(2.2); _line(cr, (3, 21), (21, 3)); _stroke(cr, c['warm']); cr.set_line_width(1.8)


def draw_background(cr, c):
    _rounded(cr, 3.5, 3.5, 17, 17, 3.5); _stroke(cr, c['ink'])
    cr.save(); _rounded(cr, 3.5, 3.5, 17, 17, 3.5); cr.clip()
    _line(cr, (3.5, 20.5), (20.5, 3.5), (20.5, 20.5)); cr.close_path(); _fill(cr, c['ink']); cr.restore()
    _dot(cr, 12, 12, 3.4, c['accent'])


def draw_camera(cr, c):
    _rounded(cr, 3, 7, 18, 13, 2.5); _stroke(cr, c['ink'])
    _line(cr, (8, 7), (9.5, 4.5), (14.5, 4.5), (16, 7)); _stroke(cr, c['ink'])
    cr.new_path(); cr.arc(12, 13.5, 3.6, 0, TAU); _stroke(cr, c['accent'])


def draw_bonds(cr, c):
    cr.set_line_width(2.4); _line(cr, (7, 17), (17, 7)); _stroke(cr, c['ink']); cr.set_line_width(1.8)
    _dot(cr, 7, 17, 4, c['accent']); _dot(cr, 17, 7, 4, c['accent'])


def _plot_frame(cr, c):
    _line(cr, (3, 3), (3, 21), (21, 21)); _stroke(cr, c['ink'])


def _arrows(cr, c, horizontal=True, vertical=True):
    cr.set_line_width(1.6)
    if horizontal:
        _line(cr, (6, 12), (20, 12)); _line(cr, (9, 9), (6, 12), (9, 15)); _line(cr, (17, 9), (20, 12), (17, 15))
    if vertical:
        _line(cr, (13, 4), (13, 18)); _line(cr, (10, 7), (13, 4), (16, 7)); _line(cr, (10, 15), (13, 18), (16, 15))
    _stroke(cr, c['accent']); cr.set_line_width(1.8)


def draw_autoscale(cr, c):
    for x, y, dx, dy in ((3, 3, 1, 1), (21, 3, -1, 1), (3, 21, 1, -1), (21, 21, -1, -1)):
        _line(cr, (x+5*dx, y), (x, y), (x, y+5*dy))
    _stroke(cr, c['ink'])
    cr.move_to(6, 17); cr.curve_to(9, 17, 9, 7, 12, 7); cr.curve_to(15, 7, 15, 14, 18, 14); _stroke(cr, c['accent'])


def draw_autoscale_x(cr, c):
    _plot_frame(cr, c); _arrows(cr, c, vertical=False)


def draw_autoscale_y(cr, c):
    _plot_frame(cr, c); _arrows(cr, c, horizontal=False)


def draw_zoom_box(cr, c):
    cr.set_dash([2., 2.]); cr.rectangle(3, 3, 13, 11); _stroke(cr, c['accent']); cr.set_dash([])
    cr.new_path(); cr.arc(14, 14, 4.5, 0, TAU); _stroke(cr, c['ink'])
    cr.set_line_width(2.4); _line(cr, (17.5, 17.5), (21, 21)); _stroke(cr, c['ink']); cr.set_line_width(1.8)


def draw_move(cr, c):
    _arrows(cr, c)
    _dot(cr, 13, 12, 1.8, c['ink'])


def draw_pick(cr, c):
    cr.new_path(); cr.arc(12, 12, 6, 0, TAU); _stroke(cr, c['ink'])
    _line(cr, (12, 2), (12, 7)); _line(cr, (12, 17), (12, 22)); _line(cr, (2, 12), (7, 12)); _line(cr, (17, 12), (22, 12))
    _stroke(cr, c['ink']); _dot(cr, 12, 12, 2.2, c['accent'])


def draw_pin(cr, c):
    # Pinned: filled pin head.
    _line(cr, (9, 4), (15, 4)); _line(cr, (10, 4), (10, 10), (7, 14), (17, 14), (14, 10), (14, 4))
    cr.close_path(); cr.set_source_rgba(*c['accent']); cr.fill_preserve(); _stroke(cr, c['ink'])
    _line(cr, (12, 14), (12, 21)); _stroke(cr, c['ink'])


def draw_unpin(cr, c):
    _line(cr, (9, 4), (15, 4)); _line(cr, (10, 4), (10, 10), (7, 14), (17, 14), (14, 10), (14, 4)); _stroke(cr, c['ink'])
    _line(cr, (12, 14), (12, 21)); _stroke(cr, c['ink'])


def draw_pop_out(cr, c):
    # Open this panel in its own window.
    _rounded(cr, 3, 6, 15, 15, 2.5); _stroke(cr, c['ink'])
    _line(cr, (11, 13), (21, 3)); _line(cr, (14, 3), (21, 3), (21, 10)); _stroke(cr, c['accent'])


def draw_dock(cr, c):
    # Put this panel back into the main window.
    _rounded(cr, 3, 3, 18, 18, 2.5); _stroke(cr, c['ink'])
    cr.rectangle(3, 3, 7, 18); _fill(cr, c['soft'])
    _line(cr, (19, 12), (12, 12)); _line(cr, (15, 9), (12, 12), (15, 15)); _stroke(cr, c['accent'])


DRAW = {name[5:]: function for name, function in globals().items() if name.startswith('draw_')}

# Main-window sidebar buttons (by label) and structure-toolbar buttons (by widget name).
SIDEBAR = {'Open': 'open', 'Show': 'show', 'Control': 'control', 'Build': 'build', 'INCAR': 'incar',
           'Analysis': 'analysis', 'AI chat': 'ai', 'Models': 'models', 'Help': 'help',
           # DOS+bands, Vibrations and STM moved into the Analysis page (2026-12-11)
           'DOS+bands': 'dos', 'Vibrations': 'vibrations', 'STM': 'stm'}
TOOLBAR = {'front_button': 'front', 'bottom_button': 'bottom', 'ortho_button': 'ortho',
           'persp_button': 'persp', 'home_button': 'home', 'zoom_in_button': 'zoom_in',
           'zoom_out_button': 'zoom_out', 'zoom_11_button': 'zoom_11', 'cuc_button': 'center_cell',
           'tuc_button': 'to_cell', 'showcell_button': 'show_cell', 'hidecell_button': 'hide_cell',
           'background_button': 'background', 'foto_button': 'camera', 'bonds_button': 'bonds'}
# Graph windows (DOS, bands, ...): toolbar buttons by Glade id.
GRAPH = {'autoscale_button': 'autoscale', 'autoscale_x_button': 'autoscale_x',
         'autoscale_y_button': 'autoscale_y', 'zoom_button': 'zoom_box', 'move_button': 'move',
         'pick_button': 'pick', 'quick_export_button': 'camera'}


# macOS-style app tiles for the main sidebar: (top, bottom) gradient per icon.
TILE_COLORS = {
    'open': ((.36, .68, 1.), (.07, .42, .93)),          # blue
    'show': ((.62, .52, 1.), (.38, .25, .88)),          # violet
    'control': ((.62, .67, .74), (.35, .40, .48)),      # graphite
    'build': ((1., .72, .30), (.96, .45, .05)),         # orange
    'incar': ((.33, .86, .62), (.06, .62, .42)),        # green
    'dos': ((1., .48, .55), (.90, .17, .33)),           # pink-red
    'vibrations': ((1., .84, .30), (.95, .62, 0.)),     # yellow
    'stm': ((.32, .85, .94), (.03, .59, .76)),          # cyan
    'models': ((.47, .58, 1.), (.22, .33, .95)),        # indigo
    'ai': ((.95, .49, .86), (.64, .22, .82)),           # magenta-purple
    'analysis': ((1., .48, .55), (.90, .17, .33)),      # pink-red (where DOS+bands was)
    'convergence': ((.40, .87, .78), (.05, .62, .58)),  # teal
    'kpoints': ((.70, .76, .86), (.42, .50, .64)),      # slate
    'help': ((.32, .85, .94), (.03, .59, .76)),         # cyan
}
WHITE = dict(ink=(1., 1., 1.), accent=(1., 1., 1.), soft=(1., 1., 1., .30), warm=(1., 1., 1., .82))


def squircle(cr, x, y, size):
    """Continuous-corner rounded square (Apple-style superellipse, n = 5)."""
    half = size / 2; cx, cy = x + half, y + half; n = 5.
    for k in range(73):
        t = TAU * k / 72; c, s_ = math.cos(t), math.sin(t)
        px = cx + half * math.copysign(abs(c) ** (2 / n), c)
        py = cy + half * math.copysign(abs(s_) ** (2 / n), s_)
        (cr.move_to if k == 0 else cr.line_to)(px, py)
    cr.close_path()


def draw_tile(cr, name, size, lift=0., press=0.):
    """A macOS-like app tile: soft shadow, gradient squircle, top sheen, white glyph."""
    top, bottom = TILE_COLORS[name]
    inset = size * .06; tile = size - 2 * inset
    y = inset - lift * size * .03 + press * size * .015
    # Shadow grows a little as the tile lifts on hover.
    for spread, alpha in ((2.2, .05), (1.2, .08), (.4, .12)):
        cr.save(); cr.translate(0, size * (.035 + .02 * lift))
        squircle(cr, inset - spread, y - spread * .6, tile + 2 * spread)
        cr.set_source_rgba(0, 0, 0, alpha * (1 + .6 * lift)); cr.fill(); cr.restore()
    import cairo
    gradient = cairo.LinearGradient(0, y, 0, y + tile)
    bright = .10 * lift - .10 * press
    gradient.add_color_stop_rgb(0, *[min(1., max(0., v + bright)) for v in top])
    gradient.add_color_stop_rgb(1, *[min(1., max(0., v + bright)) for v in bottom])
    squircle(cr, inset, y, tile); cr.set_source(gradient); cr.fill_preserve()
    cr.set_source_rgba(0, 0, 0, .18); cr.set_line_width(max(.6, size / 64)); cr.stroke()
    # Glassy sheen on the upper half.
    cr.save(); squircle(cr, inset, y, tile); cr.clip()
    sheen = cairo.LinearGradient(0, y, 0, y + tile * .55)
    sheen.add_color_stop_rgba(0, 1, 1, 1, .28); sheen.add_color_stop_rgba(1, 1, 1, 1, 0.)
    cr.rectangle(inset, y, tile, tile * .55); cr.set_source(sheen); cr.fill(); cr.restore()
    # White glyph, ~62% of the tile, with a faint drop shadow for depth.
    glyph = tile * .62; gx = inset + (tile - glyph) / 2; gy = y + (tile - glyph) / 2
    for dy, palette in ((glyph * .035, dict((k, (0, 0, 0, .18)) for k in WHITE)), (0, WHITE)):
        cr.save(); cr.translate(gx, gy + dy); cr.scale(glyph / 24., glyph / 24.)
        cr.set_line_width(2.1); cr.set_line_cap(1); cr.set_line_join(1)
        DRAW[name](cr, palette); cr.restore()


# Original p4vasp pictures (data/glade2) for icons drawn in code; others stay vector (without tiles).
CLASSIC_FILES = {'pin': 'pin_i.png', 'unpin': 'unpin_i.png', 'pop_out': 'External_i.png', 'dock': 'Embedded_i.png',
                 'dos': 'electron_i.png', 'stm': 'tip.png', 'vibrations': 'anim_i.png', 'convergence': 'autoscale_i.png',
                 'kpoints': 'cubepersp_i.png'}


def classic():
    """True when Settings › General › Icons is Classic."""
    try:
        from p4vasp.general_settings import icon_style
        return icon_style() == 'classic'
    except Exception:
        return False


def classic_pixbuf(name, size):
    """The original picture for an icon, scaled to fit size (None if p4vasp had none)."""
    filename = CLASSIC_FILES.get(name)
    if not filename:
        return None
    from p4vasp import p4vasp_home
    from p4vasp.gtk3 import GdkPixbuf
    import os
    try:
        return GdkPixbuf.Pixbuf.new_from_file_at_scale(os.path.join(p4vasp_home, 'data', 'glade2', filename), size, size, True)
    except Exception:
        return None


def fit_pixbuf(pixels, size):
    """A picture scaled to fit and centred on a transparent size × size square (sidebar buttons line up)."""
    from p4vasp.gtk3 import GdkPixbuf
    width, height = pixels.get_width(), pixels.get_height(); scale = float(size) / max(width, height)
    width, height = max(1, round(width*scale)), max(1, round(height*scale))
    pixels = pixels.scale_simple(width, height, GdkPixbuf.InterpType.BILINEAR)
    canvas = GdkPixbuf.Pixbuf.new(GdkPixbuf.Colorspace.RGB, True, 8, size, size); canvas.fill(0)
    pixels.copy_area(0, 0, width, height, canvas, (size-width)//2, (size-height)//2)
    return canvas


def style_sidebar(toolbar, size=32):
    """Give the main sidebar buttons the chosen icon style (at start and when the setting changes).

    The original Glade picture of each button is kept on first use, so the style can switch back."""
    from p4vasp import i18n
    for button in toolbar.get_children():
        if not isinstance(button, Gtk.ToolButton):
            continue
        if not hasattr(button, 'p4v_classic'):
            image = button.get_icon_widget()
            pixels = image.get_pixbuf() if isinstance(image, Gtk.Image) and image.get_storage_type() == Gtk.ImageType.PIXBUF else None
            button.p4v_classic = fit_pixbuf(pixels, size) if pixels is not None else None
        name = SIDEBAR.get(i18n.source(button.get_label() or ''), '')
        if not replace_icon(button, name, 36, tile=True):
            if button.p4v_classic is not None:
                image = Gtk.Image.new_from_pixbuf(button.p4v_classic)
                button.set_icon_widget(image); image.show()
            else:
                button.set_icon_widget(None)  # a theme icon (Open: document-open)
        button.set_homogeneous(True)


class Icon(Gtk.DrawingArea):
    """A vector icon widget usable wherever a Gtk.Image icon was used.

    tile=True draws a macOS-style app tile that eases up on hover and down on press."""

    def __init__(self, name, size=24, tile=False):
        super().__init__()
        self.pixbuf = classic_pixbuf(name, size) if classic() else None
        self.icon_name, self.size, self.tile = name, size, tile and name in TILE_COLORS and not classic()
        self.lift = self.press = 0.; self._tick = None
        self.set_size_request(size, size)
        self.connect('draw', self.on_draw)
        if self.tile:
            self.connect('state-flags-changed', self.animate)

    def targets(self):
        flags = self.get_state_flags()
        return (1. if flags & Gtk.StateFlags.PRELIGHT else 0.), (1. if flags & Gtk.StateFlags.ACTIVE else 0.)

    def animate(self, *_):
        if self._tick is None:
            self._tick = self.add_tick_callback(self.step)

    def step(self, widget, clock):
        lift, press = self.targets()
        # Ease toward the target (about 120 ms at 60 frames per second).
        self.lift += (lift - self.lift) * .28; self.press += (press - self.press) * .4
        if abs(self.lift - lift) < .01 and abs(self.press - press) < .01:
            self.lift, self.press = lift, press; self._tick = None; self.queue_draw()
            return False
        self.queue_draw(); return True

    def on_draw(self, widget, cr):
        w, h = self.get_allocated_width(), self.get_allocated_height()
        cr.translate((w - self.size) / 2, (h - self.size) / 2)
        if not self.get_sensitive():
            cr.push_group()
        if self.pixbuf is not None:
            from p4vasp.gtk3 import Gdk
            Gdk.cairo_set_source_pixbuf(cr, self.pixbuf, (self.size-self.pixbuf.get_width())/2,
                                        (self.size-self.pixbuf.get_height())/2)
            cr.paint()
        elif self.tile:
            draw_tile(cr, self.icon_name, self.size, self.lift, self.press)
        else:
            cr.scale(self.size / 24., self.size / 24.)
            cr.set_line_width(1.8); cr.set_line_cap(1); cr.set_line_join(1)  # round caps/joins
            DRAW[self.icon_name](cr, colors())
        if not self.get_sensitive():
            cr.pop_group_to_source(); cr.paint_with_alpha(.4)
        return False


def replace_icon(item, name, size, tile=False):
    """Give a Gtk.ToolButton a vector icon; returns True if it was replaced (never in the classic style)."""
    if classic() or name not in DRAW or not hasattr(item, 'set_icon_widget'):
        return False
    icon = Icon(name, size, tile)
    item.set_icon_widget(icon); icon.show()
    return True
