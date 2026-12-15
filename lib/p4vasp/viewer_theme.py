"""Modern look for the Cairo structure/mode views (display only).

The palette applies only while a view keeps its built-in default colors; a
background, cell or bond color the user picked is drawn exactly as chosen.
No atom data, radius or element color is changed here.
"""

LIGHT = dict(
    background_top=(.985, .988, .995), background_bottom=(.875, .900, .940),
    cell=(.20, .26, .36, .92), outline=(0., 0., 0., .38),
    text=(.20, .24, .30), panel=(1., 1., 1., .80), panel_border=(.20, .26, .36, .16),
    accent=(.10, .52, .96), fog=.16, dark=False,
)
DARK = dict(
    background_top=(.165, .180, .215), background_bottom=(.070, .078, .095),
    cell=(.78, .84, .93, .88), outline=(0., 0., 0., .62),
    text=(.86, .89, .94), panel=(.10, .11, .14, .78), panel_border=(1., 1., 1., .12),
    accent=(.30, .66, 1.), fog=.22, dark=True,
)


# Accent colors (Settings › General › Appearance › Accent color): the accent
# and a faint tint of the 3D background, per mode.  Blue is the original look.
ACCENTS = {
    'blue': dict(light=dict(), dark=dict()),
    'pink': dict(light=dict(accent=(.88, .27, .48), background_bottom=(.95, .86, .90)),
                 dark=dict(accent=(1., .48, .66), background_top=(.20, .16, .19), background_bottom=(.09, .07, .08))),
    'purple': dict(light=dict(accent=(.54, .31, .88), background_bottom=(.89, .87, .95)),
                   dark=dict(accent=(.70, .55, 1.), background_top=(.18, .17, .22), background_bottom=(.075, .07, .095))),
    'green': dict(light=dict(accent=(.14, .63, .35), background_bottom=(.86, .93, .89)),
                  dark=dict(accent=(.31, .82, .54), background_top=(.16, .20, .17), background_bottom=(.065, .085, .07))),
    'orange': dict(light=dict(accent=(.91, .47, .10), background_bottom=(.95, .90, .85)),
                   dark=dict(accent=(1., .64, .30), background_top=(.20, .18, .16), background_bottom=(.085, .075, .065))),
    'teal': dict(light=dict(accent=(.06, .60, .66), background_bottom=(.85, .93, .94)),
                 dark=dict(accent=(.25, .82, .86), background_top=(.16, .20, .21), background_bottom=(.065, .08, .085))),
}
_palettes = {}


def themed(dark, accent='blue'):
    """LIGHT or DARK with the accent applied (cached, so the same dict is reused)."""
    key = (bool(dark), accent if accent in ACCENTS else 'blue')
    if key not in _palettes:
        base = dict(DARK if key[0] else LIGHT)
        base.update(ACCENTS[key[1]]['dark' if key[0] else 'light'])
        _palettes[key] = base
    return _palettes[key]


def palette():
    """Follows Settings › General › Appearance (light/dark) and Accent color."""
    try:
        from p4vasp.general_settings import dark_mode_active, accent
        return themed(dark_mode_active(), accent())
    except Exception:
        return themed(False)


def mix(color, other, amount):
    return tuple(a + (b - a) * amount for a, b in zip(color, other))


def shade(color, amount):
    """amount > 0 lightens toward white, < 0 darkens toward black."""
    color = tuple(color[:3])
    return mix(color, (1., 1., 1.), amount) if amount >= 0 else mix(color, (0., 0., 0.), -amount)
