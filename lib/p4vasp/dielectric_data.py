"""Dielectric functions for V2 分析 · 介电函数, without GTK.

Same source as the 1.x Dielectric function applet: every <dielectricfunction>
of vasprun.xml (SystemPM DIELECTRIC_FUNCTIONS and _COMMENTS), its real and
imaginary arrays with the fields energy, xx, yy, zz, xy, yz, zx.
"""

from p4vasp.i18n import tr
COMPONENTS = ('xx', 'yy', 'zz', 'xy', 'yz', 'zx')


def _columns(array):
    fields = list(array.field)
    rows = [list(array[i]) for i in range(len(array))]
    return {name: [float(row[j]) for row in rows] for j, name in enumerate(fields)}


def read(system):
    """[dict(title, real={field: values}, imag={field: values})] from a SystemPM (worker thread)."""
    functions = system.DIELECTRIC_FUNCTIONS or []
    comments = system.DIELECTRIC_FUNCTIONS_COMMENTS or []
    result = []
    for index, (imag, real) in enumerate(functions):
        comment = comments[index].strip() if index < len(comments) and comments[index] else ''
        result.append(dict(title=comment or tr('Dielectric function %d') % (index+1), real=_columns(real), imag=_columns(imag)))
    if not result:
        raise ValueError(tr('This vasprun.xml has no dielectric function (needs LOPTICS = .TRUE. or a linear-response calculation).'))
    for function in result:
        for part in ('real', 'imag'):
            if 'energy' not in function[part]:
                raise ValueError(tr('%s has no energy column.') % function['title'])
    return result


def static(function):
    """{component: ε₁ at the lowest energy} — the static (ω→0) real part, when the grid starts at 0."""
    real = function['real']
    return {c: real[c][0] for c in COMPONENTS if real.get(c)}
