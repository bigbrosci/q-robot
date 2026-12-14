"""Velocity autocorrelation and its spectrum for V2 分析 · VAC, without GTK.

Same definitions as the 1.x VAC applet (VACApplet): positions of every ionic
step of vasprun.xml (after skipping the first steps), velocities as central
differences x[i+1] − x[i−1] (Cartesian), VAC(i) = mean over atoms of
cos∠(v_0, v_i) (atoms with zero velocity add nothing but still count, so only
the chosen atoms move when a selection is used), normalised to VAC(0) = 1;
spectrum = |FFT(window·VAC)| with the rectangular, Bartlett, Hann or Welch
window, optionally Savitzky–Golay smoothed, at ν_i = i/(N·c·Δt) (cm⁻¹, Δt =
POTIM fs) with intensity 2/W·|F|·0.7, W = N·Σ Welch weights.
New in V2 (switchable, on by default): differences of fractional coordinates
are taken to the nearest image, so an atom leaving the cell through one face and
coming back through the other does not give a false velocity spike (1.x uses
the wrapped positions as they are).
"""
import math
from p4vasp.i18n import tr

WINDOWS = (('rect', tr('Rectangular (no window)')), ('bartlett', 'Bartlett'), ('hann', 'Hann'), ('welch', 'Welch'))
LIGHT = 2.997925e10  # cm/s


def read(system, skip=0):
    """dict(lattices [steps, 3, 3] Å, fractional [steps, atoms, 3], potim fs or None, symbols)."""
    import numpy as np
    sequence = system.STRUCTURE_SEQUENCE_L
    if sequence is None or len(sequence) == 0:
        raise ValueError(tr('This vasprun.xml has no ionic-step structures.'))
    count = len(sequence)
    if skip >= count-2:
        raise ValueError(tr('%d steps in total; after skipping %d there are too few to compute velocities (at least 3 must remain).') % (count, skip))
    lattices, fractional = [], []
    for index in range(skip, count):
        structure = sequence[index]
        structure.correctScaling()
        structure.setDirect()
        lattices.append([[float(v) for v in vector] for vector in structure.basis])
        fractional.append([[float(v) for v in atom] for atom in structure])
    try:
        potim = float(system.PARAMETERS['POTIM'])
    except Exception:
        potim = None
    try:
        first = system.INITIAL_STRUCTURE
        symbols = [str(first.getRecordForAtom(i)['element']).strip() for i in range(len(first))]
    except Exception:
        symbols = []
    return dict(lattices=np.array(lattices), fractional=np.array(fractional), potim=potim, symbols=symbols,
                steps=count, skip=skip)


def velocities(data, atoms=None, unwrap=True):
    """Central differences x[i+1] − x[i−1] in Å (per two steps), only for atoms (None = all)."""
    import numpy as np
    fractional = data['fractional']
    difference = fractional[2:]-fractional[:-2]
    if unwrap:
        difference = difference-np.round(difference)
    result = np.einsum('sak,skj->saj', difference, data['lattices'][1:-1])
    if atoms is not None:
        mask = np.zeros(result.shape[1], dtype=bool)
        mask[[i for i in atoms if 0 <= i < len(mask)]] = True
        result[:, ~mask] = 0.  # 1.x zeroes the other atoms' positions, so their velocities vanish
    return result


def vac(v):
    """1.x give_vac: mean over atoms of cos∠(v_0, v_i), divided by its value at i = 0."""
    import numpy as np
    norms = np.linalg.norm(v, axis=2)
    dots = np.einsum('aj,saj->sa', v[0], v)
    with np.errstate(divide='ignore', invalid='ignore'):
        cosines = np.where((norms[0][None, :] > 0) & (norms > 0), dots/(norms[0][None, :]*norms), 0.)
    result = cosines.sum(axis=1)/v.shape[1]
    if result[0] == 0:
        raise ValueError(tr('The chosen atoms have no velocity at the first step.'))
    return result/result[0]


def window(n, kind):
    """1.x window_function."""
    import numpy as np
    j = np.arange(n)
    if kind == 'bartlett':
        return 1-np.abs((j-0.5*n)/(0.5*n))
    if kind == 'hann':
        return 0.5*(1-np.cos(2*np.pi*j/n))
    if kind == 'welch':
        return 1-((j-0.5*n)/(0.5*n))**2
    return np.ones(n)


def savitzky_golay(values, left, right, terms):
    """1.x savitzky_golay_filter: least-squares polynomial (terms coefficients) over a moving window."""
    import numpy as np
    if min(left, right, terms) < 0:
        raise ValueError(tr('The smoothing widths and term count cannot be negative.'))
    if terms == 0:
        return list(values)
    values = list(values)
    result = []
    for index in range(len(values)):
        start, stop = max(0, index-left), min(len(values), index+right+1)
        part = np.array(values[start:stop], dtype=float)
        order = min(terms, len(part))
        design = np.array([[i**j for j in range(order)] for i in range(len(part))], dtype=float)
        coefficients = np.linalg.inv(design.T @ design) @ design.T @ part
        result.append(float(coefficients @ design[index-start]))
    return result


def spectrum(values, potim, kind='rect', smoothing=None):
    """(wavenumbers cm⁻¹, intensities) of the first half of |FFT|, scaled as 1.x."""
    import numpy as np
    values = np.asarray(values, dtype=float)
    n = len(values)
    if n < 2:
        raise ValueError(tr('At least two VAC points are needed for the Fourier transform.'))
    amplitude = np.abs(np.fft.fft(values*window(n, kind)))
    if smoothing is not None:
        amplitude = np.array(savitzky_golay(amplitude, *smoothing))
    weight = float(window(n, 'welch').sum())*n
    step = (potim or 1.)*1e-15
    half = n//2
    wavenumbers = [i/float(n)/LIGHT/step for i in range(half)]
    return wavenumbers, list(2/weight*amplitude[:half]*0.7)
