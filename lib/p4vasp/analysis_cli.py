"""p4v analyze: numbers and plots from finished VASP runs, without opening the window.

    p4v analyze bands SOURCE                 band gap, VBM/CBM and their k-points (vasprun.xml)
    p4v analyze dos SOURCE [--atoms|--elements ...] [--orbitals d] [--spin both] [--emin --emax]
                                             E_F, DOS at E_F; band centre/width/filling of a selection
    p4v analyze workfunction LOCPOT [--axis Z] vacuum level, E_F and work function
    p4v analyze convergence SOURCE [--atoms]  energy and force per ionic step, convergence vs EDIFFG
    p4v analyze vibrations OUTCAR            frequencies, imaginary modes, zero-point energy
    p4v analyze thermo OUTCAR --model harmonic|gas --temperature T [...]
    p4v analyze plot dos|bands|convergence|workfunction SOURCE -o NEW.png [...]

SOURCE is vasprun.xml (or the folder holding it).  Add --json for one JSON object (schema
p4vasp-cli/1).  Definitions follow the window: band centre from the DOS page (pymatgen, in the
science environment), vacuum level = maximum of the plane-averaged LOCPOT (Analysis › Local
potential), forces as in Convergence.  Vibrations and thermochemistry use the vibration worker
(ASE).  Plots never replace an existing file.
"""
import argparse
import json
import math
from pathlib import Path
import re
import subprocess
import sys

EV_PER_CM1 = 1.239841984e-4
KINDS = ('bands', 'dos', 'workfunction', 'convergence', 'vibrations', 'thermo', 'plot')


class AnalysisError(Exception):
    pass


def vasprun_path(source):
    path = Path(source)
    if path.is_dir():
        path = path/'vasprun.xml'
    if not path.is_file():
        raise AnalysisError('%s not found.' % path)
    if path.suffix.lower() != '.xml':
        raise AnalysisError('Expected vasprun.xml or a folder holding it.')
    return path


def load(source):
    from p4vasp import vasprun_light
    path = vasprun_path(source)
    try:
        return path, vasprun_light.read(path)
    except Exception as error:  # truncated or invalid XML
        raise AnalysisError('Cannot read %s: %s' % (path, error)) from None


# bands ---------------------------------------------------------------------------
def bands(args):
    from p4vasp.vasprun_light import band_edges
    path, data = load(args.source)
    try:
        result = band_edges(data)
    except ValueError as error:
        raise AnalysisError(str(error)) from None
    eig = data['eigenvalues']
    result.update(source=str(path.resolve()), efermi_eV=data['efermi'], ispin=len(eig), nkpoints=len(eig[0]),
                  nbands=len(eig[0][0]) if eig[0] else 0,
                  definition='Occupation > 1e-8 counts as occupied (as pymatgen); gap = CBM - VBM over all spins.')
    warnings = []
    if result.get('metal'):
        warnings.append('No gap: occupied and empty states overlap (metal or smearing).')
    if data['weights'] and any(w == 0 for w in data['weights']) and any(w > 0 for w in data['weights']):
        warnings.append('Zero-weight k-points present (hybrid band run); the gap uses all k-points.')
    return result, warnings, ()


# dos -----------------------------------------------------------------------------
def _interp(xs, ys, x):
    for i in range(1, len(xs)):
        if xs[i-1] <= x <= xs[i]:
            t = 0 if xs[i] == xs[i-1] else (x-xs[i-1])/(xs[i]-xs[i-1])
            return ys[i-1]+t*(ys[i]-ys[i-1])
    return None


def dos_source(source):
    """vasprun.xml or DOSCAR (a folder: its vasprun.xml, else its DOSCAR)."""
    path = Path(source)
    if path.is_dir():
        path = path/'vasprun.xml' if (path/'vasprun.xml').is_file() else path/'DOSCAR'
    if not path.is_file():
        raise AnalysisError('%s not found.' % path)
    return path


def dos(args):
    path = dos_source(args.source)
    if path.name.upper() == 'DOSCAR':
        from p4vasp.dos_data import read_doscar
        doscar = read_doscar(path)
        efermi = doscar['efermi']
        total = [[[e, v] for e, v in zip(doscar['energies'], channel)] for channel in doscar['total']]
        data = dict(dos=dict(partial=doscar['projected'] or None), species=[])
    else:
        path, data = load(path)
        total = (data['dos'] or {}).get('total')
        if not total:
            raise AnalysisError('vasprun.xml has no DOS.')
        efermi = data['dos'].get('efermi', data['efermi'])
    at_fermi = {}
    for s, rows in enumerate(total):
        at_fermi[('up', 'down')[s] if len(total) > 1 else 'total'] = _interp([r[0] for r in rows], [r[1] for r in rows], efermi)
    result = dict(source=str(path.resolve()), efermi_eV=efermi, ispin=len(total), points=len(total[0]),
                  energy_range_eV=[total[0][0][0]-efermi, total[0][-1][0]-efermi],
                  dos_at_fermi_states_per_eV=at_fermi, projected=bool(data['dos'].get('partial')),
                  species=sorted(set(data['species'])))
    warnings = []
    if args.atoms or args.elements:
        from p4vasp.dos_selection import parse_atoms, parse_orbitals
        from p4vasp.dos_analysis import worker_command
        from p4vasp.model_worker import launch_options
        request = dict(path=str(path.resolve()), orbital=','.join(parse_orbitals(args.orbitals)), spin=args.spin,
                       emin=args.emin, emax=args.emax)
        if args.atoms:
            request['atoms'] = parse_atoms(args.atoms)
        else:
            request['elements'] = [e for e in re.split(r'[\s,]+', args.elements) if e]
        try:
            command = worker_command()
        except RuntimeError as error:
            raise AnalysisError(str(error)) from None
        run = subprocess.run(command, input=json.dumps(request), text=True, encoding='utf-8', capture_output=True,
                             timeout=300, **launch_options(command))
        try:
            response = json.loads(run.stdout)
        except ValueError:
            raise AnalysisError('DOS worker failed to start. ' + run.stderr[-400:]) from None
        if run.returncode or not response.get('ok'):
            raise AnalysisError(response.get('error', 'DOS analysis failed.'))
        band = response['result']
        result['selection'] = dict(atoms=args.atoms, elements=args.elements, orbitals=args.orbitals, spin=args.spin,
                                   emin_eV=band.get('emin'), emax_eV=band.get('emax'),
                                   properties=[dict(name=n, value=v, unit=u) for n, v, u in band['rows']],
                                   normalization=band.get('normalization'), notes=band.get('notes', []))
    return result, warnings, ()


# work function -------------------------------------------------------------------
def workfunction(args):
    from p4vasp import locpot_data
    path = Path(args.source)
    if path.is_dir():
        path = path/'LOCPOT'
    if not path.is_file():
        raise AnalysisError('%s not found.' % path)
    try:
        data = locpot_data.read(str(path))
    except (ValueError, OSError) as error:
        raise AnalysisError(str(error)) from None
    axis = args.axis.upper()
    level, position = locpot_data.vacuum(data, axis)
    average = data['planes'][axis][1]
    efermi, source = locpot_data.fermi_level(str(path.parent))
    result = dict(source=str(path.resolve()), axis=axis, vacuum_level_eV=level, vacuum_position_A=position,
                  efermi_eV=efermi, efermi_source=source,
                  work_function_eV=None if efermi is None else level-efermi,
                  plane_average_at_cell_edges_eV=[average[0], average[-1]],
                  definition='Vacuum level = maximum of the plane-averaged LOCPOT along the axis (as Analysis › Local potential).')
    warnings = []
    if efermi is None:
        warnings.append('No Fermi level: put vasprun.xml or OUTCAR of the same run beside LOCPOT.')
    if abs(average[0]-average[-1]) > 0.1 and abs(max(average)-max(average[0], average[-1])) < 0.1:
        warnings.append('The two vacuum sides differ by %.2f eV (dipole correction or asymmetric slab); '
                        'the reported level is the higher side.' % abs(average[0]-average[-1]))
    return result, warnings, ()


# convergence ---------------------------------------------------------------------
def ediffg(folder):
    incar = Path(folder)/'INCAR'
    if not incar.is_file():
        return None
    text = re.sub(r'[!#][^\n]*', '', incar.read_text(errors='replace'))
    match = re.search(r'\bEDIFFG\s*=\s*([-+0-9.eEdD]+)', text, re.I)
    return float(match.group(1).replace('d', 'e').replace('D', 'e')) if match else None


def free_force_norms(forces, selective):
    norms = []
    for i, force in enumerate(forces):
        flags = selective[i] if selective and i < len(selective) else (True, True, True)
        norms.append(math.sqrt(sum(force[k]**2 for k in range(3) if flags[k])))
    return norms


def convergence(args):
    from p4vasp.convergence_data import atom_forces
    path, data = load(args.source)
    energies, forces, selective = data['energies'], data['forces'], data['selective']
    if not energies:
        raise AnalysisError('No ionic-step energies in %s.' % path)
    atoms = None
    if args.atoms:
        from p4vasp.dos_selection import parse_atoms
        atoms = [i-1 for i in parse_atoms(args.atoms)] or None
    rows = []
    for step, energy in enumerate(energies):
        f = forces[step] if step < len(forces) else None
        row = dict(step=step+1, energy_eV=energy)
        if f:
            row['max_force_eV_per_A'] = max(math.sqrt(sum(c*c for c in v)) for v in f)
            row['max_free_force_eV_per_A'] = max(free_force_norms(f, selective)) if f else None
        rows.append(row)
    result = dict(source=str(path.resolve()), steps=len(energies), final_energy_eV=energies[-1],
                  last_change_eV=energies[-1]-energies[-2] if len(energies) > 1 else None,
                  final_max_force_eV_per_A=rows[-1].get('max_force_eV_per_A'),
                  final_max_free_force_eV_per_A=rows[-1].get('max_free_force_eV_per_A'),
                  fixed_atoms=sum(1 for flags in selective if not any(flags)) if selective else 0)
    if atoms:
        chosen = atom_forces(dict(forces=forces), atoms)
        result['selected_atoms'] = dict(atoms=args.atoms, final_average_eV_per_A=chosen[-1][1] if chosen else None,
                                        final_max_eV_per_A=chosen[-1][2] if chosen else None)
    criterion = ediffg(path.parent)
    result['EDIFFG'] = criterion
    if criterion is not None and criterion < 0 and result['final_max_free_force_eV_per_A'] is not None:
        result['converged'] = result['final_max_free_force_eV_per_A'] <= abs(criterion)
        result['criterion'] = 'max force on free coordinates <= |EDIFFG| = %g eV/Å' % abs(criterion)
    elif criterion is not None and criterion > 0 and result['last_change_eV'] is not None:
        result['converged'] = abs(result['last_change_eV']) <= criterion
        result['criterion'] = 'last energy change <= EDIFFG = %g eV' % criterion
    else:
        result['converged'] = None
        result['criterion'] = 'EDIFFG not found in INCAR beside vasprun.xml'
    result['last_steps'] = rows[-30:]
    return result, [], ()


# vibrations ----------------------------------------------------------------------
def vibration_worker(request):
    from p4vasp import vibrations
    from p4vasp.model_worker import launch_options
    command = vibrations.worker_command()
    run = subprocess.run(command, input=json.dumps(request), capture_output=True, text=True, encoding='utf-8',
                         timeout=180, **launch_options(command))
    try:
        response = json.loads(run.stdout)
    except ValueError:
        raise AnalysisError('Cannot start the vibration worker (ASE). Run bash install/install-science.sh. '
                            + run.stderr[-300:]) from None
    if run.returncode or not response.get('ok'):
        raise AnalysisError(response.get('error', 'Vibration analysis failed.'))
    return response['result']


def outcar_path(source):
    path = Path(source)
    if path.is_dir():
        path = path/'OUTCAR'
    if not path.is_file():
        raise AnalysisError('%s not found.' % path)
    return path


def vibrations(args):
    path = outcar_path(args.source)
    data = vibration_worker(dict(action='read', path=str(path.resolve())))
    modes = data['modes']
    real = [m for m in modes if not m['imaginary'] and m['cm1'] > 0]
    result = dict(source=str(path.resolve()), atoms=len(data['symbols']), modes=len(modes),
                  imaginary_modes=[dict(index=m['index'], cm1=m['cm1']) for m in modes if m['imaginary']],
                  zero_point_energy_eV=sum(m['cm1'] for m in real)*EV_PER_CM1/2,
                  electronic_energy_eV=data.get('electronic_energy_eV'),
                  frequencies_cm1=[(-1 if m['imaginary'] else 1)*m['cm1'] for m in modes],
                  note='Imaginary modes are listed as negative numbers. ZPE = sum of hν/2 over real modes.')
    return result, data.get('warnings', []), ()


def thermo(args):
    from p4vasp.vibrations import gas_mode_count
    path = outcar_path(args.source)
    data = vibration_worker(dict(action='read', path=str(path.resolve())))
    modes = data['modes']
    real = [i for i, m in enumerate(modes) if not m['imaginary'] and m['cm1'] > 0]
    request = dict(action='thermo', data=data, model=args.model, temperature=args.temperature,
                   confirm_exclusions=True, state='minimum')
    warnings = []
    if args.model == 'gas':
        if not args.geometry:
            raise AnalysisError('--geometry (monatomic, linear or nonlinear) is needed for the ideal gas.')
        expected = gas_mode_count(data, args.geometry)
        selected = sorted(real, key=lambda i: modes[i]['cm1'], reverse=True)[:expected]
        if len(selected) < expected:
            raise AnalysisError('Only %d real modes for %d molecular vibrations.' % (len(selected), expected))
        if len(real) > expected:
            warnings.append('Lowest %d real modes treated as translations/rotations and excluded.' % (len(real)-expected))
        request.update(pressure=args.pressure, geometry=args.geometry, spin=args.spin, symmetry=args.symmetry,
                       selected=sorted(selected))
    else:
        request['selected'] = real
    if args.energy is not None:
        request.update(energy=args.energy, energy_source='given')
    elif args.outcar_energy and data.get('electronic_energy_eV') is not None:
        request.update(energy=data['electronic_energy_eV'], energy_source=data.get('electronic_energy_source'))
    result = vibration_worker(request)
    result['source'] = str(path.resolve())
    result.pop('request_settings', None)
    return result, warnings + result.get('warnings', []), ()


# plots ---------------------------------------------------------------------------
def kpoints_labels(folder):
    """(points per segment, [(start label, end label)]) of a line-mode KPOINTS, or None."""
    path = Path(folder)/'KPOINTS'
    if not path.is_file():
        return None
    lines = path.read_text(errors='replace').splitlines()
    if len(lines) < 5 or not lines[2].strip().lower().startswith('l'):
        return None
    try:
        per = int(lines[1].split()[0])
    except (ValueError, IndexError):
        return None
    points = []
    for line in lines[4:]:
        if not line.strip():
            continue
        parts = line.split('!')
        tokens = parts[0].split()
        label = parts[1].strip() if len(parts) > 1 else (tokens[3] if len(tokens) > 3 else '')
        label = {'G': 'Γ', 'GAMMA': 'Γ', '\\GAMMA': 'Γ'}.get(label.upper(), label)
        points.append(label)
    return per, [(points[i], points[i+1]) for i in range(0, len(points)-1, 2)]


def band_panel(data, folder, emin, emax):
    from p4vasp.vasprun_light import kpath_distance
    eig, efermi = data['eigenvalues'], data['efermi'] or 0.0
    if not eig:
        raise AnalysisError('vasprun.xml has no eigenvalues.')
    weights = data['weights']
    indices = list(range(len(eig[0])))
    if weights and any(w == 0 for w in weights) and any(w > 0 for w in weights):
        indices = [i for i, w in enumerate(weights) if w == 0]
    labels = kpoints_labels(folder)
    kpoints = [data['kpoints'][i] for i in indices]
    xticks, warnings = [], []
    if labels and labels[0]*len(labels[1]) == len(indices):
        per, segments = labels
        rec = data['rec_basis'] or [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        cart = [[sum(k[j]*rec[j][c] for j in range(3)) for c in range(3)] for k in kpoints]
        x, total = [], 0.0
        for i in range(len(cart)):
            if i % per:
                total += sum((cart[i][c]-cart[i-1][c])**2 for c in range(3))**.5
            x.append(total)
        names = []
        for n, (start, end) in enumerate(segments):
            if n == 0:
                names.append((x[0], start))
            elif names[-1][1] != start:
                names[-1] = (names[-1][0], names[-1][1]+'|'+start)
            names.append((x[(n+1)*per-1], end))
        xticks = names
    else:
        x = kpath_distance(data, indices)
        warnings.append('KPOINTS is not a matching line-mode file; x is the distance along the listed k-points.')
    series = []
    for s, spin in enumerate(eig):
        for band in range(len(spin[0])):
            series.append(dict(x=x, y=[spin[k][band][0]-efermi for k in indices],
                               color=(0.12, 0.40, 0.75) if s == 0 else (0.85, 0.33, 0.10), dashed=s == 1, width=1.3))
    if len(eig) > 1:
        series[0]['label'] = 'spin up'
        series[len(eig[0][0])]['label'] = 'spin down'
    panel = dict(series=series, xlim=(x[0], x[-1]), ylim=(emin, emax), ylabel='E − E_F (eV)', xlabel='k',
                 hlines=[(0.0, 'E_F')], xticks=xticks or [])
    return panel, warnings


def dos_panel(data, emin, emax, orbitals):
    dos_data = data['dos'] or {}
    total, efermi = dos_data.get('total'), dos_data.get('efermi', data['efermi']) or 0.0
    if not total:
        raise AnalysisError('vasprun.xml has no DOS.')
    if orbitals not in (None, 'all', 's', 'p', 'd', 'f'):
        raise AnalysisError('--orbitals for plots is s, p, d or f.')
    series = []
    sign = (1, -1)
    for s, rows in enumerate(total):
        series.append(dict(x=[r[0]-efermi for r in rows], y=[sign[s]*r[1] for r in rows], color=(0, 0, 0),
                           label='total' if s == 0 else None, width=1.4))
    partial, fields = dos_data.get('partial'), dos_data.get('fields') or []
    if partial and data['species']:
        def shell(field):  # vasprun names: s, py, pz, px, dxy, dyz, dz2, dxz, x2-y2 (or dx2), f...
            return 'd' if field.startswith('x2') else field[:1]
        wanted = [i for i, f in enumerate(fields) if i and (orbitals in (None, 'all') or shell(f) == orbitals)]
        for n, element in enumerate(sorted(set(data['species']), key=data['species'].index)):
            ions = [i for i, e in enumerate(data['species']) if e == element]
            for s in range(len(partial[0])):
                energies = [r[0]-efermi for r in partial[ions[0]][s]]
                values = [sign[s]*sum(partial[i][s][p][c] for i in ions for c in wanted) for p in range(len(energies))]
                label = element + ('' if orbitals in (None, 'all') else ' ' + orbitals) if s == 0 else None
                from p4vasp.plot_png import COLORS
                series.append(dict(x=energies, y=values, label=label, color=COLORS[n % len(COLORS)]))
    inside = [abs(y) for sr in series for x, y in zip(sr['x'], sr['y']) if emin <= x <= emax]
    top = max(inside or [1.0])*1.05
    return dict(series=series, xlim=(emin, emax), ylim=(-top if len(total) > 1 else 0, top),
                xlabel='E − E_F (eV)', ylabel='DOS (states/eV)', vlines=[(0.0, 'E_F')], legend_outside=True)


def convergence_panels(data):
    energies, forces = data['energies'], data['forces']
    if not energies:
        raise AnalysisError('No ionic-step energies.')
    steps = list(range(1, len(energies)+1))
    panels = [dict(series=[dict(x=steps, y=energies, markers=len(steps) < 60)], ylabel='Energy (eV)', xlabel='ionic step',
                   integer_x=True)]
    maxima = [max(math.sqrt(sum(c*c for c in v)) for v in f) if f else None for f in forces[:len(steps)]]
    free = [max(free_force_norms(f, data['selective'])) if f else None for f in forces[:len(steps)]]
    if any(m is not None for m in maxima):
        series = [dict(x=steps, y=maxima, label='max |F|', markers=len(steps) < 60)]
        if data['selective']:
            series.append(dict(x=steps, y=free, label='max |F| (free)', dashed=True))
        panels.append(dict(series=series, ylabel='Force (eV/Å)', xlabel='ionic step', integer_x=True))
    return panels


def plot(args):
    from p4vasp import plot_png
    output = Path(args.output)
    if output.suffix.lower() != '.png':
        raise AnalysisError('The output must end in .png.')
    if output.exists():
        raise AnalysisError('%s already exists; choose a new name.' % output)
    warnings = []
    size = (args.width, args.height)
    if args.what == 'workfunction':
        result, warnings, _ = workfunction(args)
        from p4vasp import locpot_data
        path = Path(result['source'])
        data = locpot_data.read(str(path))
        axis = result['axis']
        x = locpot_data.positions(data, axis)
        hlines = [(result['vacuum_level_eV'], 'vacuum %.3f eV' % result['vacuum_level_eV'])]
        if result['efermi_eV'] is not None:
            hlines.append((result['efermi_eV'], 'E_F %.3f eV' % result['efermi_eV']))
        panels = [dict(series=[dict(x=x, y=data['planes'][axis][1])], hlines=hlines,
                       xlabel='position along %s (Å)' % axis, ylabel='plane-averaged potential (eV)')]
        title = args.title or ('Work function %.3f eV' % result['work_function_eV'] if result['work_function_eV'] is not None
                               else 'Local potential')
    else:
        path, data = load(args.source)
        if args.what == 'bands':
            panel, warnings = band_panel(data, path.parent, args.emin if args.emin is not None else -4,
                                         args.emax if args.emax is not None else 4)
            panels, title = [panel], args.title or 'Band structure'
        elif args.what == 'dos':
            panels = [dos_panel(data, args.emin if args.emin is not None else -10,
                                args.emax if args.emax is not None else 5, args.orbitals)]
            title = args.title or 'Density of states'
        else:
            panels, title = convergence_panels(data), args.title or 'Convergence'
    try:
        written = plot_png.render(output, panels, size=size, title=title)
    except FileExistsError:
        raise AnalysisError('%s already exists; choose a new name.' % output) from None
    return dict(plot=args.what, source=str(Path(args.source).resolve()), png=str(written), size=list(size)), warnings, (written,)


def parser():
    p = argparse.ArgumentParser(prog='p4v analyze', description=__doc__.split('\n\n')[0])
    sub = p.add_subparsers(dest='kind', required=True)

    def add(name, help, source_help='vasprun.xml or its folder'):
        s = sub.add_parser(name, help=help)
        s.add_argument('source', help=source_help)
        s.add_argument('--json', action='store_true', help='one JSON object (schema p4vasp-cli/1)')
        return s
    add('bands', 'band gap, VBM and CBM')
    s = add('dos', 'Fermi level, DOS at E_F; band centre of a selection', 'vasprun.xml, DOSCAR (with POSCAR) or folder')
    s.add_argument('--atoms', help='1-based atom numbers/ranges, e.g. 1-4,9')
    s.add_argument('--elements', help='element symbols, e.g. Pt or Pt,Ni (instead of --atoms)')
    s.add_argument('--orbitals', default='d', help='s, p, d, f or components (default d)')
    s.add_argument('--spin', default='both', choices=('both', 'up', 'down'))
    s.add_argument('--emin', type=float, help='lower energy limit relative to E_F (default: full range)')
    s.add_argument('--emax', type=float, help='upper energy limit relative to E_F (default: full range)')
    s = add('workfunction', 'work function from LOCPOT', 'LOCPOT or its folder')
    s.add_argument('--axis', default='Z', choices=('X', 'Y', 'Z', 'x', 'y', 'z'))
    s = add('convergence', 'energy and forces per ionic step')
    s.add_argument('--atoms', help='also report the force on these 1-based atoms')
    add('vibrations', 'frequencies and zero-point energy', 'OUTCAR of a frequency run, or its folder')
    s = add('thermo', 'harmonic or ideal-gas thermochemistry', 'OUTCAR of a frequency run, or its folder')
    s.add_argument('--model', required=True, choices=('harmonic', 'gas'))
    s.add_argument('--temperature', type=float, required=True, help='K')
    s.add_argument('--pressure', type=float, default=101325., help='Pa, ideal gas only (default 101325)')
    s.add_argument('--geometry', choices=('monatomic', 'linear', 'nonlinear'), help='ideal gas only')
    s.add_argument('--spin', type=float, default=0., help='total spin S, ideal gas only (default 0)')
    s.add_argument('--symmetry', type=int, default=1, help='rotational symmetry number, ideal gas only')
    s.add_argument('--energy', type=float, help='electronic energy in eV to add')
    s.add_argument('--outcar-energy', action='store_true', help='add the electronic energy read from OUTCAR')
    s = sub.add_parser('plot', help='save a plot as a new PNG')
    s.add_argument('what', choices=('dos', 'bands', 'convergence', 'workfunction'))
    s.add_argument('source', help='vasprun.xml or folder; LOCPOT for workfunction')
    s.add_argument('-o', '--output', required=True, help='new .png file')
    s.add_argument('--emin', type=float, help='energy window relative to E_F (dos: -10, bands: -4)')
    s.add_argument('--emax', type=float, help='(dos: 5, bands: 4)')
    s.add_argument('--orbitals', help='dos: project only s, p, d or f per element (default all)')
    s.add_argument('--axis', default='Z', choices=('X', 'Y', 'Z', 'x', 'y', 'z'))
    s.add_argument('--width', type=int, default=1000)
    s.add_argument('--height', type=int, default=700)
    s.add_argument('--title')
    s.add_argument('--json', action='store_true')
    return p


def main(argv=None):
    args = parser().parse_args(argv)
    command = 'analyze ' + (args.kind if args.kind != 'plot' else 'plot ' + args.what)
    run = dict(bands=bands, dos=dos, workfunction=workfunction, convergence=convergence,
               vibrations=vibrations, thermo=thermo, plot=plot)[args.kind]
    if args.kind == 'plot' and not (200 <= args.width <= 4000 and 200 <= args.height <= 4000):
        return _fail(args, command, 'Width and height must be between 200 and 4000 pixels.')
    try:
        result, warnings, files = run(args)
    except (AnalysisError, ValueError, OSError, RuntimeError, subprocess.TimeoutExpired) as error:
        return _fail(args, command, error)
    if args.json:
        from p4vasp.cli_json import emit
        emit(command, result, files=files, warnings=warnings)
    else:
        print(json.dumps(result, indent=1, ensure_ascii=False, default=str))
        for warning in warnings:
            print('Warning: ' + warning, file=sys.stderr)
    return 0


def _fail(args, command, error):
    if getattr(args, 'json', False):
        from p4vasp.cli_json import emit
        emit(command, error=error)
    else:
        print('p4v %s: %s' % (command, error), file=sys.stderr)
    return 1
