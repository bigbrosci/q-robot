"""Check one VASP run folder for the AI assistant: finished or not, why it stopped, what went wrong.

Standard library only (no GTK, no numpy), so V1 and V2 call the same code.  Files are read
line by line, so a multi-gigabyte OUTCAR costs time but not memory.  POTCAR is never read.

``check(folder, directory)`` returns a dict the model gets as JSON:
status, ionic and electronic steps (and the steps that hit NELM), last energies, the largest
force of the last step against EDIFFG, VASP error messages found in OUTCAR and the job's
output logs (each with a short hint), and, for an NEB folder, one line per image.
"""
import fnmatch
import os
from pathlib import Path
import re

# Message seen in OUTCAR or the job's output log -> (short name, what usually helps).
# Order matters only for reading; every pattern is searched.
KNOWN_ERRORS = (
    ('ZBRENT: fatal error', 'ZBRENT',
     'The ionic optimizer could not bracket the minimum. Restart from CONTCAR; near the minimum use '
     'IBRION = 1 (or 3) with a smaller POTIM, and tighten EDIFF (1E-6).'),
    ("ZBRENT: can't locate minimum", 'ZBRENT',
     'Same as above: restart from CONTCAR with IBRION = 1 and a smaller POTIM, and a tighter EDIFF.'),
    ('Error EDDDAV', 'EDDDAV',
     'The Davidson solver failed. Try ALGO = Normal or All, restart without WAVECAR, and check the '
     'structure for atoms that are too close.'),
    ('EDDRMM: call to ZHEGV failed', 'EDDRMM',
     'The RMM-DIIS solver failed. Use ALGO = Normal (or Fast) instead of VeryFast/RMM-DIIS.'),
    ('Sub-Space-Matrix is not hermitian', 'Sub-Space-Matrix',
     'Unstable electronic minimization. Use ALGO = Normal, or a smaller POTIM if it appears during relaxation.'),
    ('ZPOTRF', 'ZPOTRF',
     'Cholesky decomposition failed. Restart without WAVECAR, try ALGO = Normal or All, check for overlapping atoms.'),
    ('BRMIX: very serious problems', 'BRMIX',
     'Charge mixing failed, often after a change of the cell or symmetry. Restart without CHGCAR/WAVECAR; '
     'try ISYM = 0 or lower AMIX/BMIX.'),
    ('internal error in subroutine IBZKPT', 'IBZKPT',
     'The k-point mesh does not fit the symmetry. Use a Gamma-centred mesh or ISYM = 0.'),
    ('internal error in subroutine SGRCON', 'SGRCON',
     'Symmetry problem. Set SYMPREC (e.g. 1E-4) or ISYM = 0.'),
    ('internal error in subroutine PRICEL', 'PRICEL',
     'VASP found a more primitive cell. Set SYMPREC or ISYM = 0, or use the primitive cell.'),
    ('Inconsistent Bravais lattice', 'Bravais lattice',
     'Symmetry detection disagrees with the cell. Set SYMPREC (e.g. 1E-4) or ISYM = 0.'),
    ('POSMAP internal error', 'POSMAP',
     'Symmetry-equivalent atom not found. Set SYMPREC or ISYM = 0.'),
    ('RSPHER: internal ERROR', 'RSPHER',
     'Real-space projection problem. Set LREAL = .FALSE. (or Auto).'),
    ('REAL_OPTLAY', 'REAL_OPTLAY',
     'Real-space projection problem. Set LREAL = .FALSE. or Auto.'),
    ('The distance between some ions is very small', 'ions too close',
     'Two or more atoms are almost on top of each other. Check POSCAR/CONTCAR (lattice scale, units, duplicates).'),
    ('supplied exchange-correlation table is too small', 'FEXCP/FEXCF',
     'Atoms are far too close or the structure exploded. Check the structure.'),
    ('TOO FEW BANDS', 'too few bands',
     'Increase NBANDS.'),
    ('highest band is occupied at some k-points', 'highest band occupied',
     'Increase NBANDS.'),
    ('dimensions on the CHGCAR file are different', 'CHGCAR mismatch',
     'The old CHGCAR does not fit this run. Delete it or set ICHARG = 2.'),
    ('dimensions on the WAVECAR file are different', 'WAVECAR mismatch',
     'The old WAVECAR does not fit this run. Delete it or set ISTART = 0.'),
    ('DUE TO TIME LIMIT', 'time limit',
     'The job ran out of wall time. Copy CONTCAR to POSCAR and restart, or ask for more time.'),
    ('oom-kill', 'out of memory',
     'The job ran out of memory. Use more nodes or memory, set KPAR/NCORE sensibly, or lower ENCUT/k-points.'),
    ('Out Of Memory', 'out of memory',
     'The job ran out of memory. Use more nodes or memory, or reduce the size of the run.'),
    ('SIGSEGV', 'segmentation fault',
     'VASP crashed. Often memory or stack size: run "ulimit -s unlimited" in the job script, check NCORE/KPAR.'),
    ('segmentation fault', 'segmentation fault',
     'VASP crashed. Often memory or stack size: run "ulimit -s unlimited" in the job script, check NCORE/KPAR.'),
)
# Job output logs to scan beside OUTCAR (stdout and stderr of the queue system).
LOG_PATTERNS = ('vasp.out', 'vasp.log', 'out', 'OUTPUT', 'stdout', 'stderr', 'log', '*.out', '*.log',
                '*.err', 'slurm-*', '*.o[0-9]*', '*.e[0-9]*')
LOG_MAX_BYTES = 50*1024*1024
INCAR_TAGS = ('IBRION', 'NSW', 'ISIF', 'POTIM', 'EDIFF', 'EDIFFG', 'NELM', 'ENCUT', 'PREC', 'ALGO', 'ISMEAR',
              'SIGMA', 'ISPIN', 'LDAU', 'IVDW', 'LDIPOL', 'IDIPOL', 'IMAGES', 'ICHAIN', 'LCLIMB', 'NFREE')
ELECTRONIC = re.compile(r'^\s*(DAV|RMM|CG|SDA|DIA|DIIS|EDWAV|DMP|ROT)\s*:\s*(\d+)')
MAG = re.compile(r'\bmag=\s*(\S+)')


def read_incar(path):
    tags = {}
    try:
        text = path.read_text(encoding='utf-8', errors='replace')
    except OSError:
        return tags
    for line in text.splitlines():
        line = line.split('#', 1)[0].split('!', 1)[0]
        for part in line.split(';'):
            if '=' in part:
                key, value = part.split('=', 1)
                key = key.strip().upper()
                if key:
                    tags[key] = value.strip()
    return tags


def number(value, default=None):
    try:
        return float(str(value).split()[0].replace('d', 'e').replace('D', 'e'))
    except (TypeError, ValueError, IndexError):
        return default


def read_oszicar(path):
    """[(electronic steps, F, E0, mag)] per ionic step, and the electronic steps of an unfinished last step."""
    steps, count = [], 0
    try:
        handle = path.open(encoding='utf-8', errors='replace')
    except OSError:
        return None, 0
    with handle:
        for line in handle:
            if ELECTRONIC.match(line):
                count += 1
                continue
            if ' F=' in line and 'E0=' in line:
                parts = line.replace('=', ' = ').split()
                values = {}
                for i, word in enumerate(parts[:-2]):
                    if parts[i+1] == '=':
                        values[word] = parts[i+2]
                mag = MAG.search(line)
                steps.append((count, number(values.get('F')), number(values.get('E0')),
                              number(mag.group(1)) if mag else None))
                count = 0
    return steps, count


def scan_outcar(path):
    """finished, reached accuracy, last force block (max |F|), messages found, number of lines."""
    found = {}
    finished = accuracy = False
    forces, block, in_block = None, [], False
    try:
        handle = path.open(encoding='utf-8', errors='replace')
    except OSError:
        return None
    with handle:
        for line in handle:
            if in_block:
                stripped = line.strip()
                if stripped.startswith('----'):
                    if block:
                        forces, block, in_block = max(block), [], False
                    continue
                parts = stripped.split()
                if len(parts) == 6:
                    f = [number(x) for x in parts[3:]]
                    if None not in f:
                        block.append((f[0]**2+f[1]**2+f[2]**2)**0.5)
                        continue
                if block:
                    forces, block, in_block = max(block), [], False
                continue
            if 'TOTAL-FORCE' in line:
                in_block, block = True, []
                continue
            if 'General timing and accounting' in line:
                finished = True
            if 'reached required accuracy' in line:
                accuracy = True
            for pattern, name, _hint in KNOWN_ERRORS:
                if pattern in line:
                    found[name] = found.get(name, 0)+1
    return {'finished': finished, 'accuracy': accuracy, 'max_force': forces, 'messages': found}


def log_files(directory):
    rows = []
    try:
        entries = sorted(os.scandir(directory), key=lambda e: e.name)
    except OSError:
        return rows
    for entry in entries:
        if not entry.is_file() or entry.name.upper().startswith(('OUTCAR', 'POTCAR')):
            continue
        if any(fnmatch.fnmatchcase(entry.name, p) for p in LOG_PATTERNS):
            try:
                if entry.stat().st_size <= LOG_MAX_BYTES:
                    rows.append(Path(entry.path))
            except OSError:
                pass
    return rows


def scan_log(path):
    found = {}
    accuracy = False
    try:
        with path.open(encoding='utf-8', errors='replace') as handle:
            for line in handle:
                if 'reached required accuracy' in line:
                    accuracy = True
                for pattern, name, _hint in KNOWN_ERRORS:
                    if pattern in line:
                        found[name] = found.get(name, 0)+1
    except OSError:
        pass
    return found, accuracy


def image_folders(directory):
    """NEB image folders 00, 01, ... that hold an OUTCAR or POSCAR."""
    rows = []
    try:
        entries = sorted(os.scandir(directory), key=lambda e: e.name)
    except OSError:
        return rows
    for entry in entries:
        if entry.is_dir() and entry.name.isdigit() and len(entry.name) <= 3:
            if any((Path(entry.path)/f).is_file() for f in ('OUTCAR', 'POSCAR', 'CONTCAR')):
                rows.append(Path(entry.path))
    return rows


def summary(directory, incar):
    """The checks for one folder (no NEB images)."""
    result = {}
    nsw = int(number(incar.get('NSW'), 0) or 0)
    nelm = int(number(incar.get('NELM'), 60) or 60)
    ediffg = number(incar.get('EDIFFG'), None)
    oszicar = read_oszicar(directory/'OSZICAR') if (directory/'OSZICAR').is_file() else (None, 0)
    steps, open_count = oszicar
    outcar = scan_outcar(directory/'OUTCAR') if (directory/'OUTCAR').is_file() else None
    messages = dict(outcar['messages']) if outcar else {}
    accuracy = bool(outcar and outcar['accuracy'])
    logs = []
    for path in log_files(directory):
        found, reached = scan_log(path)
        accuracy = accuracy or reached
        if found:
            logs.append(path.name)
        for name, count in found.items():
            messages[name] = messages.get(name, 0)+count
    if steps is not None:
        result['ionic_steps'] = len(steps)
        if steps:
            last = steps[-1]
            result['last_energy_F_eV'] = last[1]
            result['last_energy_E0_eV'] = last[2]
            if len(steps) > 1 and last[2] is not None and steps[-2][2] is not None:
                result['last_energy_change_eV'] = round(last[2]-steps[-2][2], 8)
            if last[3] is not None:
                result['last_magnetization'] = last[3]
            hit = [i+1 for i, s in enumerate(steps) if s[0] >= nelm]
            result['electronic_steps_per_ionic_step'] = [s[0] for s in steps[-10:]]
            if len(steps) > 10:
                result['electronic_steps_note'] = 'only the last 10 ionic steps are listed'
            if hit:
                result['ionic_steps_that_hit_NELM'] = hit[-20:]
                result['NELM'] = nelm
        if open_count:
            result['unfinished_step_electronic_steps'] = open_count
    if outcar is not None:
        result['outcar_finished'] = outcar['finished']
        if outcar['max_force'] is not None:
            result['last_max_force_eV_per_A'] = round(outcar['max_force'], 5)
            result['max_force_note'] = 'largest force on any atom, fixed atoms included'
    result['reached_required_accuracy'] = accuracy
    if ediffg is not None and ediffg < 0 and outcar and outcar['max_force'] is not None:
        result['force_below_EDIFFG'] = outcar['max_force'] <= abs(ediffg)
    if messages:
        hints = {name: hint for _pattern, name, hint in KNOWN_ERRORS}
        result['errors_found'] = [{'message': name, 'times': count, 'hint': hints[name]}
                                  for name, count in messages.items()]
    if logs:
        result['logs_with_errors'] = logs
    # A one-word verdict the model can lead with.
    if outcar is None and steps is None:
        status = 'not started (no OUTCAR or OSZICAR)'
    elif outcar is not None and outcar['finished']:
        ibrion = int(number(incar.get('IBRION'), 0 if nsw > 0 else -1))
        if nsw > 0 and ibrion in (1, 2, 3):
            if accuracy:
                status = 'finished, ionic relaxation converged'
            elif steps is not None and len(steps) >= nsw:
                status = 'finished, but stopped at NSW before the ionic relaxation converged'
            else:
                status = 'finished, ionic convergence not confirmed'
        else:
            status = 'finished'
        if steps and steps[-1][0] >= nelm:
            status += '; the last electronic step hit NELM (not converged)'
    else:
        status = 'stopped or still running (OUTCAR has no final timing section)'
    result['status'] = status
    return result


def check(folder, directory='.'):
    folder = Path(folder).resolve()
    target = (folder/(directory or '.')).resolve()
    if target != folder and folder not in target.parents:
        raise ValueError('Outside the calculation folder.')
    if not target.is_dir():
        raise ValueError('%s is not a folder.' % directory)
    incar = read_incar(target/'INCAR')
    result = {'directory': os.path.relpath(target, folder).replace(os.sep, '/'),
              'incar': {k: incar[k] for k in INCAR_TAGS if k in incar}}
    images = image_folders(target)
    if images and (int(number(incar.get('IMAGES'), 0) or 0) > 0 or len(images) >= 3):
        result['neb_images'] = []
        for path in images:
            row = summary(path, incar)
            keep = ('status', 'ionic_steps', 'last_energy_E0_eV', 'last_max_force_eV_per_A', 'errors_found')
            result['neb_images'].append(dict({'image': path.name}, **{k: row[k] for k in keep if k in row}))
        result.update({k: v for k, v in summary(target, incar).items() if k in ('errors_found', 'logs_with_errors')})
        return result
    result.update(summary(target, incar))
    return result
