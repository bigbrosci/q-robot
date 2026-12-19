#!/usr/bin/env python3
"""Relax or single-point a structure with a force field (ASE calculator).

Usually started as `p4v relax POSCAR --model mace-mp-medium`; see doc/mlip-relax-zh.md.
Runs with the Python of the model's own environment (install/install-mlip.sh) and isolated
(-I), so it cannot import p4vasp. Models:
  mace-mp-<name>   MACE foundation models via mace_mp(model=<name>), e.g. mace-mp-medium,
                   mace-mp-medium-mpa-0, mace-mp-medium-omat-0; or mace-file:/path/x.model
  uma-*, esen-*    Meta FAIR Chemistry models (fairchem-core), need --task, e.g.
                   uma-s-1p1 --task oc20; weights are gated on Hugging Face
  uff              RDKit UFF for one isolated neutral molecule with explicit hydrogens
  emt              ASE EMT test potential (Cu, Ag, Au, Ni, Pd, Pt, Al, H, C, N, O); tests only
Model energies are not VASP energies: use the result as a starting structure for VASP.
Selective dynamics (F F F) is kept as fixed atoms. Outputs are never replaced without --force.
"""
import argparse
import contextlib
import json
import math
import os
from pathlib import Path
import sys
import time

SCHEMA = 'p4vasp-cli/1'  # same envelope as lib/p4vasp/cli_json.py (this script runs isolated with -I)
FAIRCHEM_PREFIXES = ('uma-', 'esen-', 'eqv2-')
FAIRCHEM_TASKS = ('oc20', 'omat', 'omol', 'odac', 'omc')
DEFAULT_MODEL = 'mace-mp-medium'


def clean(value):
    if isinstance(value, float): return value if math.isfinite(value) else None
    if isinstance(value, dict): return {str(k): clean(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)): return [clean(v) for v in value]
    if isinstance(value, Path): return str(value)
    if hasattr(value, 'item') and not isinstance(value, (str, bytes)): return clean(value.item())
    return value


def emit(result=None, error=None, files=(), warnings=()):
    data = dict(schema=SCHEMA, command='relax', ok=error is None, result=result,
                files=[str(Path(f).resolve()) for f in files], warnings=list(warnings))
    if error is not None: data['error'] = str(error)
    print(json.dumps(clean(data), ensure_ascii=False, allow_nan=False))


def backend_of(model):
    if model in ('emt', 'uff'): return model
    if model.startswith('mace-'): return 'mace'
    if model.startswith(FAIRCHEM_PREFIXES): return 'fairchem'
    raise ValueError(f'Unknown model {model!r}. Use mace-mp-<name>, mace-file:<path>, uma-<name> (with --task) uff or emt.')


@contextlib.contextmanager
def stdout_to_stderr(enabled):
    """Keep stdout clean for the JSON object: library chatter (also from C code) goes to stderr."""
    if not enabled:
        yield
        return
    sys.stdout.flush()
    saved = os.dup(1)
    os.dup2(2, 1)
    try:
        yield
    finally:
        sys.stdout.flush()
        os.dup2(saved, 1)
        os.close(saved)


def pick_device(device):
    if device != 'auto': return device
    try:
        import torch
        return 'cuda' if torch.cuda.is_available() else 'cpu'
    except ImportError:
        return 'cpu'


def missing(backend):
    return RuntimeError(f'This Python ({sys.executable}) has no {backend} installation. '
                        f'Run: bash install/install-mlip.sh {backend}')


def load_calculator(model, task, device):
    """Return (calculator, info dict). Imports only the backend that the model needs."""
    backend = backend_of(model)
    if backend == 'emt':
        import ase
        from ase.calculators.emt import EMT
        return EMT(), dict(backend='ase-emt', backend_version=ase.__version__, device='cpu')
    device = pick_device(device)
    if backend == 'mace':
        try:
            import mace
            from mace.calculators import mace_mp
        except ImportError as error:
            raise missing('mace') from error
        if model.startswith('mace-file:'):
            name = str(Path(model[len('mace-file:'):]).expanduser())
        elif model.startswith('mace-mp-'):
            name = model[len('mace-mp-'):]
        else:
            raise ValueError('MACE models are named mace-mp-<name> (e.g. mace-mp-medium) or mace-file:<path>.')
        calc = mace_mp(model=name, device=device, default_dtype='float64')
        return calc, dict(backend='mace-torch', backend_version=getattr(mace, '__version__', None), device=device)
    try:
        import fairchem.core
        from fairchem.core import FAIRChemCalculator, pretrained_mlip
    except ImportError as error:
        raise missing('fairchem') from error
    try:
        predictor = pretrained_mlip.get_predict_unit(model, device=device)
    except Exception as error:
        text = str(error)
        if any(word in text for word in ('401', '403', 'gated', 'GatedRepo', 'token', 'login', 'authenticated')):
            raise RuntimeError(f'Could not download {model}: the weights are gated. Accept the licence on '
                               'https://huggingface.co/facebook/UMA, then run: hf auth login '
                               '(in the fairchem environment). Details: '+text[:300]) from error
        raise
    calc = FAIRChemCalculator(predictor, task_name=task)
    return calc, dict(backend='fairchem-core', backend_version=getattr(fairchem.core, '__version__', None),
                      device=device)


def uff_calculator(atoms):
    """Perceive one molecule once, then evaluate its fixed UFF topology in ASE."""
    import numpy as np
    from ase.calculators.calculator import Calculator, all_changes
    from ase.neighborlist import natural_cutoffs, neighbor_list
    from ase.units import kcal, mol
    try:
        import rdkit
        from rdkit import Chem
        from rdkit.Chem import AllChem, rdDetermineBonds
    except ImportError as error:
        raise RuntimeError('UFF requires RDKit and ASE in the same science environment.') from error

    if len(atoms) < 2 or not np.isfinite(atoms.positions).all():
        raise ValueError('UFF requires a molecule with finite coordinates.')
    # The viewer passes a POSCAR even for molecules. Reject bonds across images
    # before ignoring the artificial molecular box.
    if atoms.pbc.any() and neighbor_list('S', atoms, natural_cutoffs(atoms, mult=1.3)).any():
        raise ValueError('UFF requires an isolated molecule without bonds across periodic boundaries.')
    atoms.pbc = False
    molecule = Chem.RWMol()
    conf = Chem.Conformer(len(atoms))
    for i, atom in enumerate(atoms):
        molecule.AddAtom(Chem.Atom(int(atom.number)))
        conf.SetAtomPosition(i, atom.position.tolist())
    molecule.AddConformer(conf)
    try:
        rdDetermineBonds.DetermineBonds(molecule, charge=0)
        Chem.SanitizeMol(molecule)
    except (ValueError, RuntimeError) as error:
        raise ValueError('UFF could not assign bonds. Use one neutral molecule with explicit hydrogens.') from error
    if len(Chem.GetMolFrags(molecule)) != 1 or any(a.GetNumRadicalElectrons() for a in molecule.GetAtoms()):
        raise ValueError('UFF requires one connected, closed-shell molecule.')
    if not AllChem.UFFHasAllMoleculeParams(molecule):
        raise ValueError('Incomplete UFF parameters for this molecule.')
    field = AllChem.UFFGetMoleculeForceField(molecule)
    if field is None:
        raise ValueError('Could not build the UFF force field.')

    class UFF(Calculator):
        implemented_properties = ['energy', 'forces']

        def calculate(self, atoms=None, properties=('energy',), system_changes=all_changes):
            super().calculate(atoms, properties, system_changes)
            xyz = self.atoms.positions.ravel().tolist()
            energy = field.CalcEnergy(xyz) * (kcal / mol)
            forces = -np.asarray(field.CalcGrad(xyz)).reshape(-1, 3) * (kcal / mol)
            if not np.isfinite(energy) or not np.isfinite(forces).all():
                raise ValueError('Invalid UFF energy or forces. Check the molecular geometry.')
            self.results = dict(energy=energy, forces=forces)

    return UFF(), dict(backend='rdkit-uff', backend_version=rdkit.__version__, device='cpu')


def movable_fmax(atoms):
    """Largest force on atoms that may move (get_forces zeroes FixAtoms)."""
    import numpy as np
    forces = atoms.get_forces()
    if len(forces) == 0: return 0.0
    return float(np.sqrt((forces**2).sum(axis=1)).max())


def fixed_count(atoms):
    from ase.constraints import FixAtoms
    fixed = set()
    for constraint in atoms.constraints:
        if isinstance(constraint, FixAtoms): fixed.update(int(i) for i in constraint.index)
    return len(fixed)


def parser():
    p = argparse.ArgumentParser(prog='p4v relax', description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('input', type=Path, help='structure file readable by ASE (POSCAR, CONTCAR, vasprun.xml, xyz, ...)')
    p.add_argument('--model', default=DEFAULT_MODEL, help=f'force field (default: {DEFAULT_MODEL})')
    p.add_argument('--task', choices=FAIRCHEM_TASKS,
                   help='FAIR Chemistry task head (required for uma-*): oc20 surfaces+adsorbates, '
                        'omat bulk materials, omol molecules, odac MOFs, omc molecular crystals')
    p.add_argument('--fmax', type=float, default=0.05, help='force criterion in eV/Å (default: 0.05)')
    p.add_argument('--steps', type=int, default=500, help='maximum optimizer steps (default: 500)')
    p.add_argument('--optimizer', choices=('BFGS', 'LBFGS', 'FIRE'), default='BFGS', help='ASE optimizer (default: BFGS)')
    p.add_argument('--cell', action='store_true', help='also relax the cell (FrechetCellFilter); for bulk only')
    p.add_argument('--single', action='store_true', help='single point: energy and forces, no relaxation, no files')
    p.add_argument('--device', default='auto', help='auto, cpu or cuda (default: auto)')
    p.add_argument('-o', '--output', type=Path,
                   help='relaxed POSCAR (default: POSCAR_mlip beside the input); a trajectory and a JSON record are written beside it, '
                        'with POSCAR/CONTCAR in the name replaced by relax (POSCAR_mlip -> relax_mlip.traj, relax_mlip.json)')
    p.add_argument('--force', action='store_true', help='replace existing outputs')
    p.add_argument('--json', action='store_true', help='print one JSON object (schema p4vasp-cli/1) instead of text')
    return p


def check_options(args):
    backend = backend_of(args.model)
    if backend == 'uff' and (args.cell or args.device == 'cuda'):
        raise ValueError('UFF uses CPU and a fixed cell.')
    if backend == 'fairchem' and args.task is None:
        raise ValueError(f'{args.model} needs --task ({", ".join(FAIRCHEM_TASKS)}); oc20 for slabs with adsorbates, '
                         'omat for bulk, omol for molecules.')
    if backend != 'fairchem' and args.task is not None:
        raise ValueError('--task is only used by FAIR Chemistry models (uma-*, esen-*).')
    if args.fmax <= 0 or args.steps < 0:
        raise ValueError('--fmax must be positive and --steps not negative.')
    if args.single and args.cell:
        raise ValueError('--single and --cell cannot be combined.')
    if not args.input.is_file():
        raise FileNotFoundError(f'No such structure file: {args.input}')


def companion(name):
    """POSCAR_mlip -> relax_mlip: ASE reads any file name containing POSCAR/CONTCAR as VASP."""
    for word in ('POSCAR', 'CONTCAR'):
        name = name.replace(word, 'relax')
    return name


def outputs(args):
    if args.single: return None, None, None
    output = (args.output or args.input.resolve().parent/'POSCAR_mlip').expanduser()
    traj, meta = output.with_name(companion(output.name)+'.traj'), output.with_name(companion(output.name)+'.json')
    if output.resolve() == args.input.resolve():
        raise ValueError('The output would replace the input; choose another -o.')
    if not args.force:
        for path in (output, traj, meta):
            if path.exists() or path.is_symlink():
                raise FileExistsError(f'Output already exists: {path} (use --force to replace)')
    return output, traj, meta


def run(args, say):
    import ase
    from ase.io import read, write
    check_options(args)
    output, traj_path, meta_path = outputs(args)
    atoms = read(str(args.input))
    natoms, fixed = len(atoms), fixed_count(atoms)
    if args.task == 'omol':
        atoms.info.setdefault('charge', 0)
        atoms.info.setdefault('spin', 1)
    say(f'Loading {args.model}{" ("+args.task+")" if args.task else ""} ...')
    if args.model == 'uff':
        calc, info = uff_calculator(atoms)
    else:
        calc, info = load_calculator(args.model, args.task, args.device)
    atoms.calc = calc
    start = time.time()
    e_initial, f_initial = float(atoms.get_potential_energy()), movable_fmax(atoms)
    result = dict(input=str(args.input.resolve()), formula=atoms.get_chemical_formula(mode='metal'),
                  natoms=natoms, fixed_atoms=fixed, model=args.model, task=args.task, **info,
                  ase_version=ase.__version__, mode='single point' if args.single else 'relax',
                  e_initial_eV=e_initial, fmax_initial_eV_per_A=f_initial)
    if args.single:
        result.update(e_eV=e_initial, fmax_eV_per_A=f_initial, seconds=round(time.time()-start, 2))
        return result, []
    import ase.optimize
    from ase.io.trajectory import Trajectory
    target = atoms
    if args.cell:
        from ase.filters import FrechetCellFilter
        target = FrechetCellFilter(atoms)
    optimizer = getattr(ase.optimize, args.optimizer)(target, logfile='-' if say.loud else None)
    trajectory = Trajectory(str(traj_path), 'w', atoms)
    optimizer.attach(trajectory.write, interval=1)
    try:
        converged = bool(optimizer.run(fmax=args.fmax, steps=args.steps))
    finally:
        trajectory.close()
    write(str(output), atoms, format='vasp', direct=True, sort=False)
    result.update(output=str(output.resolve()), trajectory=str(traj_path.resolve()), optimizer=args.optimizer,
                  cell_relaxed=args.cell, fmax_target_eV_per_A=args.fmax, max_steps=args.steps,
                  steps=int(optimizer.get_number_of_steps()), converged=converged,
                  e_final_eV=float(atoms.get_potential_energy()), fmax_final_eV_per_A=movable_fmax(atoms),
                  volume_A3=float(atoms.get_volume()) if atoms.pbc.all() else None,
                  seconds=round(time.time()-start, 2))
    meta_path.write_text(json.dumps(clean(dict(schema=SCHEMA, command='relax', result=result)), indent=2)+'\n')
    result['metadata'] = str(meta_path.resolve())
    return result, [output, traj_path, meta_path]


class Say:
    def __init__(self, loud): self.loud = loud
    def __call__(self, text):
        if self.loud: print(text, flush=True)


def main(argv=None):
    args = parser().parse_args(argv)
    say = Say(not args.json)
    warnings = [f'Energies are from the {args.model} model, not from VASP: do not mix them with VASP energies.']
    try:
        with stdout_to_stderr(args.json):
            result, files = run(args, say)
    except KeyboardInterrupt:
        if args.json: emit(error='Interrupted.', warnings=warnings)
        else: print('Interrupted; any trajectory written so far is kept.', file=sys.stderr)
        return 130
    except Exception as error:  # model back ends raise many types; report them all the same way
        message = f'{type(error).__name__}: {error}' if not isinstance(error, (ValueError, RuntimeError, OSError)) else str(error)
        if args.json: emit(error=message, warnings=warnings)
        else: print(f'p4v relax failed: {message}', file=sys.stderr)
        return 1
    if result['mode'] == 'relax' and not result['converged']:
        warnings.append(f'Not converged in {result["steps"]} steps (fmax {result["fmax_final_eV_per_A"]:.3f} eV/Å).')
    if args.json:
        emit(result, files=files, warnings=warnings)
        return 0
    if result['mode'] == 'single point':
        print(f'{result["formula"]}: E = {result["e_eV"]:.6f} eV, fmax = {result["fmax_eV_per_A"]:.4f} eV/Å '
              f'({result["fixed_atoms"]} fixed atoms excluded)')
    else:
        state = 'converged' if result['converged'] else 'NOT converged'
        print(f'{state} after {result["steps"]} steps: E {result["e_initial_eV"]:.6f} → {result["e_final_eV"]:.6f} eV, '
              f'fmax {result["fmax_final_eV_per_A"]:.4f} eV/Å')
        print(f'Saved {result["output"]}\n      {result["trajectory"]}\n      {result["metadata"]}')
    for text in warnings:
        print('Note: '+text, file=sys.stderr)
    return 0


if __name__ == '__main__':
    sys.exit(main())
