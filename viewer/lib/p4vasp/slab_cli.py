"""Cleave a surface slab (POSCAR) from a bulk structure or a metal preset, without a window.

The same ASE code as Models › surface (p4vasp.surface_geometry.build_surface), run in the
scientific worker.  Vacuum is given as the TOTAL empty space between the slab and its
periodic image along z (the window's Vacuum field is half of it, added on each side).
Examples:
  p4v slab POSCAR --miller 1 1 1 --repeat 2 2 --layers 6 --fixed 3 --vacuum-total 10 --bottom -o slab.vasp
  p4v slab --preset fcc111 --symbol Cu --a 3.615 --layers 4 -o Cu111.vasp
"""
import argparse
import json
from pathlib import Path
import subprocess
import sys


def request_from(parsed):
    """The build_surface request for these arguments (raises ValueError)."""
    if (parsed.input is None) == (parsed.preset is None):
        raise ValueError('Give either a bulk structure file or --preset.')
    if not parsed.vacuum_total > 0.2:
        raise ValueError('--vacuum-total must be larger than 0.2 Å.')
    request = dict(layers=parsed.layers, fixed_layers=parsed.fixed, vacuum=parsed.vacuum_total/2,
                   layer_tolerance=parsed.layer_tolerance, repeat=list(parsed.repeat),
                   placement='bottom' if parsed.bottom else 'center')
    if parsed.preset is not None:
        if not parsed.symbol or parsed.a is None:
            raise ValueError('--preset needs --symbol and --a.')
        request.update(source='preset', preset=parsed.preset, symbol=parsed.symbol, a=parsed.a)
        if parsed.preset == 'hcp0001':
            if parsed.c is None:
                raise ValueError('hcp0001 needs --c.')
            request['c'] = parsed.c
    else:
        if parsed.miller is None:
            raise ValueError('Give the Miller indices with --miller H K L.')
        path = parsed.input.expanduser()
        if not path.is_file():
            raise FileNotFoundError('No such structure file: %s' % path)
        if path.stat().st_size > 50_000_000:
            raise ValueError('Bulk file exceeds 50 MB.')
        # Embedded as POSCAR text, so the worker needs no path (and a CIF goes through ASE in it).
        request.update(source='file', path=str(path.resolve()), indices=list(parsed.miller))
    from p4vasp.surface_geometry import parameters
    parameters(request)
    return request


def main(args=None):
    from p4vasp.surface_geometry import PRESETS
    parser = argparse.ArgumentParser(prog='p4v slab', description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('input', nargs='?', type=Path, help='bulk POSCAR/CONTCAR/CIF (or use --preset)')
    parser.add_argument('--miller', nargs=3, type=int, metavar=('H', 'K', 'L'), help='Miller indices of the surface')
    parser.add_argument('--preset', choices=sorted(PRESETS), help='ASE metal surface instead of a bulk file')
    parser.add_argument('--symbol', help='element of the preset, e.g. Cu')
    parser.add_argument('--a', type=float, help='preset lattice constant a in Å')
    parser.add_argument('--c', type=float, help='preset lattice constant c in Å (hcp0001)')
    parser.add_argument('--repeat', nargs=2, type=int, default=(1, 1), metavar=('NX', 'NY'),
                        help='in-plane repetitions (default 1 1)')
    parser.add_argument('--layers', type=int, default=4, help='number of layers (default 4)')
    parser.add_argument('--fixed', type=int, default=0, help='bottom layers fixed with selective dynamics (default 0)')
    parser.add_argument('--vacuum-total', type=float, default=15.0,
                        help='total vacuum between the slab and its periodic image along z, Å (default 15)')
    parser.add_argument('--bottom', action='store_true',
                        help='put the slab at the bottom of the cell (0.1 Å above z=0), all vacuum above')
    parser.add_argument('--layer-tolerance', type=float, default=0.3, help='Å; atoms closer in height form one layer')
    parser.add_argument('-o', '--output', type=Path, required=True, help='new POSCAR path')
    parser.add_argument('--json', action='store_true', help='print one JSON object (schema p4vasp-cli/1)')
    parsed = parser.parse_args(args)
    output = parsed.output.expanduser()
    try:
        request = request_from(parsed)
        if output.exists() or output.is_symlink():
            raise FileExistsError('Output already exists: %s' % output)
        from p4vasp.ase_surface import worker_command
        from p4vasp.model_worker import launch_options
        command = worker_command()
        run = subprocess.run(command, input=json.dumps(request), text=True, encoding='utf-8',
                             capture_output=True, timeout=120, **launch_options(command))
        try:
            response = json.loads(run.stdout)
        except ValueError as error:
            raise RuntimeError('ASE worker could not start. '+run.stderr[-400:]) from error
        if run.returncode or not response.get('ok'):
            raise RuntimeError(response.get('error', 'Surface generation failed.'))
        result = response['result']
        from p4vasp.bulk_geometry import write_bulk_poscar
        write_bulk_poscar(output, result['poscar'])
    except (OSError, ValueError, RuntimeError, subprocess.TimeoutExpired) as error:
        if parsed.json:
            from p4vasp.cli_json import emit
            emit('slab', error=error)
        else:
            print('Slab generation failed: %s' % error, file=sys.stderr)
        return 1
    cell = result['cell']
    summary = dict(formula=result['formula'], natoms=result['atoms'], miller=result['request']['indices'],
                   repeat=result['request']['repeat'], layers=result['geometric_layers'],
                   atoms_per_layer=result['atoms']/max(1, result['geometric_layers']),
                   fixed_atoms=result['fixed_atoms'], fixed_layers=parsed.fixed,
                   cell_A=cell, c_A=cell[2][2], vacuum_bottom_A=result['vacuum_bottom'],
                   vacuum_top_A=result['vacuum_top'], vacuum_total_A=result['vacuum_bottom']+result['vacuum_top'],
                   placement=result['placement'], ase_version=result['ase_version'],
                   output=str(output.resolve()))
    if parsed.json:
        from p4vasp.cli_json import emit
        emit('slab', summary, files=(output,))
    else:
        print('Saved %s: %s, %d atoms, %d layers (%d fixed atoms), vacuum %.2f Å'
              % (output, summary['formula'], summary['natoms'], summary['layers'], summary['fixed_atoms'],
                 summary['vacuum_total_A']))
    return 0


if __name__ == '__main__':
    sys.exit(main())
