"""Short headless commands: p4v potcar [elements or potential names]."""
import argparse
from pathlib import Path
import sys
from p4vasp.potcar import settings, choose_library, poscar_species, plan, write_potcar, library_label, check_name


def main(args=None):
    parser = argparse.ArgumentParser(prog='p4v potcar', description='Assemble local potentials in POSCAR species order.')
    parser.add_argument('elements', nargs='*', help='e.g. Cu O, or explicit Cu_pv O; otherwise read POSCAR')
    parser.add_argument('--poscar', default='POSCAR', help='input structure (default: POSCAR)')
    parser.add_argument('--library', help='library folder or its directory name; default: saved or sole local library')
    parser.add_argument('-o', '--output', default='POTCAR')
    parser.add_argument('--force', action='store_true', help='explicitly replace an existing output')
    parser.add_argument('--json', action='store_true', help='print one JSON object (schema p4vasp-cli/1) instead of text')
    options = parser.parse_args(args)
    try:
        config = settings(); library = choose_library(config, options.library)
        species = options.elements or poscar_species(options.poscar)
        overrides = {}
        for index, token in enumerate(species):
            if '=' in token:
                symbol, name = token.split('=', 1)
                if check_name(symbol) != symbol: raise ValueError('Use Element=Potential, e.g. Cu=Cu.')
                check_name(name, symbol); species[index] = symbol; overrides[index] = name
        records = plan(species, library, config, overrides)
        output = Path(options.output).expanduser().resolve()
        if output.is_relative_to(library): raise ValueError('Output must be outside the source library.')
        write_potcar(records, options.output, options.force)
    except (OSError, ValueError) as error:
        if options.json:
            from p4vasp.cli_json import emit
            emit('potcar', error=error); return 1
        print('POTCAR: '+str(error), file=sys.stderr); return 1
    if options.json:
        from p4vasp.cli_json import emit
        potentials = [dict(symbol=r['symbol'], name=r['name'], title=r['title'], functional=r['functional'],
                           zval=r['zval'], enmax_eV=r['enmax'], sha256=r['sha256']) for r in records]
        emit('potcar', dict(library=str(library), library_label=library_label(library), potentials=potentials,
                            output=str(output)), files=(output,))
        return 0
    print('Library: '+library_label(library))
    print('Order: '+' → '.join(r['name'] for r in records))
    print('Saved '+str(options.output))
    return 0
