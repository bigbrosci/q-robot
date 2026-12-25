#!/usr/bin/env python3
"""Configure local PAW choices or assemble POTCAR in POSCAR order."""
import argparse
import os
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT/'viewer/lib'), str(ROOT)]
os.environ['P4VASP_HOME'] = str(ROOT/'viewer')

from p4vasp import potcar as paw
from p4vasp.resource_data import ResourceStore


def species():
    path = Path('POSCAR')
    if not path.is_file():
        path = Path('00/POSCAR')
    if not path.is_file():
        raise ValueError('No POSCAR or 00/POSCAR found. Supply element names explicitly.')
    with path.open(encoding='utf-8-sig') as source:
        lines = [source.readline() for _ in range(7)]
    fields = lines[5].split('!')[0].split()
    if fields and all(word.isdigit() for word in fields):
        names = lines[0].split()
        if len(names) != len(fields) or any(paw.check_name(n) != n for n in names):
            raise ValueError('Ambiguous VASP4 title. Supply element names explicitly.')
        return names
    return paw.poscar_text_species(''.join(lines))[0]


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--library', type=Path, help='remember an existing PAW library')
    group.add_argument('--default', nargs='+', metavar='NAME', help='save exact potential folder names')
    group.add_argument('--defaults', action='store_true', help='show personal choices and Wiki recommendations')
    group.add_argument('--list', metavar='ELEMENT', help='list potentials for one element')
    parser.add_argument('names', nargs='*', help='optional ordered element or variant names')
    args = parser.parse_args()
    configure = args.library or args.default or args.defaults or args.list is not None
    if configure and args.names:
        parser.error('Use a settings command or a potential list separately.')
    store = ResourceStore()
    config = paw.settings(store)
    if args.library:
        library = args.library.expanduser().resolve()
        if not library.is_dir() or not paw.potentials(library):
            raise ValueError('Expected a library with NAME/POTCAR folders.')
        paw.save_preferences(store, library)
        print('POTCAR library:', library)
        return
    try:
        library = paw.choose_library(config)
    except ValueError as exc:
        # Preserve old unconfigured books-based installations only.
        if not configure and str(exc).startswith('No POTCAR library.'):
            from brain.potcar import _resolve_potcar_library, concatenate
            try:
                _resolve_potcar_library()
            except FileNotFoundError:
                pass
            else:
                names = args.names or species()
                for name in names:
                    paw.check_name(name)
                print('Legacy books selection. Use qr pp --library PATH for Wiki defaults.', file=sys.stderr)
                concatenate(names)
                return
        raise ValueError(f'{exc} Set the library with qr pp --library PATH.') from exc
    wiki = config['recommendation']['standard']
    if args.default:
        choices = {}
        for name in args.default:
            symbol = paw.check_name(name)
            if symbol in choices:
                raise ValueError('Specify one potential per element: '+symbol)
            choices[symbol] = name
        paw.save_preferences(store, library, choices, remember=False)
        for symbol, name in choices.items():
            print(f'{symbol}: {name} (Wiki: {wiki.get(symbol, "unlisted")})')
        return
    if args.defaults:
        print('Element  Default  Wiki')
        for symbol, name in sorted(config['preferences'].get(str(library), {}).items()):
            if name != wiki.get(symbol):
                print(symbol, name, wiki.get(symbol, 'unlisted'), sep='  ')
        return
    if args.list is not None:
        symbol = paw.check_name(args.list)
        if symbol != args.list:
            raise ValueError('Use an element symbol such as Cu.')
        selected = paw.preferred(config, library, symbol)
        names = [n for n in paw.potentials(library) if paw.check_name(n) == symbol]
        print('Default:', selected or 'unset', ' Wiki:', wiki.get(symbol, 'unlisted'))
        for name in names:
            print('*' if name == selected else ' ', name, '(Wiki)' if name == wiki.get(symbol) else '')
        if not names:
            raise ValueError('No potentials found for '+symbol)
        if selected not in names:
            print('Default unavailable. Select an installed folder with --default.', file=sys.stderr)
        return
    records = paw.plan(args.names or species(), library, config)
    if Path.cwd().parent.resolve() == library and Path('POTCAR').exists():
        raise ValueError('Refusing to replace a library potential.')
    paw.write_potcar(records, overwrite=True)
    print('POTCAR:', ' '.join(r['name'] for r in records))
    for r in records:
        print(f"{r['name']}  ZVAL={r['zval']:g}  ENMAX={r['enmax']:g} eV")


if __name__ == '__main__':
    try:
        main()
    except (OSError, ValueError) as error:
        sys.exit(f'pp: {error}')
