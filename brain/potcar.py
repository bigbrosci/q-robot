#!/usr/bin/env python3
"""Utilities for reading and handling POTCAR files.

By default this module looks for POTCAR libraries under:
- ``~/bin/qrob_private/books/potcars`` (preferred)
- ``~/Dropbox/bin/qrob/books/potpaw_PBE.<version>`` (legacy fallback)
"""

import ast
from shutil import copyfileobj
from tempfile import NamedTemporaryFile
from pathlib import Path
from typing import Dict, List, Tuple


def _default_potcar_base() -> Path:
    private_books = Path.home() / 'bin' / 'qrob_private' / 'books'
    if private_books.exists():
        return private_books

    home = Path.home()
    return home / 'Dropbox' / 'bin' / 'qrob' / 'books'


def _resolve_potcar_library(version: str = '64') -> Path:
    """Return the POTCAR library directory for the requested version.

    Supported layouts:
    - ``<base>/potcars/<ELEMENT>/POTCAR`` (preferred private repo layout)
    - ``<base>/potpaw_PBE.<version>/<ELEMENT>/POTCAR`` (legacy layout)
    """
    base = _default_potcar_base()
    candidates = [
        base / 'potcars',
        base / f'potpaw_PBE.{version}',
    ]
    for candidate in candidates:
        if candidate.exists():
            return candidate
    raise FileNotFoundError(
        f'No POTCAR library found under {base}. Expected either "potcars" or "potpaw_PBE.{version}".'
    )


def get_potcar_data(version: str = '64') -> Dict:
    """Read the precomputed data_potcars file for the given POTPAW version.

    Returns an empty dict if the file does not exist.
    """
    library = _resolve_potcar_library(version)
    data_file = library / 'data_potcar'
    # support both 'data_potcars' and older 'data_potcar'
    if not data_file.exists():
        data_file = library / 'data_potcars'
    if not data_file.exists():
        return {}
    return ast.literal_eval(data_file.read_text())


def concatenate(ele_list: List[str], version: str = '64', out_path: str = 'POTCAR') -> None:
    """Concatenate POTCAR files for elements in ``ele_list`` into ``out_path``.

    The function looks under the default potcar base for a folder named
    ``potpaw_PBE.<version>`` and for each element directory copies its POTCAR.
    It will try both ``ELEMENT`` and ``ELEMENT_sv`` directories.
    """
    base = _resolve_potcar_library(version)

    if not ele_list:
        raise ValueError("No elements supplied for POTCAR")
    out_file = Path(out_path)
    # Only replace the calculation input once every requested potential copied.
    fout = NamedTemporaryFile(dir=out_file.parent, prefix=".POTCAR-", delete=False)
    temporary = Path(fout.name)
    try:
        with fout:
            for ele in ele_list:
                candidates = [base / ele / 'POTCAR', base / f'{ele}_sv' / 'POTCAR']
                source = next((p for p in candidates if p.is_file()), None)
                if source is None or not source.stat().st_size:
                    raise FileNotFoundError(f'Missing or empty POTCAR for {ele} in {base}')
                print(f'Add {ele} to {out_file.name}')
                with source.open('rb') as handle:
                    copyfileobj(handle, fout)
        temporary.replace(out_file)
    finally:
        temporary.unlink(missing_ok=True)


def get_potcar_infor(potcar_file: str, titel_line_index: int) -> Dict[str, str]:
    """Extract metadata for a single POTCAR entry given the index of its TITEL line.

    ``titel_line_index`` is the 0-based line number where a line containing
    'TITEL' occurs in the concatenated POTCAR file. This function reads nearby
    lines to parse TYPE, NAME, DATE, ZVAL and other key=value pairs.
    """
    lines = Path(potcar_file).read_text().splitlines()
    i = titel_line_index
    info: Dict[str, str] = {}

    def safe_get(idx: int) -> str:
        return lines[idx].strip() if 0 <= idx < len(lines) else ''

    # First, try to parse a TITEL line at the given index (preferred source of NAME/DATE/TYPE)
    titel_line = safe_get(i)
    if 'TITEL' in titel_line or 'TITEL' in titel_line.upper():
        # Example: "TITEL  = PAW_PBE Mn_pv 02Aug2007"
        right = titel_line.split('=', 1)[1].strip() if '=' in titel_line else titel_line
        # remove surrounding quotes if present
        right = right.strip('"').strip()
        tparts = right.split()
        if len(tparts) >= 1:
            info['TYPE'] = tparts[0]
        if len(tparts) >= 2:
            info['NAME'] = tparts[1]
        if len(tparts) >= 3:
            info['DATE'] = tparts[2]

    # helper to parse key/value items; normalise keys to upper-case without spaces
    def parse_item(k: str, v: str) -> None:
        key = k.strip().upper()
        val = v.strip()
        if key == 'POMASS':
            # store as raw string but trim
            info['POMASS'] = val.split()[0]
        elif key == 'ZVAL':
            info['ZVAL'] = val.split()[0]
        elif key == 'VRHFIN':
            info['VRHFIN'] = val
        else:
            info[key] = val.split()[0] if val else ''

    # scan a small window around the TITEL line for key=value metadata
    for line in lines[max(i - 8, 0): i + 20]:
        if not line:
            continue
        # skip lines that are solely separators
        if line.strip().startswith('='):
            continue
        # lines can contain multiple items separated by ';'
        parts = [p.strip() for p in line.split(';') if p.strip()]
        for p in parts:
            if '=' in p:
                k, v = (s.strip() for s in p.split('=', 1))
                parse_item(k, v)

    return info


def get_multiple_potcar_infor(potcar_file: str) -> Tuple[Dict[str, Dict[str, str]], List[str]]:
    """Parse a concatenated POTCAR and return a dict of per-element info and the element order list."""
    text = Path(potcar_file).read_text().splitlines()
    dict_potcars: Dict[str, Dict[str, str]] = {}
    ele_list: List[str] = []
    for idx, line in enumerate(text):
        if 'TITEL' in line:
            info = get_potcar_infor(potcar_file, idx)
            # TITEL is normally "TYPE NAME DATE".  Use NAME, not the final
            # DATE token: different potentials often share a release date
            # (for example C and O), so using DATE silently overwrites rows.
            pot_name = info.get('NAME')
            if not pot_name:
                parts = line.split()
                pot_name = parts[3] if len(parts) >= 4 else f'UNKNOWN_{idx}'
            ele_list.append(pot_name)
            dict_potcars[pot_name] = info
    return dict_potcars, ele_list


def get_potcars_infor(version: str) -> Dict[str, Dict[str, str]]:
    """Generate the data_potcars file for a given POTPAW version (e.g. '52','54','64')."""
    base = _resolve_potcar_library(version)
    elements = [p.name for p in base.iterdir() if p.is_dir()]
    dict_potcars: Dict[str, Dict[str, str]] = {}
    for ele in elements:
        potcar = base / ele / 'POTCAR'
        if not potcar.exists():
            continue
        # when building from individual POTCARs we don't have TITEL indices; use 7 as legacy default
        dict_potcars[ele] = get_potcar_infor(str(potcar), 7)
    data_file = base / 'data_potcars'
    data_file.write_text(str(dict_potcars))
    return dict_potcars


def read_potcar(potcar_file: str) -> None:
    """Print basic information of a POTCAR file (concatenated) to stdout.

    The output is an aligned table with columns: NAME, DATE, ZVAL, ENMAX,
    POMASS, TYPE, VRHFIN. Missing values are shown as empty strings.
    """
    dict_potcars, ele_list = get_multiple_potcar_infor(potcar_file)

    headers = ['NAME', 'TYPE', 'DATE', 'ZVAL', 'ENMAX', 'POMASS', 'VRHFIN']

    # Collect rows in display order
    rows: List[List[str]] = []
    for ele in ele_list:
        v = dict_potcars.get(ele, {})
        row = [str(v.get(h, '') or '') for h in headers]
        rows.append(row)

    # Compute column widths
    widths = [len(h) for h in headers]
    for r in rows:
        for i, cell in enumerate(r):
            widths[i] = max(widths[i], len(cell))

    # Print banner and header
    print('\n')
    banner = '%' * 25
    print(f"{banner} POTCAR Information {banner}\n")

    # Header line
    header_line = '  '.join(h.ljust(widths[i]) for i, h in enumerate(headers))
    print(header_line)
    print('-' * len(header_line))

    # Rows
    for r in rows:
        print('  '.join(r[i].ljust(widths[i]) for i in range(len(headers))))
    print('-' * len(header_line))
    print('\n' + '%' * 29 + ' Good Luck! ' + '%' * 29 + '\n')
