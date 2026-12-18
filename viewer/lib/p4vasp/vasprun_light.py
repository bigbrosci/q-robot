"""Light vasprun.xml reader for analysis summaries and plots (standard library only).

Reads, in one streaming pass, what ``p4v analyze`` needs without the native extension:
Fermi level, ISPIN, species per atom, reciprocal basis, k-points and weights, per ionic step
the free energy and forces, the initial selective-dynamics flags, the last eigenvalues with
occupations and the last DOS (total and, if present, projected per atom).  The large
``<projected>`` block is skipped.  Values are plain lists of floats.
"""
import xml.etree.ElementTree as ET


def _floats(text):
    return [float(x) for x in (text or '').split()]


def _sets(array):
    """Nested <set> of an <array> as nested lists of rows."""
    def walk(node):
        rows = node.findall('r')
        if rows:
            return [_floats(r.text) for r in rows]
        return [walk(child) for child in node.findall('set')]
    top = array.find('set')
    return walk(top) if top is not None else []


def read(path):
    data = dict(efermi=None, ispin=1, species=[], rec_basis=None, kpoints=[], weights=[], energies=[], forces=[],
                selective=None, eigenvalues=None, dos=None, nions=None)
    stack = []
    for event, elem in ET.iterparse(str(path), events=('start', 'end')):
        if event == 'start':
            stack.append(elem)
            continue
        stack.pop()
        tag, name = elem.tag, elem.get('name')
        parent = stack[-1].tag if stack else None
        if tag == 'projected':
            elem.clear()
        elif tag == 'i' and name == 'efermi':
            data['efermi'] = float(elem.text)
        elif tag == 'i' and name == 'ISPIN' and any(e.tag == 'parameters' for e in stack):
            data['ispin'] = int(float(elem.text))
        elif tag == 'array' and name == 'atoms' and parent == 'atominfo':
            data['species'] = [rc.findall('c')[0].text.strip() for rc in elem.iter('rc')]
            data['nions'] = len(data['species'])
        elif tag == 'varray' and name == 'rec_basis' and data['rec_basis'] is None:
            data['rec_basis'] = [_floats(v.text) for v in elem.findall('v')]
        elif tag == 'varray' and name == 'kpointlist' and parent == 'kpoints' and not data['kpoints']:
            data['kpoints'] = [_floats(v.text) for v in elem.findall('v')]
        elif tag == 'varray' and name == 'weights' and parent == 'kpoints' and not data['weights']:
            data['weights'] = [_floats(v.text)[0] for v in elem.findall('v')]
        elif tag == 'varray' and name == 'selective' and parent == 'structure' and data['selective'] is None \
                and stack[-1].get('name') == 'initialpos':
            data['selective'] = [tuple(x.upper().startswith('T') for x in (v.text or '').split()) for v in elem.findall('v')]
        elif tag == 'eigenvalues' and parent == 'calculation':
            array = elem.find('array')
            if array is not None:
                data['eigenvalues'] = _sets(array)  # [spin][kpoint][band] = [energy, occ]
            elem.clear()
        elif tag == 'dos' and parent == 'calculation':
            data['dos'] = _read_dos(elem)
            elem.clear()
        elif tag == 'calculation':
            energy = None
            node = elem.find('energy')
            if node is not None:
                for i in node.findall('i'):
                    if i.get('name') == 'e_fr_energy':
                        energy = float(i.text)
            if energy is not None:
                data['energies'].append(energy)
            forces = None
            for varray in elem.findall('varray'):
                if varray.get('name') == 'forces':
                    forces = [_floats(v.text) for v in varray.findall('v')]
            data['forces'].append(forces)
            elem.clear()
        elif tag == 'dos' and parent == 'modeling':  # small files without <calculation>
            data['dos'] = _read_dos(elem)
        elif tag == 'eigenvalues' and parent == 'modeling':
            array = elem.find('array')
            if array is not None:
                data['eigenvalues'] = _sets(array)
    return data


def _read_dos(node):
    dos = dict(efermi=None, total=None, partial=None, fields=None)
    for i in node.findall('i'):
        if i.get('name') == 'efermi':
            dos['efermi'] = float(i.text)
    total = node.find('total/array')
    if total is not None:
        dos['total'] = _sets(total)  # [spin][point] = [energy, total, integrated]
    partial = node.find('partial/array')
    if partial is not None:
        dos['fields'] = [f.text.strip() for f in partial.findall('field')]
        dos['partial'] = _sets(partial)  # [ion][spin][point] = [energy, s, py, ...]
    return dos


def band_edges(data, tol=1e-8):
    """Band gap from the last eigenvalues (occupation > tol counts as occupied, as pymatgen).

    Returns dict(gap_eV, direct, vbm_eV, cbm_eV, vbm_kpoint, cbm_kpoint, per_spin, metal)."""
    eig = data['eigenvalues']
    if not eig:
        raise ValueError('vasprun.xml has no eigenvalues.')
    kpoints = data['kpoints']

    def edges(spins):
        vbm = cbm = None
        for s in spins:
            for k, bands in enumerate(eig[s]):
                for energy, occ in bands:
                    if occ > tol and (vbm is None or energy > vbm[0]):
                        vbm = (energy, k)
                    if occ <= tol and (cbm is None or energy < cbm[0]):
                        cbm = (energy, k)
        return vbm, cbm

    def describe(vbm, cbm):
        if vbm is None or cbm is None:
            return dict(gap_eV=None, direct=None, vbm_eV=None if vbm is None else vbm[0],
                        cbm_eV=None if cbm is None else cbm[0], metal=None)
        gap = cbm[0]-vbm[0]
        metal = gap <= 0
        return dict(gap_eV=0.0 if metal else gap, direct=None if metal else vbm[1] == cbm[1],
                    vbm_eV=vbm[0], cbm_eV=cbm[0], metal=metal,
                    vbm_kpoint=dict(index=vbm[1]+1, fractional=kpoints[vbm[1]] if vbm[1] < len(kpoints) else None),
                    cbm_kpoint=dict(index=cbm[1]+1, fractional=kpoints[cbm[1]] if cbm[1] < len(kpoints) else None))
    result = describe(*edges(range(len(eig))))
    if len(eig) > 1:
        result['per_spin'] = {('up', 'down')[s]: describe(*edges([s])) for s in range(len(eig))}
    return result


def kpath_distance(data, indices=None):
    """Cumulative distance along the k-points (1/Å, without 2π), from the reciprocal basis."""
    kpoints = data['kpoints'] if indices is None else [data['kpoints'][i] for i in indices]
    rec = data['rec_basis'] or [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
    cart = [[sum(k[j]*rec[j][c] for j in range(3)) for c in range(3)] for k in kpoints]
    distance, total = [], 0.0
    for i, point in enumerate(cart):
        if i:
            step = sum((point[c]-cart[i-1][c])**2 for c in range(3))**.5
            total += step
        distance.append(total)
    return distance
