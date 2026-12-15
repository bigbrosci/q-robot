"""Synthetic analysis inputs (not physical data): vasprun.xml, KPOINTS, INCAR, LOCPOT, OUTCAR.

vasprun.xml: 2 atoms (Pt, O), ISPIN 2, three ionic steps with forces and selective dynamics
(atom 1 fixed), line-mode k-points G-X|M-G with 3 points per segment, two bands per spin
(gap 1.0 eV, VBM at G spin up, CBM at X spin up: indirect), total and projected DOS.
"""
from pathlib import Path

EFERMI = 1.0


def _v(rows):
    return ''.join('<v>%s</v>' % ' '.join('%g' % x for x in row) for row in rows)


def write_vasprun(folder, ediffg=-0.05):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    kpoints = [(0, 0, 0), (.25, 0, 0), (.5, 0, 0), (.5, .5, 0), (.25, .25, 0), (0, 0, 0)]
    (folder/'KPOINTS').write_text('path\n3\nLine-mode\nReciprocal\n0 0 0 ! G\n0.5 0 0 ! X\n\n'
                                  '0.5 0.5 0 ! M\n0 0 0 ! G\n')
    (folder/'INCAR').write_text('SYSTEM = synthetic\nEDIFFG = %g  ! force criterion\n' % ediffg)
    # valence band top 0.5 eV (absolute) at G, conduction bottom 1.5 eV at X for spin up
    up = [[(0.5-0.2*abs(k[0]-0)-0.1*k[1], 1), (1.5+0.4*(0.5-k[0])+0.3*k[1], 0)] for k in kpoints]
    down = [[(0.3-0.1*k[0], 1), (1.8+0.1*k[0], 0)] for k in kpoints]

    def eig(spin_sets):
        return ''.join('<set comment="spin %d">%s</set>' % (s+1, ''.join(
            '<set comment="kpoint %d">%s</set>' % (k+1, ''.join('<r>%g %g</r>' % b for b in bands))
            for k, bands in enumerate(spin))) for s, spin in enumerate(spin_sets))
    eigen = ('<eigenvalues><array><dimension dim="1">band</dimension><field>eigene</field><field>occ</field>'
             '<set>%s</set></array></eigenvalues>' % eig([up, down]))
    energies = [-10.0, -10.4, -10.45]
    forces = [[(0.5, 0, 0), (0.3, 0.4, 0)], [(0.4, 0, 0), (0.06, 0.08, 0)], [(0.4, 0, 0), (0.03, 0.0, 0.0)]]
    grid = [-4+0.5*i for i in range(17)]  # absolute energies -4 .. 4
    total = ''.join('<set comment="spin %d">%s</set>' % (s+1, ''.join(
        '<r>%g %g %g</r>' % (e, 1+0.1*i+s, i) for i, e in enumerate(grid))) for s in range(2))
    partial = ''.join('<set comment="ion %d">%s</set>' % (ion+1, ''.join(
        '<set comment="spin %d">%s</set>' % (s+1, ''.join(
            '<r>%g %s</r>' % (e, ' '.join('%g' % ((0.1 if c < 4 else 0.3)*(ion+1)) for c in range(9)))
            for e in grid)) for s in range(2))) for ion in range(2))
    fields = ''.join('<field>%s</field>' % f for f in ('energy', 's', 'py', 'pz', 'px', 'dxy', 'dyz', 'dz2', 'dxz', 'x2-y2'))
    dos = ('<dos><i name="efermi">%g</i><total><array><field>energy</field><field>total</field><field>integrated</field>'
           '<set>%s</set></array></total><partial><array>%s<set>%s</set></array></partial></dos>' % (EFERMI, total, fields, partial))
    calcs = ''
    for n, (energy, force) in enumerate(zip(energies, forces)):
        extra = (eigen + dos) if n == len(energies)-1 else ''
        calcs += ('<calculation><scstep><energy><i name="e_fr_energy">99</i></energy></scstep>'
                  '<structure><crystal><varray name="basis"><v>4 0 0</v><v>0 4 0</v><v>0 0 20</v></varray></crystal></structure>'
                  '<varray name="forces">%s</varray><energy><i name="e_fr_energy">%g</i></energy>%s</calculation>'
                  % (_v(force), energy, extra))
    xml = ('<?xml version="1.0"?><modeling><parameters><separator name="electronic"><separator name="electronic spin">'
           '<i type="int" name="ISPIN">2</i></separator></separator></parameters>'
           '<atominfo><atoms>2</atoms><array name="atoms"><set><rc><c>Pt</c><c>1</c></rc><rc><c>O </c><c>2</c></rc></set></array></atominfo>'
           '<kpoints><varray name="kpointlist">%s</varray><varray name="weights">%s</varray></kpoints>'
           '<structure name="initialpos"><crystal><varray name="basis"><v>4 0 0</v><v>0 4 0</v><v>0 0 20</v></varray>'
           '<varray name="rec_basis"><v>0.25 0 0</v><v>0 0.25 0</v><v>0 0 0.05</v></varray></crystal>'
           '<varray name="positions"><v>0 0 0.1</v><v>0 0 0.2</v></varray>'
           '<varray type="logical" name="selective"><v type="logical"> F F F </v><v type="logical"> T T T </v></varray></structure>'
           '%s</modeling>' % (_v(kpoints), _v([(1/6,)]*6), calcs))
    (folder/'vasprun.xml').write_text(xml)
    return folder/'vasprun.xml'


def write_locpot(folder, efermi=-1.25):
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    nx, ny, nz = 2, 2, 10
    profile = [-3., -2., -1., 1., 3., 5., 3., 1., -1., -2.]
    values = [profile[k]+(0.5 if (i+j) % 2 else -0.5) for k in range(nz) for j in range(ny) for i in range(nx)]
    lines = ['slab', '1.0', '4 0 0', '0 4 0', '0 0 20', 'H', '1', 'Direct', '0 0 0.1', '', '%d %d %d' % (nx, ny, nz)]
    lines += [' '.join('%.6E' % v for v in values[n:n+5]) for n in range(0, len(values), 5)]
    (folder/'LOCPOT').write_text('\n'.join(lines)+'\n')
    (folder/'OUTCAR').write_text(' E-fermi :  %.4f     XC(G=0): -1.0\n' % efermi)
    return folder/'LOCPOT'


def write_doscar(folder):
    """DOSCAR (ISPIN 2, LORBIT 11) + POSCAR: Pt and O, E_F 1 eV, flat projections on -4..4 eV.

    Pt: 0.3 states/eV per d component and spin (s, p 0.1); O: 0.2 per p component."""
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    (folder/'POSCAR').write_text('PtO\n1\n4 0 0\n0 4 0\n0 0 20\nPt O\n1 1\nDirect\n0 0 0.1\n0 0 0.2\n')
    (folder/'INCAR').write_text('ISPIN = 2\nLORBIT = 11\n')
    grid = [-4+0.5*i for i in range(17)]
    lines = ['2 2 1 0', '1 1 1 1 1', '300', 'CAR', 'synthetic', '4 -4 %d %g 1' % (len(grid), EFERMI)]
    lines += ['%g %g %g %g %g' % (e, 1.0, 1.0, i, i) for i, e in enumerate(grid)]
    for values in ([0.1]*4+[0.3]*5, [0.05, 0.2, 0.2, 0.2]+[0.0]*5):
        lines.append('4 -4 %d %g 1' % (len(grid), EFERMI))
        for e in grid:
            lines.append('%g ' % e + ' '.join('%g %g' % (v, v) for v in values))
    (folder/'DOSCAR').write_text('\n'.join(lines)+'\n')
    return folder/'DOSCAR'
