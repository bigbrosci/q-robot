"""Rutile and anatase sites (1.18.0) without ASE: atom counts and Ti-O bond lengths."""
import itertools
import math
import os
import sys
import unittest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'lib'))
from p4vasp.bulk_geometry import CRYSTALS, oxide_sites, parameters  # noqa: E402


def cartesian(cell, f):
    return [sum(f[i]*cell[i][k] for i in range(3)) for k in range(3)]


def metal_oxygen(cell, sites):
    """The six shortest M-X distances around the first metal atom."""
    metal = cartesian(cell, sites[0][1])
    found = []
    for kind, f in sites:
        if kind != 1:
            continue
        for n in itertools.product((-1, 0, 1), repeat=3):
            p = cartesian(cell, [f[i]+n[i] for i in range(3)])
            found.append(math.dist(p, metal))
    return sorted(found)[:6]


class OxideTest(unittest.TestCase):
    def test_tio2_bonds(self):
        for crystal, a, c, u, primitive, count, short, long in [
                ('rutile', 4.594, 2.959, 0.305, True, 6, 1.948, 1.982),
                ('anatase', 3.785, 9.514, 0.208, True, 6, 1.934, 1.979),
                ('anatase', 3.785, 9.514, 0.208, False, 12, 1.934, 1.979)]:
            with self.subTest(crystal=crystal, primitive=primitive):
                cell, sites = oxide_sites(crystal, a, c, u, primitive)
                self.assertEqual(len(sites), count)
                self.assertEqual(sum(k for k, _ in sites), count*2//3)
                d = metal_oxygen(cell, sites)
                for value in d[:4]:
                    self.assertAlmostEqual(value, short, places=2)
                for value in d[4:]:
                    self.assertAlmostEqual(value, long, places=2)

    def test_parameters(self):
        self.assertEqual(CRYSTALS['anatase'], ('a', 'c', 'u'))
        values = parameters({'name': 'TiO2', 'crystal': 'rutile', 'a': '4.594', 'c': '2.959', 'u': '0.305'})[3]
        self.assertEqual(values, {'a': 4.594, 'c': 2.959, 'u': 0.305})
        with self.assertRaises(ValueError):
            parameters({'name': 'TiO2', 'crystal': 'anatase', 'a': '3.785', 'c': '9.514'})


if __name__ == '__main__':
    unittest.main()
