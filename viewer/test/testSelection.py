import unittest
from io import StringIO
from p4vasp.Selection import *
from p4vasp.Structure import Structure

class TestSelection(unittest.TestCase):
    def testEncodeSimple(self):
        selection=Selection()
        self.assertEqual(selection.encodeSimple([(1,0,0,0)]),"2")

    def testZeroBasedSelectionKeepsPeriodicOffsetsAndLegacyParsing(self):
        structure=Structure()
        structure.read(StringIO('example\n1\n1 0 0\n0 1 0\n0 0 1\nCu Cr\n2 1\nDirect\n0 0 0\n.1 0 0\n.2 0 0\n'))
        picked=Selection('Cu:0-1 (1 -1 0) #1:0',structure,index_base=0)
        self.assertEqual(list(picked),[(0,0,0,0),(1,0,0,0),(2,1,-1,0)])
        self.assertEqual(Selection(picked.encode(structure),structure,index_base=0),picked)
        self.assertEqual(Selection('1-2 (1 -1 0) 3',structure),picked)
        self.assertEqual(shift_selection_indices('Cu:0-1 (1 -1 0) #1:0',1),
                         'Cu:1-2 (1 -1 0) #2:1')

if __name__ == '__main__':
    unittest.main()
