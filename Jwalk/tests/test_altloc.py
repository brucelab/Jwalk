#===============================================================================
#     This file is part of Jwalk.
#
#     Tests for alternate conformations: Jwalk uses the first conformation in the file, the one
#     XLinkDB measures its distances on, and with -includebugs Biopython's choice (the highest
#     occupancy), as the original Jwalk did.
#
#     Run from the Jwalk directory with the launcher's virtual environment:
#
#         src/venv/bin/python -m unittest discover -s tests -v
#===============================================================================

import os
import shutil
import sys
import tempfile
import unittest

JWALK_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(JWALK_DIR, "src"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from Jwalk import PDBTools
from test_lys_sites import run_jwalk_raw


def atom(serial, name, alt, res, chain, num, x, y, z, occ, elem):
    return "ATOM  %5d %-4s%1s%3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s\n" % (
        serial, " " + name if len(name) < 4 else name, alt, res, chain, num, x, y, z, occ, 20.0, elem)


# LYS 1: CA in conformations A (occupancy 0.40) and B (0.60). Residue 2 is SER in conformation A
# and ALA in B (one residue number, two residue types). LYS 3 has a single conformation.
PDB = "".join([
    atom(1, "N", " ", "LYS", "A", 1, 0.0, 0.0, 0.0, 1.0, "N"),
    atom(2, "CA", "A", "LYS", "A", 1, 1.0, 0.0, 0.0, 0.40, "C"),
    atom(3, "CA", "B", "LYS", "A", 1, 1.0, 2.0, 0.0, 0.60, "C"),
    atom(4, "C", " ", "LYS", "A", 1, 2.0, 0.0, 0.0, 1.0, "C"),
    atom(5, "N", "A", "SER", "A", 2, 3.0, 0.0, 0.0, 0.50, "N"),
    atom(6, "CA", "A", "SER", "A", 2, 4.0, 0.0, 0.0, 0.50, "C"),
    atom(7, "OG", "A", "SER", "A", 2, 4.0, 1.0, 0.0, 0.50, "O"),
    atom(8, "N", "B", "ALA", "A", 2, 3.0, 0.5, 0.0, 0.50, "N"),
    atom(9, "CA", "B", "ALA", "A", 2, 4.0, 0.5, 0.0, 0.50, "C"),
    atom(10, "N", " ", "LYS", "A", 3, 10.0, 0.0, 0.0, 1.0, "N"),
    atom(11, "CA", " ", "LYS", "A", 3, 11.0, 0.0, 0.0, 1.0, "C"),
    "END\n",
])


class FirstConformation(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.dir = tempfile.mkdtemp(prefix="jwalk_altloc_")
        cls.pdb = os.path.join(cls.dir, "alt.pdb")
        with open(cls.pdb, "w") as f:
            f.write(PDB)

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.dir, ignore_errors=True)

    def atoms(self, **options):
        s = PDBTools.read_PDB_file(self.pdb, **options)
        return {(a.res_no, a.atom_name): a for a in s.atomList}

    def test_first_conformation_by_default(self):
        a = self.atoms()
        self.assertEqual((a["1", "CA"].x, a["1", "CA"].y), (1.0, 0.0))   # A, though B has more occupancy
        self.assertEqual(a["2", "CA"].res, "SER")                       # the first residue type
        self.assertIn(("2", "OG"), a)

    def test_highest_occupancy_as_before(self):
        a = self.atoms(first_conformation=False)
        self.assertEqual((a["1", "CA"].x, a["1", "CA"].y), (1.0, 2.0))   # B, the higher occupancy

    def test_one_atom_per_name(self):
        s = PDBTools.read_PDB_file(self.pdb)
        names = [(a.res_no, a.atom_name) for a in s.atomList]
        self.assertEqual(len(names), len(set(names)))

    def run_euclidean(self, *options):
        directory, result = run_jwalk_raw(self.pdb, "-max_dist", "60", *options)
        try:
            self.assertEqual(result.returncode, 0, result.stderr)
            path = os.path.join(directory, "Jwalk_results", "alt_crosslink_list.txt")
            with open(path) as f:
                rows = [line.split() for line in f][1:]
            return {(r[2], r[3]): float(r[5]) for r in rows}
        finally:
            shutil.rmtree(directory, ignore_errors=True)

    def test_jwalk_euclidean_uses_first_conformation(self):
        # LYS 1 CA (A: 1,0,0) to LYS 3 CA (11,0,0) is 10.0; with B (1,2,0) it would be 10.2
        rows = self.run_euclidean()
        self.assertEqual([round(v, 3) for v in rows.values()], [10.0])

    def test_includebugs_keeps_highest_occupancy(self):
        rows = self.run_euclidean("-includebugs")
        self.assertEqual([round(v, 3) for v in rows.values()], [round((10.0 ** 2 + 2.0 ** 2) ** 0.5, 3)])


if __name__ == "__main__":
    unittest.main()
