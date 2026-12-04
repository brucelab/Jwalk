#===============================================================================
#     This file is part of Jwalk.
#
#     Tests for -pairs: the SASDs of chosen residue pairs only. Each pair must come out exactly
#     (SASD, Euclidean distance and path) as in a full lysine run with -lys_sites set to the
#     pair's non-lysine ends, which is what -pairs replaces.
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
SRC_DIR = os.path.join(JWALK_DIR, "src")
EXAMPLES = os.path.join(JWALK_DIR, "Examples")
TEST_PDB = os.path.join(EXAMPLES, "test.pdb")
TEST_CIF = os.path.join(EXAMPLES, "test.cif")

sys.path.insert(0, SRC_DIR)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from Jwalk import PairTools
from test_ligand import run_jwalk
from test_lys_sites import run_jwalk_raw

# in Examples/test.pdb (chain A): ARG 60 and GLN 54 are exposed; 21, 26, 46, 77, 119, 125 are lysines
ARG, GLN = 60, 54
LYSINES = [21, 26, 46, 77, 119, 125]


def results(directory, structure):
    """{frozenset of two (chain, res)}: (sasd, euclidean, path lines)"""
    name = os.path.splitext(os.path.basename(structure))[0]
    rows = []
    with open(os.path.join(directory, "Jwalk_results", name + "_crosslink_list.txt")) as f:
        next(f)
        for line in f:
            col = line.split()
            ends = []
            for atom in col[2:4]:
                _, num, chain, _ = atom.rsplit("-", 3)
                ends.append((chain, int(num)))
            rows.append((frozenset(ends), col[4], col[5]))
    paths, current = [], None
    with open(os.path.join(directory, "Jwalk_results", name + "_crosslinks.pdb")) as f:
        for line in f:
            if line.startswith("MODEL"):
                current = []
            elif line.startswith("END"):
                paths.append(current)
            else:
                current.append(line)
    return {k: (s, e, paths[i]) for i, (k, s, e) in enumerate(rows)}


def key(*sites):
    return frozenset(("A", s) for s in sites)


class ParsePairs(unittest.TestCase):

    def test_list(self):
        self.assertEqual(PairTools.parse_pairs("A:58-A:156,B:7-Si:-3"),
                         [(("58", "A"), ("156", "A")), (("7", "B"), ("-3", "Si"))])

    def test_file_with_comments_repeats_and_reverse(self):
        text = "A:1-A:2  # first\nA:2-A:1\n\nB:3-B:4, A:1-A:2\n"
        self.assertEqual(PairTools.parse_pairs(text), [(("1", "A"), ("2", "A")), (("3", "B"), ("4", "B"))])

    def test_no_chain_and_negative_numbers(self):
        self.assertEqual(PairTools.parse_pairs(":5-:-7,A:-1-A:-2"),
                         [(("5", " "), ("-7", " ")), (("-1", "A"), ("-2", "A"))])

    def test_bad_entries_are_named(self):
        with self.assertRaises(ValueError) as cm:
            PairTools.parse_pairs("A:1-A:2,A:3,A:4-A:4,A5-A6")
        for word in ("A:3", "A:4-A:4", "A5-A6"):
            self.assertIn(word, str(cm.exception))


class SameAsFullRuns(unittest.TestCase):

    def setUp(self):
        self.dirs = []

    def tearDown(self):
        for d in self.dirs:
            shutil.rmtree(d, ignore_errors=True)

    def run_ok(self, structure, *options):
        directory, out = run_jwalk(structure, *options)
        self.dirs.append(directory)
        return results(directory, structure), out

    def check(self, structure, *options):
        kk = [(LYSINES[i], LYSINES[j]) for i in range(len(LYSINES)) for j in range(i + 1, len(LYSINES))]
        mixed = [(ARG, k) for k in LYSINES] + [(GLN, k) for k in LYSINES[:3]]
        both = [(ARG, GLN)]
        text = ",".join("A:%d-A:%d" % p for p in kk + mixed + both)
        got, out = self.run_ok(structure, "-pairs", text, *options)

        plain, _ = self.run_ok(structure, *options)
        arg, _ = self.run_ok(structure, "-lys_sites", "A:%d" % ARG, *options)
        gln, _ = self.run_ok(structure, "-lys_sites", "A:%d" % GLN, *options)
        two, _ = self.run_ok(structure, "-lys_sites", "A:%d,A:%d" % (ARG, GLN), *options)

        expected = {}
        for p in kk:
            expected[key(*p)] = plain.get(key(*p))
        for p in mixed:
            expected[key(*p)] = (arg if p[0] == ARG else gln).get(key(*p))
        expected[key(*both[0])] = two.get(key(*both[0]))
        self.assertEqual(got, {k: v for k, v in expected.items() if v is not None})
        self.assertGreater(len(got), 20)
        self.assertIn("%d SASDs calculated" % len(got), out)

    def test_pdb(self):
        self.check(TEST_PDB)

    def test_pdb_ligand(self):
        self.check(TEST_PDB, "-ligand")

    def test_cif(self):
        self.check(TEST_CIF)

    def test_several_cpus_same_as_one(self):
        text = "A:%d-A:21,A:%d-A:26,A:21-A:26,A:%d-A:%d" % (ARG, GLN, ARG, GLN)
        one, _ = self.run_ok(TEST_PDB, "-pairs", text)
        four, _ = self.run_ok(TEST_PDB, "-pairs", text, "-ncpus", "4")
        self.assertEqual(one, four)


class SharedSurface(unittest.TestCase):
    """A group's surface made from the shared lysine surface equals the one rebuilt from all atoms."""

    def rebuilt(self, structure, grid, subs, legacy):
        """what a full run with -lys_sites subs builds: rename, mark C-alphas, build the surface"""
        from Jwalk import GridTools
        original = [(a, a.res) for a in structure.atomList if (a.res_no, a.chain) in subs]
        for a, _ in original:
            a.res = "LYS"
        try:
            surface = grid.copy()
            aa_CA, _ = GridTools.markCAlphas(surface, structure, "LYS", "LYS")
            GridTools.generate_solvent_accessible_surface(surface, structure, aa_CA, aa_CA,
                                                          legacy_spheres=legacy)
        finally:
            for a, res in original:
                a.res = res
        return surface, aa_CA

    def check(self, path, ligand):
        from Jwalk import GridTools, PDBTools
        import numpy
        structure = PDBTools.read_PDB_file(path, hetatm=ligand)
        grid = GridTools.makeGrid(structure, 1)
        cas = [(a.res_no, a.chain) for a in structure.atomList if a.atom_name == "CA" and a.res != "LYS"]
        sets = [frozenset([s]) for s in cas] + [frozenset(cas[i:i + 2]) for i in range(0, len(cas) - 1, 7)]
        sets.append(frozenset())
        for legacy in (False, True):
            PairTools.init_worker(*PairTools.shared_data(structure, grid, set(cas), "LYS", 60, 1, legacy))
            for subs in sets:
                got, got_CA = PairTools.group_surface(subs)
                want, want_CA = self.rebuilt(structure, grid, subs, legacy)
                self.assertTrue(numpy.array_equal(got.fullMap, want.fullMap), (path, sorted(subs), legacy))
                self.assertEqual(list(got_CA.items()), list(want_CA.items()), (path, sorted(subs)))
        self.assertGreater(len(sets), 50)

    def test_pdb(self):
        self.check(TEST_PDB, False)

    def test_pdb_ligand(self):
        self.check(TEST_PDB, True)

    def test_cif(self):
        self.check(TEST_CIF, False)


class Messages(unittest.TestCase):

    def setUp(self):
        self.dirs = []

    def tearDown(self):
        for d in self.dirs:
            shutil.rmtree(d, ignore_errors=True)

    def test_missing_residue_is_reported_and_others_kept(self):
        directory, result = run_jwalk_raw(TEST_PDB, "-pairs", "A:21-A:26,A:21-B:5")
        self.dirs.append(directory)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("no SASD for A:21-B:5: not in the structure", result.stderr)
        self.assertEqual(set(results(directory, TEST_PDB)), {key(21, 26)})

    def test_bad_list_is_a_usage_error(self):
        directory, result = run_jwalk_raw(TEST_PDB, "-pairs", "A:21,A:26")
        self.dirs.append(directory)
        self.assertEqual(result.returncode, 2)
        self.assertIn("A:21", result.stderr)

    def test_not_with_includebugs(self):
        directory, result = run_jwalk_raw(TEST_PDB, "-pairs", "A:21-A:26", "-includebugs")
        self.dirs.append(directory)
        self.assertEqual(result.returncode, 2)
        self.assertIn("not allowed with -includebugs", result.stderr)


if __name__ == "__main__":
    unittest.main()
