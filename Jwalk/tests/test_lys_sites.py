#===============================================================================
#     This file is part of Jwalk.
#
#     Tests for -lys_sites: chain:residue sites that Jwalk treats as lysine whatever
#     residue they are in the file (a crosslinked lysine aligned to another residue of
#     a homologous structure). The renamed run must give the same results as a file in
#     which those residues were renamed to LYS, the workaround it replaces, and -surface
#     must look the sites up in freesasa's output under their name in the file.
#
#     Run from the Jwalk directory with the launcher's virtual environment:
#
#         src/venv/bin/python -m unittest discover -s tests -v
#
#     The -surface tests are skipped when freesasa is not on the PATH.
#===============================================================================

import os
import shutil
import subprocess
import sys
import tempfile
import unittest

JWALK_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC_DIR = os.path.join(JWALK_DIR, "src")
EXAMPLES = os.path.join(JWALK_DIR, "Examples")
TEST_PDB = os.path.join(EXAMPLES, "test.pdb")
TEST_CIF = os.path.join(EXAMPLES, "test.cif")
JWALK_SCRIPT = os.path.join(SRC_DIR, "Jwalk", "jwalk")

sys.path.insert(0, SRC_DIR)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from Jwalk import PDBTools
from test_ligand import run_jwalk, read_crosslink_list

HAVE_FREESASA = shutil.which("freesasa") is not None

# in Examples/test.pdb (chain A): ARG 60 and GLN 54 are exposed, LYS 21 is a lysine
ARG, GLN, LYS = "60", "54", "21"


def renamed_copy(pdb, sites, directory):
    """A copy of a PDB file with the residues at sites renamed to LYS, as the converter workaround does."""
    out = os.path.join(directory, os.path.basename(pdb))
    with open(pdb) as f, open(out, "w") as g:
        for line in f:
            if line.startswith(("ATOM", "HETATM")) and (line[22:26].strip(), line[21]) in sites:
                line = line[:17] + "LYS" + line[20:]
            g.write(line)
    return out


def sites_in(result):
    """The residues (res_no, chain) that are an end of some crosslink."""
    ends = set()
    for pair in result:
        for atom in pair:
            _, num, chain, _ = atom.split("-")
            ends.add((num, chain))
    return ends


def run_jwalk_raw(pdb, *options):
    directory = tempfile.mkdtemp(prefix="jwalk_test_")
    shutil.copy(pdb, directory)
    env = dict(os.environ, PYTHONPATH=SRC_DIR)
    result = subprocess.run([sys.executable, JWALK_SCRIPT, "-i", os.path.basename(pdb), "-ncpus", "1"]
                            + list(options), cwd=directory, env=env, capture_output=True, text=True)
    return directory, result


class ParseSites(unittest.TestCase):

    def test_command_line_list(self):
        self.assertEqual(PDBTools.parse_lys_sites("A:33,G:105,Si:49"), [("33", "A"), ("105", "G"), ("49", "Si")])

    def test_file_with_lines_spaces_and_comments(self):
        text = "A:33\n# a comment\nG:105, Si:49   # chain Si\n\nA:33\n"
        self.assertEqual(PDBTools.parse_lys_sites(text), [("33", "A"), ("105", "G"), ("49", "Si")])

    def test_case_of_chain_is_kept(self):
        self.assertEqual(PDBTools.parse_lys_sites("Si:49,SI:49"), [("49", "Si"), ("49", "SI")])

    def test_no_chain_and_negative_number(self):
        self.assertEqual(PDBTools.parse_lys_sites(":56,A:-3"), [("56", " "), ("-3", "A")])

    def test_bad_entries_are_named(self):
        with self.assertRaises(ValueError) as cm:
            PDBTools.parse_lys_sites("A:33,G105,B:1x")
        self.assertIn("G105", str(cm.exception))
        self.assertIn("B:1x", str(cm.exception))


class ApplySites(unittest.TestCase):

    def test_every_atom_renamed_and_originals_reported(self):
        s = PDBTools.read_PDB_file(TEST_PDB)
        before = {(a.res_no, a.chain): a.res for a in s.atomList}
        renamed, missing, no_ca = PDBTools.apply_lys_sites(s, [(ARG, "A"), (GLN, "A"), (LYS, "A"), ("9999", "A"), (ARG, "B")])
        self.assertEqual(renamed, {(ARG, "A"): "ARG", (GLN, "A"): "GLN", (LYS, "A"): "LYS"})
        self.assertEqual(missing, [("9999", "A"), (ARG, "B")])
        self.assertEqual(no_ca, [])
        for a in s.atomList:
            key = (a.res_no, a.chain)
            self.assertEqual(a.res, "LYS" if key in renamed else before[key])
        # the side chain keeps its atoms, e.g. the guanidinium carbon of the arginine
        self.assertIn("CZ", [a.atom_name for a in s.atomList if (a.res_no, a.chain) == (ARG, "A")])

    def test_two_character_chain(self):
        s = PDBTools.read_PDB_file(TEST_PDB)
        for a in s.atomList:
            a.chain = "Si"
        renamed, missing, _ = PDBTools.apply_lys_sites(s, [(ARG, "Si"), (ARG, "SI")])
        self.assertEqual(renamed, {(ARG, "Si"): "ARG"})
        self.assertEqual(missing, [(ARG, "SI")])

    def test_site_without_ca(self):
        s = PDBTools.read_PDB_file(TEST_PDB)
        s.atomList = s.atomList[[not (a.res_no == ARG and a.atom_name == "CA") for a in s.atomList]]
        _, _, no_ca = PDBTools.apply_lys_sites(s, [(ARG, "A")])
        self.assertEqual(no_ca, [(ARG, "A")])


class CommandLine(unittest.TestCase):

    def setUp(self):
        self.dirs = []

    def tearDown(self):
        for d in self.dirs:
            shutil.rmtree(d, ignore_errors=True)

    def run_ok(self, pdb, *options):
        directory, out = run_jwalk(pdb, *options)
        self.dirs.append(directory)
        return read_crosslink_list(directory, pdb), out

    def test_same_as_renamed_file(self):
        sites = {(ARG, "A"), (GLN, "A")}
        listed, out = self.run_ok(TEST_PDB, "-lys_sites", "A:%s,A:%s" % (ARG, GLN))
        self.assertIn("treating as LYS: A:%s (ARG), A:%s (GLN)" % (ARG, GLN), out)
        tmp = tempfile.mkdtemp(prefix="jwalk_test_")
        self.dirs.append(tmp)
        converted, _ = self.run_ok(renamed_copy(TEST_PDB, sites, tmp))
        self.assertEqual(listed, converted)
        plain, _ = self.run_ok(TEST_PDB)
        self.assertTrue(sites <= sites_in(listed))
        self.assertFalse(sites & sites_in(plain))
        self.assertGreater(len(listed), len(plain))

    def test_cif_same_as_pdb(self):
        site = "A:%s,A:%s" % (ARG, GLN)
        from_pdb, _ = self.run_ok(TEST_PDB, "-lys_sites", site)
        from_cif, _ = self.run_ok(TEST_CIF, "-lys_sites", site)
        self.assertEqual({tuple(sorted(k)): v for k, v in from_pdb.items()},
                         {tuple(sorted(k)): v for k, v in from_cif.items()})

    def test_file_of_sites_same_as_list(self):
        tmp = tempfile.mkdtemp(prefix="jwalk_test_")
        self.dirs.append(tmp)
        path = os.path.join(tmp, "sites.txt")
        with open(path, "w") as f:
            f.write("# sites\nA:%s\nA:%s\n" % (ARG, GLN))
        from_file, _ = self.run_ok(TEST_PDB, "-lys_sites", path)
        from_list, _ = self.run_ok(TEST_PDB, "-lys_sites", "A:%s,A:%s" % (ARG, GLN))
        self.assertEqual(from_file, from_list)

    def test_missing_site_is_a_warning(self):
        directory, result = run_jwalk_raw(TEST_PDB, "-lys_sites", "A:%s,B:5" % ARG)
        self.dirs.append(directory)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("B:5", result.stderr)
        self.assertIn("not found", result.stderr)
        self.assertIn((ARG, "A"), sites_in(read_crosslink_list(directory, TEST_PDB)))

    def test_bad_list_is_a_usage_error(self):
        directory, result = run_jwalk_raw(TEST_PDB, "-lys_sites", "A33")
        self.dirs.append(directory)
        self.assertEqual(result.returncode, 2)
        self.assertIn("A33", result.stderr)

    @unittest.skipUnless(HAVE_FREESASA, "freesasa not on PATH")
    def test_surface_finds_renamed_site_exposed(self):
        for structure in (TEST_PDB, TEST_CIF):
            result, out = self.run_ok(structure, "-surface", "-lys_sites", "A:%s" % ARG)
            self.assertNotIn("Residue %s-A-LYS is buried" % ARG, out, structure)
            self.assertIn((ARG, "A"), sites_in(result), structure)


if __name__ == "__main__":
    unittest.main()
