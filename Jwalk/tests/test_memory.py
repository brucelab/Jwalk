#===============================================================================
#     This file is part of Jwalk.
#
#     Tests for the memory use of the surface: the grid holds its sphere counts as two-byte
#     integers, add_spheres adds them without arrays the size of the grid, prepare_grid does not
#     copy the grid twice, and -pairs runs no more workers than fit in the available memory. The
#     surface must be the same as the one the earlier float grid gave.
#
#     Run from the Jwalk directory with the launcher's virtual environment:
#
#         src/venv/bin/python -m unittest discover -s tests -v
#===============================================================================

import multiprocessing
import os
import sys
import unittest
from unittest import mock

import numpy as np

JWALK_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(JWALK_DIR, "src"))

from Jwalk import GridTools, PairTools, PDBTools, SASDTools

TEST_PDB = os.path.join(JWALK_DIR, "Examples", "test.pdb")


def reference_spheres(shape, centres):
    """The surface as add_spheres built it before: float64 grid, one bincount over the grid."""
    z_size, y_size, x_size = shape
    limit = np.array([x_size, y_size, z_size])
    full = np.zeros(shape)
    for r in sorted(centres):
        offsets = np.array([[x, y, z] for x in range(-r, r + 1) for y in range(-r, r + 1)
                            for z in range(-r, r + 1) if (x ** 2 + y ** 2 + z ** 2) <= (r ** 2)])
        voxels = (np.array(centres[r])[:, None, :] + offsets[None, :, :]).reshape(-1, 3)
        voxels = voxels[((voxels >= 0) & (voxels < limit)).all(axis=1)]
        full += np.bincount((voxels[:, 2] * y_size + voxels[:, 1]) * x_size + voxels[:, 0],
                            minlength=full.size).reshape(shape)
    return full


class Surface(unittest.TestCase):

    @classmethod
    def setUpClass(cls):
        cls.structure = PDBTools.read_PDB_file(TEST_PDB)

    def grid(self):
        return GridTools.makeGrid(self.structure, 1)

    def centres(self, grid, atoms=None):
        return GridTools.sphere_centres(grid, self.structure.atomList if atoms is None else atoms)

    def test_grid_is_int16(self):
        self.assertEqual(self.grid().fullMap.dtype, np.int16)

    def test_counts_equal_float_reference(self):
        grid = self.grid()
        centres = self.centres(grid)
        GridTools.add_spheres(grid, centres)
        np.testing.assert_array_equal(grid.fullMap, reference_spheres(grid.fullMap.shape, centres))
        self.assertGreater(int(grid.fullMap.max()), 1)

    def test_blocks_of_atoms(self):
        # more than one block of 2000 atoms per radius: the blocks add up as one array would
        grid = self.grid()
        centres = self.centres(grid)
        many = {r: c * (4000 // len(c) + 1) for r, c in centres.items()}
        GridTools.add_spheres(grid, many)
        np.testing.assert_array_equal(grid.fullMap, reference_spheres(grid.fullMap.shape, many))

    def test_remove_gives_surface_without_atoms(self):
        atoms = self.structure.atomList
        some = [a for a in atoms if a.res_no in ("21", "26", "60") and a.atom_name not in GridTools.BACKBONE]
        self.assertTrue(some)  # otherwise this test removes nothing and compares two equal surfaces
        rest = [a for a in atoms if a not in some]
        full = self.grid()
        GridTools.add_spheres(full, self.centres(full))
        GridTools.add_spheres(full, self.centres(full, some), -1)
        direct = self.grid()
        GridTools.add_spheres(direct, self.centres(direct, rest))
        np.testing.assert_array_equal(full.fullMap, direct.fullMap)
        self.assertGreaterEqual(int(full.fullMap.min()), 0)

    def test_overflow_raises(self):
        grid = self.grid()
        centre = [[s // 2 for s in grid.fullMap.shape[::-1]]]
        with self.assertRaises(OverflowError):
            GridTools.add_spheres(grid, {1: centre * 40000})

    def test_prepare_grid_is_occupied_uint8(self):
        grid = self.grid()
        GridTools.add_spheres(grid, self.centres(grid))
        occupied, _, _ = SASDTools.prepare_grid(grid, 1)
        self.assertEqual(occupied.dtype, np.uint8)
        np.testing.assert_array_equal(occupied, (grid.fullMap > 0).astype(np.uint8))


class Workers(unittest.TestCase):

    def test_limited_by_cpus_and_tasks(self):
        self.assertEqual(PairTools.worker_count(8, 3, 1000, available=2 ** 40), 3)
        self.assertEqual(PairTools.worker_count(8, 100, 1000, available=2 ** 40), 8)
        self.assertEqual(PairTools.worker_count(8, 0, 1000, available=2 ** 40), 1)

    def test_limited_by_memory(self):
        voxels = 850 * 10 ** 6   # the grid of 9Y6S or 8GLV
        per_worker = PairTools.WORKER_BYTES_PER_VOXEL * voxels + PairTools.WORKER_BYTES_FIXED
        self.assertEqual(PairTools.worker_count(32, 100, voxels, available=10 * per_worker), 5)
        self.assertEqual(PairTools.worker_count(32, 100, voxels, available=per_worker), 1)

    def test_reads_available_memory(self):
        self.assertGreater(PairTools.available_memory(), 0)
        # a grid far larger than the memory still gets one worker
        self.assertEqual(PairTools.worker_count(8, 100, 10 ** 15), 1)

    def test_falls_back_to_sysconf_without_proc_meminfo(self):
        # simulate a platform with no /proc/meminfo (e.g. macOS): available_memory() should
        # still find a positive figure via os.sysconf rather than giving up
        real_open = open
        def no_proc_meminfo(path, *args, **kwargs):
            if path == "/proc/meminfo":
                raise OSError("no such file")
            return real_open(path, *args, **kwargs)
        with mock.patch("builtins.open", side_effect=no_proc_meminfo):
            self.assertGreater(PairTools.available_memory(), 0)

    def test_worker_count_is_one_without_available_memory(self):
        # memory genuinely undeterminable on this platform: don't run an unmetered pool
        with mock.patch.object(PairTools, "available_memory", return_value=None):
            self.assertEqual(PairTools.worker_count(8, 100, 1000), 1)

    def test_worker_count_is_one_without_fork(self):
        # the memory estimate assumes workers share memory via fork; without it, don't trust it
        with mock.patch.object(multiprocessing, "get_all_start_methods", return_value=["spawn"]):
            self.assertEqual(PairTools.worker_count(8, 100, 1000, available=2 ** 40), 1)


if __name__ == "__main__":
    unittest.main()
