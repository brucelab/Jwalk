#===============================================================================
#     This file is part of Jwalk.
#
#     -pairs: the SASDs of chosen residue pairs only, each exactly as the full lysine run with
#     -lys_sites set to that pair's non-lysine ends would give it, without computing every other
#     lysine pair of the structure.
#
#     The structure is read and the grid made once. Renaming a residue to LYS moves no atom, so
#     the grid (sized and placed from the atoms) is the same for every pair. Pairs are grouped by
#     the set of their ends that are not lysines; each group gets one solvent accessible surface,
#     with the side chains of every lysine and of those ends left out, as a full run would make
#     it. Each pair then needs only the searches from its two ends.
#
#     The surface counts, for each voxel, the atom spheres covering it. The lysine surface is
#     built once; a group's surface is a copy of it with the spheres of its own sites' side
#     chains taken away, which is the same array the full run builds from all its atoms.
#===============================================================================

import gc
import multiprocessing
import os
import re
from collections import OrderedDict
from concurrent.futures import ProcessPoolExecutor
from concurrent.futures.process import BrokenProcessPool

from Jwalk import GridTools, SASDTools

_SITE = r"([^:\s]*):(-?\d+(?:\^\S+)?)"
_PAIR = re.compile(r"^%s-%s$" % (_SITE, _SITE))


def parse_pairs(text):

    """

    Reads a list of residue pairs, e.g. "A:58-A:156, B:7-Si:-3", separated by commas, white space
    or new lines; anything after a # on a line is a comment. Each end is chain:residue as for
    -lys_sites (":56" is residue 56 of a structure with no chain letters).

    Returns a list of ((res_no, chain), (res_no, chain)) in the order given, without repeats (a
    pair and its reverse are the same pair). Raises ValueError naming the entries that are not
    chain:residue-chain:residue or that join a residue to itself.

    Arguments:

       *text*
           the list, as given on the command line or read from a file

    """

    pairs, seen, bad = [], set(), []
    for line in text.splitlines():
        for word in re.split(r"[,\s]+", line.split("#")[0]):
            if not word:
                continue
            match = _PAIR.match(word)
            if not match:
                bad.append(word)
                continue
            a = (match.group(2), match.group(1) or " ")
            b = (match.group(4), match.group(3) or " ")
            if a == b:
                bad.append(word)
                continue
            if frozenset((a, b)) not in seen:
                seen.add(frozenset((a, b)))
                pairs.append((a, b))
    if bad:
        raise ValueError("not chain:residue-chain:residue of two residues (e.g. A:58-A:156): "
                         + ", ".join(bad))
    return pairs


def ordered(start, end):
    """The (first, second) residue order of a sasd key, as SASDTools.calculate_SASDs makes it."""
    if start[1] < end[1]:
        return start, end
    if end[1] < start[1]:
        return end, start
    return (start, end) if SASDTools.res_no_key(start[0]) < SASDTools.res_no_key(end[0]) else (end, start)


def available_memory():
    """
    Bytes of memory available to new processes, or None if that can't be determined.

    Reads MemAvailable from /proc/meminfo on Linux. Elsewhere (e.g. macOS), falls back to
    os.sysconf, which reports free physical pages rather than Linux's more conservative
    "available" figure (free pages the kernel could reclaim, such as cache, without
    swapping) -- so it can allow a few more or fewer workers than Linux would for the same
    free memory, but it is the best estimate those platforms expose.
    """
    try:
        with open("/proc/meminfo") as f:
            for line in f:
                if line.startswith("MemAvailable:"):
                    return int(line.split()[1]) * 1024
    except (OSError, ValueError, IndexError):
        pass
    try:
        return os.sysconf("SC_AVPHYS_PAGES") * os.sysconf("SC_PAGE_SIZE")
    except (ValueError, OSError, AttributeError):
        pass
    return None


# memory a worker needs beyond the shared data: its group's surface (the grid's type), the
# occupied grid of the search (one byte a voxel), and a fixed allowance for the searches
WORKER_BYTES_PER_VOXEL = GridTools.GRID_TYPE(0).itemsize + 1
WORKER_BYTES_FIXED = 512 * 2 ** 20


def worker_count(ncpus, tasks, voxels, available=None, share=0.5):

    """

    Returns the number of worker processes: at most ncpus and tasks, and no more than fit in
    share of the available memory (always at least 1), so that a very large structure runs
    with fewer workers instead of running the machine out of memory.

    Returns 1 (instead of an unmetered ncpus-sized pool) if the available memory can't be
    determined, or if this platform has no "fork" start method: the memory estimate assumes
    workers share the parent's memory rather than each getting their own copy of it, which
    only holds under fork.

    """
    n = max(1, min(ncpus, tasks))
    if "fork" not in multiprocessing.get_all_start_methods():
        return 1
    if available is None:
        available = available_memory()
    if available is None:
        return 1
    per_worker = WORKER_BYTES_PER_VOXEL * voxels + WORKER_BYTES_FIXED
    n = max(1, min(n, int(share * available // per_worker)))
    return n


# data shared by every group, set once per worker process
shared = {}


def init_worker(base, base_CA, ca_atoms, site_atoms, aa, max_dist, vox, legacy_spheres):
    shared.update(base=base, base_CA=base_CA, ca_atoms=ca_atoms, site_atoms=site_atoms, aa=aa,
                  max_dist=max_dist, vox=vox, legacy_spheres=legacy_spheres)


def shared_data(structure, grid, sites, aa, max_dist, vox, legacy_spheres):

    """

    Returns the arguments of init_worker: the lysine surface on a copy of grid, as a full run
    without substitutions builds it, its C-alphas, every CA atom in file order, and the atoms of
    each site in sites (the (res_no, chain) of every end that is substituted in some group).

    """
    base = grid.copy()
    base_CA, _ = GridTools.markCAlphas(base, structure, aa, aa)
    base = GridTools.generate_solvent_accessible_surface(base, structure, base_CA, base_CA,
                                                         legacy_spheres=legacy_spheres)
    ca_atoms = [atom for atom in structure.atomList if atom.atom_name == "CA" and atom.is_polymer]
    site_atoms = {}
    for atom in structure.atomList:
        if (atom.res_no, atom.chain) in sites and atom.is_polymer:
            site_atoms.setdefault((atom.res_no, atom.chain), []).append(atom)
    return base, base_CA, ca_atoms, site_atoms, aa, max_dist, vox, legacy_spheres


def group_surface(subs):

    """

    Returns (surface, aa_CA) for a group whose sites subs are treated as the crosslinked type:
    what GridTools.markCAlphas and generate_solvent_accessible_surface give in a full run with
    those sites renamed, made from the shared lysine surface (shared['base']) by removing the
    spheres of the side chain atoms that the renaming leaves out.

    """
    aa, base_CA = shared['aa'], shared['base_CA']
    if not subs:
        return shared['base'], base_CA

    # markCAlphas with the sites renamed: every CA of the crosslinked type, in file order; a key
    # keeps the place of its first CA and the position of its last, as an OrderedDict does
    aa_CA = OrderedDict()
    for atom in shared['ca_atoms']:
        site = (atom.res_no, atom.chain)
        if site in subs or atom.res == aa:
            pos = GridTools.mapGridPosition(shared['base'], atom)
            aa_CA[atom.res_no, atom.chain, aa] = [pos[0], pos[1], pos[2]]

    # side chain atoms the renaming leaves out of the surface that the lysine surface has
    removed = [atom for site in subs for atom in shared['site_atoms'].get(site, ())
               if atom.atom_name not in GridTools.BACKBONE and (site[0], site[1], aa) in aa_CA
               and not (atom.res == aa and (site[0], site[1], aa) in base_CA)]
    surface = shared['base'].copy()
    GridTools.add_spheres(surface, GridTools.sphere_centres(surface, removed, shared['legacy_spheres']),
                          -1)
    return surface, aa_CA


def group_task(task):
    """Surface and searches for one group: task is (substituted sites, pairs of the group)."""
    subs, pairs = task
    dens_map, aa_CA = group_surface(subs)

    # residues of a group are looked up by (res_no, chain); keys of aa_CA also carry the name
    key = OrderedDict(((k[0], k[1]), k) for k in aa_CA)
    position = {site: i for i, site in enumerate(key)}  # the order the full run searches in
    ends = OrderedDict()
    for a, b in pairs:
        ends.setdefault(a, []).append(b)
        ends.setdefault(b, []).append(a)
    needed = OrderedDict((key[s], aa_CA[key[s]]) for s in sorted(ends, key=position.get))
    voxels, _ = GridTools.find_surface_voxels(needed, dens_map, False)

    grid = SASDTools.prepare_grid(dens_map, shared['vox'])
    found = {}  # (start site, end site) -> (sasd, path) from the search started at start
    for s in needed:
        if s not in voxels:
            continue  # buried: no surface voxels, as in the full run
        partners = [key[t] for t in ends[(s[0], s[1])] if key[t] in voxels]
        if not partners:
            continue
        results = SASDTools.calculate_specific_SASDs(s, partners, voxels, voxels, None, needed, needed,
                                                     shared['max_dist'], shared['vox'], grid)
        for t, xl in zip(partners, results):
            for (_, _, d), path in xl.items():
                found[s, t] = (d, path)

    out = []
    for a, b in pairs:
        ka, kb = key[a], key[b]
        candidates = [(found[x, y], position[x[:2]]) for x, y in ((ka, kb), (kb, ka)) if (x, y) in found]
        if not candidates:
            continue
        # the shorter of the two directions; on a tie the search that the full run does later
        # wins, as its result replaces the earlier one there
        (d, path), _ = min(candidates, key=lambda c: (c[0][0], -c[1]))
        first, second = ordered(ka, kb)
        out.append(((a, b), (first, second, d), path))
    return out


def calculate_pairs(structure, pairs, vox, max_dist, ncpus, aa="LYS", legacy_spheres=False):

    """

    Returns (sasds, dens_map, skipped): sasds is {(res1, res2, sasd): path} in the order of pairs,
    with res keys and path as the full run makes them; dens_map is the grid, for writing paths;
    skipped lists the pairs with no SASD (an end without a CA, buried, or beyond max_dist), as
    (pair, reason).

    Arguments:

       *structure*
           BioPy_Structure, with any -lys_sites already applied
       *pairs*
           list from parse_pairs
       *vox*, *max_dist*, *ncpus*
           as for the full run
       *aa*
           residue type whose side chains are left out of every surface (LYS)
       *legacy_spheres*
           as for generate_solvent_accessible_surface

    """

    has_ca, names = set(), {}
    for atom in structure.atomList:
        if not atom.is_polymer:
            continue
        site = (atom.res_no, atom.chain)
        names.setdefault(site, atom.res)
        if atom.atom_name == "CA":
            has_ca.add(site)

    skipped, groups = [], OrderedDict()
    for pair in pairs:
        missing = [s for s in pair if s not in names]
        no_ca = [s for s in pair if s in names and s not in has_ca]
        if missing or no_ca:
            skipped.append((pair, "not in the structure" if missing else "no CA atom"))
            continue
        subs = frozenset(s for s in pair if names[s] != aa)
        groups.setdefault(subs, []).append(pair)

    grid = GridTools.makeGrid(structure, vox)
    initargs = shared_data(structure, grid, set().union(*groups), aa, max_dist, vox, legacy_spheres)
    tasks = list(groups.items())
    workers = worker_count(ncpus, len(tasks), grid.fullMap.size)
    if workers > 1:
        # the workers share the parent's memory until they write to it; the garbage collector
        # would write to every object of the structure (millions for a large one) in each
        # worker, so the objects made so far are kept out of its reach while the workers run.
        # Sharing this way needs fork: worker_count's memory estimate does not include a copy
        # of initargs, which spawn/forkserver would send each worker instead of sharing it.
        try:
            mp_context = multiprocessing.get_context("fork")
        except ValueError:
            mp_context = None  # fork unavailable on this platform; fall back to its default
        gc.collect()
        gc.freeze()
        try:
            with ProcessPoolExecutor(workers, mp_context=mp_context, initializer=init_worker,
                                     initargs=initargs) as pool:
                try:
                    results = list(pool.map(group_task, tasks, chunksize=1))
                except BrokenProcessPool as e:
                    # a worker died without reporting a result (e.g. killed for memory);
                    # multiprocessing.Pool.imap would hang here instead of raising
                    raise RuntimeError("a Jwalk worker process ended unexpectedly, likely killed "
                                       "for memory; try fewer -ncpus or a smaller structure") from e
        finally:
            gc.unfreeze()
    else:
        try:
            init_worker(*initargs)
            results = [group_task(t) for t in tasks]
        finally:
            shared.clear()  # otherwise this process keeps the surface and atom lists resident

    by_pair = {}
    for out in results:
        for pair, k, path in out:
            by_pair[pair] = (k, path)
    sasds = OrderedDict()
    for pair in pairs:
        if pair in by_pair:
            k, path = by_pair[pair]
            sasds[k] = path
        elif not any(pair == p for p, _ in skipped):
            skipped.append((pair, "buried or no path within the maximum distance"))
    return sasds, grid, skipped


def get_euclidean_distances(sasds, pdb, structure):

    """

    SASDTools.get_euclidean_distances for the sasds of calculate_pairs. A substituted end is
    named as the crosslinked type in the sasd keys but has its own name again in the structure,
    so it is given that name while the distances are read (this matters only for an end written
    as HETATM, such as a modified residue of a chain).

    """

    ends = {}
    for k in sasds:
        for r in k[:2]:
            ends[(r[0], r[1])] = r[2]
    original = []
    for atom in structure.atomList:
        site = (atom.res_no, atom.chain)
        if site in ends and atom.res != ends[site] and atom.is_polymer:
            original.append((atom, atom.res))
            atom.res = ends[site]
    try:
        return SASDTools.get_euclidean_distances(sasds, pdb, None, None, structure)
    finally:
        for atom, res in original:
            atom.res = res
