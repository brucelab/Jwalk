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
#===============================================================================

import re
from collections import OrderedDict
from multiprocessing import Pool

from Jwalk import GridTools, SASDTools

_SITE = r"([^:\s]*):(-?\d+)"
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
            a = (int(match.group(2)), match.group(1) or " ")
            b = (int(match.group(4)), match.group(3) or " ")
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
    return (start, end) if start[0] < end[0] else (end, start)


# data shared by every group, set once per worker process
shared = {}


def init_worker(structure, grid, aa, max_dist, vox, legacy_spheres):
    shared.update(structure=structure, grid=grid, aa=aa, max_dist=max_dist, vox=vox,
                  legacy_spheres=legacy_spheres)


def group_task(task):
    """Surface and searches for one group: task is (substituted sites, pairs of the group)."""
    subs, pairs = task
    structure, aa = shared['structure'], shared['aa']

    # treat the group's sites as the crosslinked residue type for this group only
    original = []
    for atom in structure.atomList:
        if (atom.res_no, atom.chain) in subs:
            original.append((atom, atom.res))
            atom.res = aa
    try:
        dens_map = shared['grid'].copy()
        aa_CA, _ = GridTools.markCAlphas(dens_map, structure, aa, aa)
        dens_map = GridTools.generate_solvent_accessible_surface(dens_map, structure, aa_CA, aa_CA,
                                                                 legacy_spheres=shared['legacy_spheres'])
    finally:
        for atom, res in original:
            atom.res = res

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
    initargs = (structure, grid, aa, max_dist, vox, legacy_spheres)
    tasks = list(groups.items())
    if ncpus > 1 and len(tasks) > 1:
        with Pool(min(ncpus, len(tasks)), init_worker, initargs) as pool:
            results = list(pool.imap(group_task, tasks, chunksize=1))
    else:
        init_worker(*initargs)
        results = [group_task(t) for t in tasks]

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
        if site in ends and atom.res != ends[site]:
            original.append((atom, atom.res))
            atom.res = ends[site]
    try:
        return SASDTools.get_euclidean_distances(sasds, pdb, None, None, structure)
    finally:
        for atom, res in original:
            atom.res = res
