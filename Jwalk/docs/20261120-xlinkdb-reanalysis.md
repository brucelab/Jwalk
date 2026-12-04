# XLinkDB reanalysis with the new Jwalk

Summary of the work of 2026-11-18 to 2026-11-20: the Jwalk changes made for the reanalysis, how XLinkDB runs them, what was checked, what was found in the old data, and what is still open. The details of each Jwalk change are in its own doc (`20261118-pairs.md`, `20261120-altloc.md`).

## Status

The full reanalysis of all mapped site pairs started on 2026-11-20 at 17:34. It runs from a frozen install of Jwalk into a test table and test result directories; production data is not touched.

| | |
|---|---|
| Jwalk | `/data/software/xlinkdb/html/Jwalk-master2/jwalk-761100f/src/jwalk-launcher` (commit `761100f`) |
| Table | `sitepairstruct2db`: a copy of `sitepairstructdb` with all `jwalk_sasd` and `jwalk_ligand_sasd` set to NULL |
| Result files | `Jwalk-master2/Results/` and `LigandResults/` (`<xx>/<ID>_jwalk.{txt,lks,idx,cif}`) |
| Jwalk working directories | `Jwalk-master2/Jwalk/<ID>/{normal,ligand}/` (`pairs.txt`, `pairs.err`, Jwalk's output) |
| Run log | `Jwalk-master2/run_1120_1734.log` (structure ID and number of rows, one line per structure) |
| Problem log | `Jwalk-master2/jwalk_problems.txt`, summarised in one email at the end of the run |

The structures run in order of their number of rows, smallest first. About 960 were done after 10 minutes.

## Jwalk changes

All on the `lys-sites` branch of `/data/users/keller/code/jwalk` (not pushed):

| Commit | Change |
|---|---|
| `0a86453` | `-lys_sites`: treat chosen chain:residue sites as lysine |
| `4120607` | `-pairs`: compute only the chosen residue pairs, each exactly as a full `-lys_sites` run for its non-lysine ends would |
| `3df4895` | `-pairs` builds the lysine surface once per structure and derives each group's surface by removing its sites' side-chain spheres (identical results, 4–6× faster on large structures) |
| `761100f` | Use the first alternate conformation in the file, as XLinkDB's distances do (Biopython kept the highest occupancy) |

### `-pairs`

```
jwalk -i <structure.cif> -pairs pairs.txt [-ligand] [-ncpus N]
```

`pairs.txt` has one `chain:residue-chain:residue` pair per line. Pairs are grouped by their non-lysine ends: all lysine–lysine pairs form one group, and the pairs of each non-lysine site (or set of sites) another. Each group gets the surface a full run with `-lys_sites` of those sites would build. Pairs without an SASD are listed on stderr with the reason: `buried or no path within the maximum distance`, `not in the structure`, or `no CA atom`.

A pair's value depends only on the structure and the pair, not on which other pairs are in the same call. So newly mapped pairs can be computed later and still get the value they would have had in the original batch.

### Shared lysine surface

The surface counts, for each voxel, how many atom spheres cover it; a voxel is open when the count is 0. The lysine surface is built once, and each group gets a copy with its sites' side-chain spheres subtracted, which is exactly the array a full rebuild gives. Nothing accumulates between groups.

| Structure | Atoms | Pairs | Groups | Before | Now |
|---|---|---|---|---|---|
| 8RGK | 19,299 | 2,217 | 552 | 15 s | 12 s |
| 1XCK | 55,301 | 3,177 | 1,002 | ~2 min | 30 s |
| 4U6F | 412,000 | 510 | 25 | ~200 s | 35 s |

For 1XCK, the remaining time is mostly the searches of its 1,590 lysine–lysine pairs, which form one group and run on one CPU.

### First alternate conformation

Alternate conformations are lines for the same chain, residue and atom that differ only in the conformation ID (`label_alt_id`), coordinates and occupancy. XLinkDB's distances use the first line; Biopython kept the highest occupancy. Jwalk now selects the first conformation (and, for a residue modelled as two types, the first type) before building anything, so the surface, the C-alphas and the Euclidean distances all use it. `-includebugs` keeps the old choice.

### Validation

- **Tests:** 110 pass, including voxel-for-voxel equality of the shared surface with a full rebuild for every non-lysine residue of the example structures, and 5 tests with alternate conformations.
- **`-pairs` equals full runs** in SASD, Euclidean distance and path, normal and ligand mode: 6GCI, 3EQ6, 8V01, 2H5L, 4U6F, and 7LPL, 3OO0, 4KJK with alternate conformations. No pair differed.
- **Shared surface:** byte-identical output to the previous version on 6GCI, 3EQ6, 8V01, 2H5L, 2C3E, 8RGK, 1XCK and 4U6F.
- **First conformation:** structures without alternate conformations are byte-identical (6GCI, 8V01, 2H5L, 2C3E, 1XCK, 4U6F; also 3EQ6). The three XLinkDB pairs that failed the distance check now match the table exactly (7LPL 21.80, 3OO0 48.06, 4KJK 10.26 Å). In 8RGK, about 50 of 2,217 SASDs per mode changed (−5.0 to +2.0 Å) because the surface now uses the first conformation of 168 side-chain atoms.
- **Frozen install:** every file matches the commit, and runs made exactly as XLinkDB's PHP makes them give byte-identical results.

### Frozen installs

Each install is `Jwalk-master2/jwalk-<commit>/`: the program from `git archive`, its own Python 3.12 environment (Biopython 1.88, NumPy 2.5.4), write-protected program files, and a `VERSION.txt`. A new version goes in a new directory, and XLinkDB switches by changing one path. `jwalk-3df4895` (before the conformation fix) is no longer used.

## XLinkDB side (`MyPDB_devxxx.php`)

| Function | Role |
|---|---|
| `enterNewJwalkDistances($pdb)` | For each mode: select the rows of the structure with `distance <= 60` and no value; set dead-end (same-site) rows to 0; run Jwalk on the remaining pairs; check each Euclidean distance against the table (0.05 Å); write `.txt`, `.lks`, `.idx`, `.cif`; update the table; log problem rows |
| `runJwalkPairs($cif, $pairs, $workdir, $ligand, $ncpus = 8)` | Runs the frozen `jwalk -pairs`; returns the SASDs with Euclidean distance and path, the pairs without SASD with their reason, the file paths, and any error |
| `appendJwalkMmcifAndIndex(…, $new, $surface)` | With `$new`, writes to the test result files; with `$surface`, takes the path from memory instead of reading `.lks` back |
| `getCachedSitepairCoords` | C-alpha coordinates for 99 pairs, read once per structure |
| `emailJwalkProblemSummary($log)` | One email at the end of a run: counts by reason, structures affected, full log attached |
| `runNewJwalk()` (wrapper) | Fetches the structures with NULL rows, smallest first, runs each, sends the summary |

The values written: the SASD when Jwalk finds one and the distances agree; 99 when the pair is buried or has no path within 60 Å; 0 for dead-end peptides. Rows with any other outcome stay NULL and are logged. A later run of the wrapper picks them up again.

Writing the result files used to start several shell commands per pair (`grep` of `.idx` and `.lks`, `tail` of `.cif`, `grep` of the structure file). It now uses what is in memory. For 1XCK, writing took 6 min 46 s per mode before and under 1 s now; the `.cif` and `.idx` are identical, except that a chain rollover at exactly 9,000 path atoms is now numbered correctly (the old `tail` continued at residue 9001).

## Findings about the old data

- **Non-lysine sites were renamed all at once.** The old pipeline renamed every mapped non-lysine site of a structure to LYS in one run, so a pair's SASD was computed with many other side chains missing, and depended on what had been mapped so far. The old values of 2C3E and 8RGK are reproduced almost entirely by the old program with all non-lysine sites renamed. The new values remove only the pair's own sites. Example: 2C3E 70–87, 30.59 Å before, 45.18 Å now.
- **8RGK's old ligand run was incomplete.** Its ligand-mode `.txt` (July 2024) has 4,211 rows against 34,369 in normal mode. The 1,936 ligand-mode 99s were pairs never computed, entered as 99 when the `.idx` was rebuilt. This, not its ligands, is why 8RGK topped the "normal and ligand differ" query. Other structures may have the same gap.
- **Chain-pair-only structures** (too many chains for PDB format) are now analysed whole, from the mmCIF.

## Problems found by the reanalysis

| Kind | Examples | Cause | Fix |
|---|---|---|---|
| Distance mismatch, alternate conformations | 7LPL, 3OO0, 4KJK | Jwalk used another conformation | Done (`761100f`) |
| Distance mismatch or "not in the structure", revised structure | 7XW7 (chain B removed in version 2.0), 5XYY, 9D0T, 1GKM, 8ETV, 7WK8 | Major revision of the entry after it was mapped | Remap against the current file |
| Distance mismatch, insertion codes | 1IAU A:188A and A:188 | Two residues share a chain and number; XLinkDB takes the first, Jwalk the last | Open: make Jwalk take the first (below) |
| Jwalk failed | 4P3R | Structure file truncated | Re-extract the file (below) |

All of these leave the rows NULL; nothing questionable is entered.

### Truncated structure files

4P3R's `.cif` is 64.7 MB while its `.cif.gz` unpacks to 140 MB, and the file stops in the middle of a line. A scan of all `.cif` files in `COMPLEX_PDBS/mmCIF` for files not ending with an mmCIF `#` line had found three more when this was written: 9CPB (61 of 128 MB), 9CPC (45 of 123 MB) and 6T4Q (5.3 of 25 MB). All are cut at an exact multiple of 4,096 bytes. The local `.cif.gz` files from rsync are complete and current: each truncated `.cif` is an exact prefix of what XLinkDB's own unpacking step (`gunzipPdbs`: `gunzip`, then `perl -pi` renaming `_chem_comp_atom.` to `_chem_comp_atom2.` for NGL) makes from its `.gz`. That rewrite was evidently interrupted, which leaves the file cut at a block boundary.

The truncated files are rebuilt with those same two steps, so the NGL rename is already applied. A file is replaced only if the old one is an exact prefix of the rebuilt one and the rebuilt one ends with the mmCIF `#` line. The old file is kept in `Jwalk-master2/truncated_cif_backup/`, and every replacement is listed in `Jwalk-master2/rebuilt_cif_files.txt`. The scan of all 261,139 `.cif` files found 20 truncated ones; all 20 were rebuilt on 2026-11-20, passed the checks, and are read correctly by Jwalk: 4P3R, 4P3Q, 9CPB, 9CPC, 6T4Q, 6N8J, 8GLV, 8CCS, 5T9S, 8G2U, 6G2I, 8G2Z, 6ENF, 7RRO, 5TBK, 7SQC, 1HTQ, 8OJL, 7QWQ, 4S20. All are mapped structures. The running reanalysis had reached only 4P3R and 4P3Q before their rebuild; Jwalk failed on them (logged) and their rows stay NULL for the second wrapper pass. The other 18 are larger and come later in the run, so they will be analysed from the rebuilt files.

## Open items

1. **Insertion codes.** When two residues share a chain and number, take the first in the file as the site (C-alpha position, renaming and surface), as for alternate conformations. Then a new frozen install, and a second wrapper pass over the NULL rows. Storing the insertion code with the mapping would remove the ambiguity.
2. **Truncated files.** Done: 20 files rebuilt. 4P3R and 4P3Q need the second wrapper pass.
3. **Revised structures.** Remap the structures listed in the summary email. A scan for entries with a major revision after their old Jwalk results would list likely stale mappings in advance.
4. **New mappings during the run.** Rows added to `sitepairstructdb` after the copy are not in the test table. Rerun the copy for missing ids before switching over:
   ```sql
   INSERT INTO sitepairstruct2db
   SELECT s.* FROM sitepairstructdb s LEFT JOIN sitepairstruct2db t ON t.id = s.id
   WHERE t.id IS NULL;
   ```
5. **Switching over.** After the second pass and a review of the problem summary: copy the values to `sitepairstructdb` and the result files to `Jwalk-master`, or point XLinkDB at the new locations.

## Restarting a run

1. Stop the wrapper, then any Jwalk it started (`pkill -f 'php test3.php'`, then `pkill -f 'jwalk-761100f/src/Jwalk/jwalk'`).
2. To start over completely: delete `Jwalk-master2/Results` and `Jwalk-master2/LigandResults` (not `Jwalk-master2` itself, which holds the frozen installs), set both columns of `sitepairstruct2db` to NULL, and move the problem log aside.
3. To continue: just start the wrapper again. Finished rows are no longer NULL, so it resumes where it stopped. A structure interrupted halfway may get duplicate lines in its `.txt` and `.lks`, so its files are best deleted first.
