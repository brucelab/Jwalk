# Treating chosen chain:residue sites as lysine (proposal)

An option that makes Jwalk treat a user-supplied list of `chain:residue` sites as LYS when it reads a structure. Written 2026-11-13 as a proposal after reading the code on the `optimize` branch; implemented the same day on the `lys-sites` branch (see Implemented, at the end).

## Why

A user maps crosslinked proteins onto PDB chains by sequence search (BLAST), so the structure is often a homolog or variant of the crosslinked protein. At a crosslinked lysine, the aligned residue in the structure may not be lysine (Arg or Gln, for example). Jwalk's default all-lysine scan only starts from residues named LYS, so those sites are skipped.

The user's current workaround is to rename the residue to LYS at those sites when converting the mmCIF to PDB, and run Jwalk on the converted file. Jwalk now reads mmCIF directly, so the conversion is the only reason left to go through PDB. A substitution list would also leave the structure file untouched.

## What the code does today

* **The start point is the CA atom.** `markCAlphas` (`GridTools.py`) selects residues with `atom.res == aa1` (or `aa2`) and takes only the atom named `CA`. No lysine side-chain atom (NZ) is needed, so renaming the residue to LYS is all that is required.
* **`-xl_list` already works for any residue.** `mark_CAlphas_pairs` (`GridTools.py`) matches on `(res_no, chain)` only and never checks the residue type. A crosslink list can name a non-lysine site today. The problem exists only for the default all-lysine scan (`-lys`, or `-aa1`/`-aa2`).
* **Side chains are handled for any residue.** The grid code drops every non-backbone atom of the chosen residues, so the real side chain of an Arg or Gln does not block the path. The built-in surface check (`SurfaceTools.py`) uses the residue's actual atoms.
* **Result keys carry the residue name** as `(res_no, chain, res)`, and the output files write it.

## Proposed change

1. A new option, for example `-lys_sites FILE`, with one `chain:res` per line (author chain and residue number, as elsewhere). `jwalk` parses and validates the file.
2. After `read_PDB_file`, set `atom.res = "LYS"` for every atom whose `(chain, res_no)` is in the list, before the grid and CA marking. This does in memory what the user's converter does.
3. Report any listed site that is not found in the structure, as the crosslink-list code does for missing residues.
4. Add a test and a README entry for the new option.

Estimated size: about 30 to 50 lines, plus the test and documentation.

## The catch: `-surface` with FreeSASA

`check_solvent_accessibility_freesasa` (`SurfaceTools.py`) runs FreeSASA on the original file and matches its output to the marked residues using the residue name FreeSASA reports, which would still be ARG or GLN. With the in-memory rename the keys would not match, and those sites would silently count as buried.

The fix is to match on `(res_no, chain)` and take the residue name from the marked residues (about 5 lines). This is the part to test most carefully, with `-surface` on a structure where a listed site is not lysine.

## Open questions

* Should the output show the original residue name (ARG) or LYS? The rename approach shows LYS, the same as the user's converted PDB files do today.
* Should the override apply only with `-lys`, or with `-aa1`/`-aa2` too?
* List file format: `A:123` per line, or the pipe-delimited style of the crosslink list?

## Not done

Not implemented, and no code was run for this note. The line counts are estimates from reading the code. The work would go on a new branch, since `optimize` is already pushed.

## Implemented (2026-11-13, branch `lys-sites`)

* `-lys_sites SITES`: either a list on the command line (`A:33,G:105,Si:49`) or a file of sites, one
  per line or comma separated, with `#` comments. Answers to the open questions: the output names the
  site LYS (as the converted files did); the renaming applies whatever residue types are searched for
  (the sites become LYS, so they are sites of a `-lys` scan and of an `-aa1`/`-aa2` scan that includes
  LYS); the format is `chain:residue`, the chain case-sensitive, `:56` for no chain.
* `PDBTools.parse_lys_sites` reads the list; `PDBTools.apply_lys_sites` renames the atoms after
  `read_PDB_file` and returns the original names, the sites not found, and the sites without a CA.
  `jwalk` prints the renamed sites with their original names and warns (on stderr) about the others.
* `-surface`: `check_solvent_accessibility_freesasa` takes `renamed` and looks residues up in the .rsa
  (and in `rsa_words` for mmCIF) under their name in the file. Without this a renamed ARG of test.pdb
  that freesasa finds 100% exposed was reported buried, for both PDB and mmCIF input.
* Tests: `tests/test_lys_sites.py`. The results with `-lys_sites` are identical to those of a copy of
  the file with those residues renamed to LYS (the old workaround), and identical for test.pdb and
  test.cif.
* Effect on other crosslinks: as with a renamed file, the side chain of a site is no longer an obstacle
  and the site's voxels take part in the search. On 9SYG with three sites (A0:26 ARG, A1:8 ARG, A2:18
  GLN), 42,007 SASDs became 42,239: 213 new ones from the three sites, 23 new ones between lysines
  that were already sites (paths shortened past the opened side chains), 97 existing ones shorter, 19
  longer, and 4 at 67-69 Å no longer listed.
