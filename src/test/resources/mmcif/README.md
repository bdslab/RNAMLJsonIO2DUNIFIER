# mmCIF fixtures

Real mmCIF files from the RCSB PDB, used by `BioJavaMmcifReadingTest` to document how
BioJava 6.0.0 reads them offline. They are fixtures, not data to edit: no value inside them was
changed, only whole blocks and `_atom_site` rows were dropped (see below).

Each original was downloaded on **2026-11-29** from `https://files.rcsb.org/download/<ID>.cif`.
Every file is committed with LF line endings, as downloaded (`.gitattributes` has `* text=auto`, so a
Windows checkout may show CRLF and slightly larger sizes).

| Committed file | Source | Original size | Committed size |
|---|---|---|---|
| `4PLX.cif` | `https://files.rcsb.org/download/4PLX.cif` | 968,095 bytes | 968,095 bytes (unchanged) |
| `4PLX_no_seqres.cif` | derived from `4PLX.cif` | - | 967,074 bytes |
| `2K95_model1.cif` | `https://files.rcsb.org/download/2K95.cif` | 2,795,014 bytes | 245,214 bytes |
| `2K95_models1-2.cif` | `https://files.rcsb.org/download/2K95.cif` | 2,795,014 bytes | 379,414 bytes |
| `5LZA_chain_a_C1prime.cif` | `https://files.rcsb.org/download/5LZA.cif` | 16,790,136 bytes | 256,848 bytes |

SHA-256 of the three downloaded originals (before any reduction):

- `4PLX.cif`: `7d8f36d3a95f0e59a69f31903e0bd7510f5dfa01e11c9f213239940624ce74c7`
- `2K95.cif`: `0327ef1732a414321eb4a547b49d55fdabd17a4f452578418eba8b45d496db90`
- `5LZA.cif`: `49831d0b4b42a1635ebba0e15c4bd92a1c52ee328575eebe7640e0309514c9dc`

The limit for a committed file is 2 MB. The whole directory is about 3.2 MB.

## `4PLX.cif`

Whole file, byte-identical to the download. Three RNA chains A, B, C (entity 1, 76 nucleotides each,
including the non-standard `GTP` at position 1 and `A23` at position 76) and three water chains D, E, F
(entity 2, `auth_asym_id` A, B, C). Chain B has no coordinates for SEQRES positions 56-58, chain C for 55-59.

## `4PLX_no_seqres.cif`

Copy of `4PLX.cif` with exactly one block removed: the whole `_entity_poly_seq` category. Everything else is
identical. It is the test case of a CIF without the full sequence (`_pdbx_poly_seq_scheme` is still there).

## `2K95_model1.cif`

NMR structure with 20 models. `2K95.cif` is 2.8 MB, over the limit, so only `_atom_site` was filtered: the rows
of model 1 are kept (`pdbx_PDB_model_num == 1`, 1,525 of 30,500 rows). Every other block is unchanged.
One RNA chain A, 48 nucleotides, author numbers 93-184 with a jump (offset 92, then 136).
The name says `model1` because the file is no longer the original `2K95`.

## `5LZA_chain_a_C1prime.cif`

Ribosome structure (55 polymer entities). `5LZA.cif` is 16.8 MB. Only chain `a` is kept: it is the 16S rRNA,
`label_asym_id` A and `auth_asym_id` `a`, the chain used by the fixture `5LZA_a_1_dssr.json`. Kept blocks:

- `data_5LZA`, `_entry`, `_exptl`, `_struct`, `_struct_keywords`, `_cell`, `_symmetry`: unchanged;
- `_entity`, `_entity_poly`, `_entity_poly_seq`: only entity 1 (1,539 residues);
- `_struct_asym`: only `A`; `_pdbx_poly_seq_scheme`: only `asym_id == A`;
- `_pdbx_struct_mod_residue`: only `label_asym_id == A` (the 11 modified residues and their parent);
- `_chem_comp`: only the 11 components used by the chain (`A C G U 2MG 4OC 5MC G7M MA6 PSU UR3`);
- `_atom_site`: only `auth_asym_id == a` **and `label_atom_id == C1'`**.

All other blocks are dropped. Even for the single chain `a`, `_atom_site` is 3.3 MB (33,119 atoms), above the
2 MB limit, so one extra reduction was needed: only the `C1'` atom of each residue is kept (1,543 rows: 1,539
residues plus 4 alternate-location rows). Every residue still has coordinates, so no residue becomes "unmodelled".
The file is a valid mmCIF that BioJava reads. The name says `C1prime` because the chain is not complete atomically.

The original 5LZA has one insertion code, in the tRNA chain `v` (`label_asym_id` V, SEQRES position 18 = author
17, `pdb_ins_code` A). That chain is not in this fixture. 4PLX and 2K95 have none.

## How the reductions were made

A throwaway Python script (not committed) read the original file and split it into the blocks that RCSB separates
with a `#` line. For each block it kept it as is, dropped it, or (for loops) filtered the rows, grouping the lines
into rows by counting tokens so that `;` text fields stay together. No value was edited. The tests then read the
fixtures with BioJava and compare the result with the text of the same files, read by a small BioJava-independent
reader inside the test.

The values checked in the tests come from a second, independent script (also not committed) that parsed the
downloaded originals.

## `5LZA_chain_v_C1prime.cif`

Added for the chain with an insertion code. Same reduction as `5LZA_chain_a_C1prime.cif`, but for the author chain
`v`: the fMet-tRNA (entity 22, `label_asym_id` V, 77 nucleotides, 4 modified residues `4SU`, `H2U`, `5MU`, `PSU`).

- Source: `https://files.rcsb.org/download/5LZA.cif`, the same download of 2026-11-29 as the 5LZA file above
  (16,790,136 bytes, SHA-256 `49831d0b4b42a1635ebba0e15c4bd92a1c52ee328575eebe7640e0309514c9dc`). Committed size: 18,659 bytes.
- Kept blocks: `data_5LZA`, `_entry`, `_exptl`, `_struct`, `_struct_keywords`, `_cell`, `_symmetry` unchanged; `_entity`,
  `_entity_poly`, `_entity_poly_seq` only for entity 22; `_struct_asym` only `V`; `_pdbx_poly_seq_scheme` only `asym_id == V`;
  `_pdbx_struct_mod_residue` only `label_asym_id == V`; `_chem_comp` only the 8 components of the chain
  (`A C G U 4SU 5MU H2U PSU`); `_atom_site` only `auth_asym_id == v` and `label_atom_id == C1'`, model 1 (77 rows).
- Why: it is the only insertion code of the three structures. SEQRES position 18 is author number 17 with `pdb_ins_code`
  `A`, while SEQRES position 17 is author number 17 without a code. Author numbers are `seq_id` for 1-17 and `seq_id - 1` for 18-77.
- Procedure: the same throwaway script as above, run on the same original.

## `4PLX_chain_B.pdb`

A PDB-format file derived from the `4PLX.cif` above (nothing downloaded), to have a local PDB without SEQRES.

- Source: `4PLX.cif` (original SHA-256 `7d8f36d3a95f0e59a69f31903e0bd7510f5dfa01e11c9f213239940624ce74c7`). Size: 124,852 bytes.
- Content: the `_atom_site` rows of model 1 with `auth_asym_id == B`, written as `ATOM` records (standard residues) or
  `HETATM` records (the non-standard `GTP` at 1 and `A23` at 76, as `group_PDB` says), with the author residue name and
  number, then `TER`, then the 17 water molecules of chain B (`HETATM ... HOH`, to check they are left out), then `END`.
  1,563 polymer atoms (73 residues: SEQRES positions 56-58 have no coordinates) and 17 waters. No `SEQRES` record and no
  other record.
- Procedure: a throwaway Python script (not committed) reading `_atom_site` and writing the fixed PDB columns (record 1-6,
  serial 7-11, atom name 13-16, altLoc 17, residue name 18-20, chain 22, residue number 23-26, insertion code 27,
  x/y/z 31-54, occupancy 55-60, B factor 61-66, element 77-78). Serial numbers are consecutive; `TER` takes one.

With these two files the directory is about 2.6 MB.

## `2K95_models1-2.cif`

The NMR structure 2K95 with its first two models, to test `modelNumber` and `modelId` (it is the only fixture with more
than one model). Same reduction as `2K95_model1.cif`, keeping two models instead of one.

- Source: `https://files.rcsb.org/download/2K95.cif`, downloaded on **2026-11-30** (2,795,014 bytes, SHA-256
  `0327ef1732a414321eb4a547b49d55fdabd17a4f452578418eba8b45d496db90`, the same hash as the download of 2026-11-29 above).
  Committed size: 379,414 bytes (LF), SHA-256 `9ddec81726d549ee29d6b6cc6bf0a5563a9f6fd763c6ba68c404bf85fe69b750`.
- Content: only `_atom_site` was filtered. The rows with `pdbx_PDB_model_num` 1 and 2 are kept (1,525 + 1,525 = 3,050 of
  30,500 rows, in the original order); every other block is unchanged. No value was edited.
- Checked against the original: the rows of model 1 are identical to the ones of `2K95_model1.cif`, and every other
  line of the file is identical to that file too. Models 1 and 2 have the same chain A, the same 48 residues with the
  same author numbers (93 to 184, with a jump) and the same atoms in the same order; only the coordinates differ.
- Procedure: a throwaway Python script (not committed) read the original, found the `_atom_site` rows (21 tokens each, the
  last one is the model number) and wrote the file with the rows of the two models.

With this file the directory is about 3.0 MB (the limit of 2 MB is for a single file).

## `1FJG_chain_A_C1prime.cif`

The 16S rRNA of *Thermus thermophilus*, author chain `A` (`label_asym_id` A, entity 1, 1,522 nucleotides).

- Source: `https://files.rcsb.org/download/1FJG.cif`, downloaded on **2026-12-05** (6,081,106 bytes, SHA-256
  `f07334ecdd7ce4daf17800893e3caa583dbf57be62934e67848af78ce4d2b99e`). Committed size: 247,127 bytes (LF), SHA-256
  `f5505fb48724e914d3f5a2877a00c1a1b37134b086734a17b1f57201dee5f07f`.
- Kept blocks: `data_1FJG`, `_entry`, `_exptl`, `_struct`, `_struct_keywords`, `_cell`, `_symmetry` unchanged; `_entity`,
  `_entity_poly`, `_entity_poly_seq` only for entity 1; `_struct_asym` only `A`; `_pdbx_poly_seq_scheme` only `asym_id == A`;
  `_chem_comp` only the 4 components of the chain (`A C G U`); `_atom_site` only `auth_asym_id == A` and
  `label_atom_id == C1'`, model 1 (1,507 rows). The chain has no `_pdbx_struct_mod_residue` row. All other blocks are dropped.
- Why: it is the chain of the RNAview output `1FJG_A_1.pdb.out`. It has many insertion codes and residues without
  coordinates, so the ordinal of a residue among the modelled ones is neither its sequence position nor its author number.
- Checked facts: 1,507 of the 1,522 residues are modelled (no coordinates for SEQRES positions 1-5 and 1513-1522). 19
  modelled residues have an insertion code: 129A, 190A to 190L (SEQRES positions 186-197), 1003A, 1030A to 1030D, 1361A.
  The numbers 129, 190, 1003, 1030 and 1361 exist both without and with a code.
- Procedure: the same reduction as `5LZA_chain_v_C1prime.cif`, made by a throwaway script (not committed). A second
  throwaway script checked the file against the original: every line is a line of the original, and the `_atom_site`
  rows are exactly the ones selected by the filter above.

## `4V9D_chain_AV_C1prime.cif`

A tRNA of a ribosome structure, author chain `AV` (`label_asym_id` V, entity 22, 76 nucleotides).

- Source: `https://files.rcsb.org/download/4V9D.cif`, downloaded on **2026-12-05** (35,769,608 bytes, SHA-256
  `08e7f999b088c75dfec79b8cc5e5f9abf1b669a9bdc82d92da97d4c78dbce69d`). Committed size: 16,392 bytes (LF), SHA-256
  `1e43ecbe09d9357a56909546a9565fae9c555a97417213296bd0868c420709c4`.
- Kept blocks: `data_4V9D`, `_entry`, `_exptl`, `_struct`, `_struct_keywords`, `_cell`, `_symmetry` unchanged; `_entity`,
  `_entity_poly`, `_entity_poly_seq` only for entity 22; `_struct_asym` only `V`; `_pdbx_poly_seq_scheme` only
  `asym_id == V`; `_chem_comp` only the 4 components of the chain (`A C G U`); `_atom_site` only `auth_asym_id == AV` and
  `label_atom_id == C1'`, model 1 (76 rows). The chain has no `_pdbx_struct_mod_residue` row. All other blocks are dropped.
- Why: it is the chain of the RNAview output `4V9D_AV_1.pdb.out`, where the tool writes the chain as `V` while the
  author chain is `AV`.
- Checked facts: the 76 residues are all modelled, their author numbers are 1-76 (equal to the SEQRES positions) and
  none has an insertion code.
- Procedure: the same as for `1FJG_chain_A_C1prime.cif`, with the same check against the original.
- Reading it, BioJava 6.0.0 logs one `WARN`: `_entity_poly` still lists the two author chains of the entity (`AV,BV`)
  while `_struct_asym` keeps only `V`. The chain read by `ChainReferenceReader` is the same as the one read from the
  original (same residues, chain identifiers and source), and the original does not give that `WARN`.

With these two files the directory is about 3.2 MB.
