# Extrarnas reference files, four annotators

BPSEQ files produced by Extrarnas, the reference tool of the group, for four annotators on three chains, and the files that
the annotators wrote and Extrarnas read. They are **real outputs**, not synthetic inputs, and they were copied without
changes (the SHA-256 of every file is the one listed in the `SHA256.txt` of the delivery). The BPSEQ files are the expected
values of the parity test between the BPSEQ and the extended BPSEQ of the library and the ones of Extrarnas
(`ExtrarnasAllToolsParityTest`); the files of the annotators are its inputs.

- **Provenance:** provided by Federico Di Petta (delivery of 21/12/2026).
- **Tool:** Extrarnas, branch `dev-cli`, commit `81763e640889035bc34c7e58f2a61b8da29b3202`. Model 1. The annotators FR3D
  (text format), RNApolis and RNAview were run with the option `-t fr,rw,ra`. DSSR (x3dna-DSSR) was run separately, in Docker, with
  `--pair-only --json`. The four BPSEQ and extended BPSEQ were exported with `ExtendedBPSEQExportController`.

## Chains

`input.csv` is the input of Extrarnas: `id,chain,model`, one row for each chain: `4PLX,B,1`, `5LZA,v,1`, `1FJG,A,1`. The chains
are the author chains (`auth_asym_id`): chain `B` of 4PLX (76 positions), chain `v` of 5LZA in lower case (77 positions) and
chain `A` of 1FJG (1522 positions). In the names, the identifier of the chain is `4PLX_1_B`, `5LZA_1-lower_v` and `1FJG_1_A`:
the suffix `1-lower` of 5LZA tells the chain `v` apart from the chain `V`.

## Contents

- `bpseq/`: the 24 files of Extrarnas, `<4PLX_1_B | 5LZA_1-lower_v | 1FJG_1_A>_<FR3D | RNAPOLIS_ANNOTATOR | RNAVIEW | X3DNA>.<bpseq | bpseqe>.txt`
  (`X3DNA` is DSSR).
  - `.bpseq.txt`: the canonical BPSEQ, one line `position letter partner` for each position (`0` if unpaired). 76, 77 and 1522
    lines.
  - `.bpseqe.txt`: the extended BPSEQ, a header with the columns `id nt cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS` and one
    line for each position, with the columns aligned with spaces (so the spacing of the header changes from file to file).
    77, 78 and 1523 lines.
- `tool-output/`: the 12 files of the annotators, one for each combination: `<id>_basepair.txt` (FR3D, text format),
  `<id>.3db` (RNApolis), `<id>.pdb.out` (RNAview: the `.out` file with the base pairs; the other files that RNAview writes are not
  kept) and `<id>_dssr.json` (DSSR). Eight of them differ from the files of the same chains already in `rna-output/`
  (the output of RNApolis and RNAview of the three chains, the DSSR output of 4PLX B and of 5LZA v); the three FR3D
  files and the DSSR output of 1FJG A have the same text as files of `rna-output/`, and are kept here too so that the folder is
  complete.
- `input.csv`: the input of Extrarnas.

Positions are 1-based on the **complete** sequence of the mmCIF file (`_entity_poly_seq`), residues without coordinates
included. The mmCIF files that the tests use as references are the reduced ones that are already in `mmcif/`:
`4PLX.cif`, `5LZA_chain_v_C1prime.cif` and `1FJG_chain_A_C1prime.cif`.

RNAview writes the chain in upper case: in the file of 5LZA chain `v` the 38 base pairs are written with the chain `V` on both
sides (`1_73, V:     1 C-A    72 V: W/W cis         n/a`), while the author chain is `v`.

## SHA-256

First 16 characters of the SHA-256 of each file.

| SHA-256 | File |
|---|---|
| `4b24ed3d4ec93f90` | `bpseq/1FJG_1_A_FR3D.bpseq.txt` |
| `83d5cc134af1030c` | `bpseq/1FJG_1_A_FR3D.bpseqe.txt` |
| `c4737cd9dbef5a30` | `bpseq/1FJG_1_A_RNAPOLIS_ANNOTATOR.bpseq.txt` |
| `41b54ea2fa1af08b` | `bpseq/1FJG_1_A_RNAPOLIS_ANNOTATOR.bpseqe.txt` |
| `a8a99d0853db5907` | `bpseq/1FJG_1_A_RNAVIEW.bpseq.txt` |
| `a08dac8bd84fa910` | `bpseq/1FJG_1_A_RNAVIEW.bpseqe.txt` |
| `9ea9e15462fad8a2` | `bpseq/1FJG_1_A_X3DNA.bpseq.txt` |
| `5d6aaf62fdd9654b` | `bpseq/1FJG_1_A_X3DNA.bpseqe.txt` |
| `4fc53a66c009fd93` | `bpseq/4PLX_1_B_FR3D.bpseq.txt` |
| `af7ea1d9e18f9dae` | `bpseq/4PLX_1_B_FR3D.bpseqe.txt` |
| `afa4d47cd49b25b8` | `bpseq/4PLX_1_B_RNAPOLIS_ANNOTATOR.bpseq.txt` |
| `6352e5b9a6d03403` | `bpseq/4PLX_1_B_RNAPOLIS_ANNOTATOR.bpseqe.txt` |
| `afa4d47cd49b25b8` | `bpseq/4PLX_1_B_RNAVIEW.bpseq.txt` |
| `9dfb107088861271` | `bpseq/4PLX_1_B_RNAVIEW.bpseqe.txt` |
| `afa4d47cd49b25b8` | `bpseq/4PLX_1_B_X3DNA.bpseq.txt` |
| `a95e0ad9b02280f2` | `bpseq/4PLX_1_B_X3DNA.bpseqe.txt` |
| `62d1dd297da75874` | `bpseq/5LZA_1-lower_v_FR3D.bpseq.txt` |
| `4f2be453b3c342f3` | `bpseq/5LZA_1-lower_v_FR3D.bpseqe.txt` |
| `f0e281782dce764a` | `bpseq/5LZA_1-lower_v_RNAPOLIS_ANNOTATOR.bpseq.txt` |
| `29db38f6bb336da8` | `bpseq/5LZA_1-lower_v_RNAPOLIS_ANNOTATOR.bpseqe.txt` |
| `5b202e4687f05d13` | `bpseq/5LZA_1-lower_v_RNAVIEW.bpseq.txt` |
| `04517e3bbff6365d` | `bpseq/5LZA_1-lower_v_RNAVIEW.bpseqe.txt` |
| `5b202e4687f05d13` | `bpseq/5LZA_1-lower_v_X3DNA.bpseq.txt` |
| `a7cee51572212aa8` | `bpseq/5LZA_1-lower_v_X3DNA.bpseqe.txt` |
| `be8351f034650374` | `tool-output/1FJG_1_A.3db` |
| `527dcbacda630a97` | `tool-output/1FJG_1_A.pdb.out` |
| `9645fcb5fcfc6946` | `tool-output/1FJG_1_A_basepair.txt` |
| `97523fbb04964e66` | `tool-output/1FJG_1_A_dssr.json` |
| `5a3127b17c4447d9` | `tool-output/4PLX_1_B.3db` |
| `1d38fcf419359a62` | `tool-output/4PLX_1_B.pdb.out` |
| `3ae63f476edb817c` | `tool-output/4PLX_1_B_basepair.txt` |
| `ecb331d23ea5f68c` | `tool-output/4PLX_1_B_dssr.json` |
| `219fafe895d509aa` | `tool-output/5LZA_1-lower_v.3db` |
| `839eee84ce248d4a` | `tool-output/5LZA_1-lower_v.pdb.out` |
| `2f01a28c837cd29b` | `tool-output/5LZA_1-lower_v_basepair.txt` |
| `04f857f8c6cd59cd` | `tool-output/5LZA_1-lower_v_dssr.json` |
| `e3c86dcf0d6b9fe6` | `input.csv` |
