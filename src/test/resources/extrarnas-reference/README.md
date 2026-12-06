# Extrarnas reference files

BPSEQ files produced by Extrarnas, the reference tool of the group, for four chains. They are **real outputs**, not synthetic
inputs, and they were copied without changes. They are the expected values of the parity test between the BPSEQ and the
extended BPSEQ of the library and the ones of Extrarnas.

- **Provenance:** provided by Federico Di Petta (delivery of 03/12/2026).
- **Tool:** Extrarnas, branch `dev-cli`, commit `d052f4c`, annotators `extrarnas-core:1.1.0`. Model 1.

## Contents

`input.csv` is the input of Extrarnas: `id,chain,model`, one row for each chain: `4PLX,A,1`, `4PLX,B,1`, `4PLX,C,1`, `5LZA,v,1`.
The chains are the author chains (`auth_asym_id`). For 5LZA the chain is the lower-case `v`: the suffix `-lower` in the name
`5LZA_v_1-lower` tells it apart from the chain `V`.

For each chain, Extrarnas runs Barnaba, bpnet and MC-Annotate. For each of the 12 combinations there are two files, 24 in total:

`<4PLX_A_1 | 4PLX_B_1 | 4PLX_C_1 | 5LZA_v_1-lower>_<BARNABA | BPNET | MC_ANNOTATE>.<bpseq | bpseqe>.txt`

- `.bpseq.txt`: the canonical BPSEQ, one line `position letter partner` for each position (`0` if unpaired). 76 lines for each
  4PLX chain, 77 for 5LZA `v`.
- `.bpseqe.txt`: the extended BPSEQ, a header `id nt cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS` and one line for each
  position, with aligned columns; it is the format that `BpseqExporter.printExtendedBPSEQ` prints. 77 lines for each 4PLX chain,
  78 for 5LZA `v`.

Positions are 1-based on the **complete** sequence of the mmCIF file (`_entity_poly_seq`), residues without coordinates
included. The letters come from the sequence `can` of the mmCIF file: a modified residue has the letter of its parent
(for example `G` for `GTP`, the first residue of the three 4PLX chains, and `A` for `A23`, the last one).

Some files have the same content for different tools (for example the canonical BPSEQ of `4PLX_A_1` is the same for
Barnaba and MC-Annotate): it is not an error, the tools found the same canonical pairs.

## SHA-256

First 16 characters of the SHA-256 of each file.

| SHA-256 | File |
|---|---|
| `65bd44345302ebc6` | `4PLX_A_1_BARNABA.bpseq.txt` |
| `512ffc2ffb9fb0d6` | `4PLX_A_1_BARNABA.bpseqe.txt` |
| `bbff8c3a6c179eba` | `4PLX_A_1_BPNET.bpseq.txt` |
| `403186f352d72b54` | `4PLX_A_1_BPNET.bpseqe.txt` |
| `65bd44345302ebc6` | `4PLX_A_1_MC_ANNOTATE.bpseq.txt` |
| `ae767f450bef1a6a` | `4PLX_A_1_MC_ANNOTATE.bpseqe.txt` |
| `f0592148b492c577` | `4PLX_B_1_BARNABA.bpseq.txt` |
| `8add3e42631b9b03` | `4PLX_B_1_BARNABA.bpseqe.txt` |
| `d4b5cde2929efd8c` | `4PLX_B_1_BPNET.bpseq.txt` |
| `fcf47d0018f7c99f` | `4PLX_B_1_BPNET.bpseqe.txt` |
| `6c78c204a6c114cb` | `4PLX_B_1_MC_ANNOTATE.bpseq.txt` |
| `867bbcc9671168a4` | `4PLX_B_1_MC_ANNOTATE.bpseqe.txt` |
| `e82d3e4a10243140` | `4PLX_C_1_BARNABA.bpseq.txt` |
| `b2857241d8caac50` | `4PLX_C_1_BARNABA.bpseqe.txt` |
| `5eba92b7fbee9014` | `4PLX_C_1_BPNET.bpseq.txt` |
| `264aff2a839f7166` | `4PLX_C_1_BPNET.bpseqe.txt` |
| `03989986329a0a26` | `4PLX_C_1_MC_ANNOTATE.bpseq.txt` |
| `24d9e6603b5502d8` | `4PLX_C_1_MC_ANNOTATE.bpseqe.txt` |
| `aad6638b10438cd6` | `5LZA_v_1-lower_BARNABA.bpseq.txt` |
| `a5824daa558daa13` | `5LZA_v_1-lower_BARNABA.bpseqe.txt` |
| `62d1dd297da75874` | `5LZA_v_1-lower_BPNET.bpseq.txt` |
| `e7f88c834cee3c69` | `5LZA_v_1-lower_BPNET.bpseqe.txt` |
| `62d1dd297da75874` | `5LZA_v_1-lower_MC_ANNOTATE.bpseq.txt` |
| `22f1b64dc0041b0f` | `5LZA_v_1-lower_MC_ANNOTATE.bpseqe.txt` |
| `4259e3425d7692e9` | `input.csv` |
