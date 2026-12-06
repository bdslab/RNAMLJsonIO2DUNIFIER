# Glossary
 
---
 
**`auth_asym_id`** (author chain) — The chain name given by the authors of the structure; the chain name of a PDB file. It is the value to pass as `authChainId`, and the value of `structure.authAsymId` in the JSON. See [[Numbering and Identifiers]].
 
**`auth_seq_id`** (author number) — The residue number given by the authors; `authSeqId` in the JSON. It can have gaps, and it identifies a residue only together with the chain and the insertion code.
 
**Base pair** — Two nucleotides that interact through their edges. RNA2DUnifier classifies it in one of the 12 Leontis-Westhof families.
 
**Base triple** — Three residues in which one residue has two partners in pairs. The library derives the triples from the pairs; only the JSON contains them.
 
**BPSEQ** — The classic text format of the secondary structure: one row for each position, with the index, the nucleotide and the index of the partner (`0` when unpaired). In RNA2DUnifier it contains only the canonical pairs (`OutputFormat.BPSEQ`).
 
**BPSEQE** (extended BPSEQ) — The format of RNA2DUnifier with the columns `id nt` followed by one column for each of the 12 Leontis-Westhof families, with the partners of the position in that family (`OutputFormat.BPSEQE`).
 
**Canonical pair** — In RNA2DUnifier, a pair of the `cWW` family. It is the only kind of pair in the canonical BPSEQ.
 
**Canonical sequence** — The sequence of a polymer entity written with the letter of the parent for every modified residue: `_entity_poly.pdbx_seq_one_letter_code_can` in an mmCIF file. With a reference that has the full sequence, it gives the letter of a modified nucleotide. See [[Reference Sequence]].

**cis / trans** — The orientation of the glycosidic bonds of a base pair, the first letter of the name of the family (`cWW`, `tWH`).
 
**Enriched model** — `EnrichedRNASecondaryStructure`: the structure with its interactions, the identity of the residues and the provenance, written by the JSON and RNAML exporters. See [[Enriched Model]].
 
**`_entity_poly_seq`** (SEQRES) — The mmCIF category (the `SEQRES` records in a PDB file) that lists the full sequence of each polymer, including the residues without coordinates. Its `num` is the position used by the reference. See [[Reference Sequence]].
 
**Insertion code** — A letter (`pdbx_PDB_ins_code`) that distinguishes residues with the same author number. x3dna-DSSR, mc-annotate, FR3D (text format) and Barnaba (with a residue map) report it; the other tools and formats do not. See [[Reference Sequence]].
 
**`label_asym_id`** (label chain) — The chain identifier given by the PDB, unique in an mmCIF file; `structure.labelAsymId` in the JSON. It can differ from the author chain.
 
**`label_seq_id`** (label number) — The position of a residue in the full sequence of its entity (`_entity_poly_seq.num`); `labelSeqId` in the JSON.
 
**Leontis-Westhof** — The nomenclature of the base pairs: the interacting edges (Watson-Crick `W`, Hoogsteen `H`, Sugar `S`) and the cis or trans orientation give 12 families. See [[Background]].
 
**Modelled / unmodelled residue** — A residue is modelled when the structure file has its coordinates. An unmodelled residue is in the sequence but has no atoms, so no tool can annotate it. In the JSON, an unmodelled residue has `authSeqId` `null`.
 
**Modified nucleotide** — A nucleotide other than `A`, `C`, `G`, `U` (`PSU`, `5MC`, `GTP`...). Its letter, with an mmCIF reference that has the full sequence, is the one that the canonical sequence has at its position, or the one of its parent when the file gives it; otherwise `N`.
 
**Parent nucleotide** — The standard nucleotide (`A`, `C`, `G` or `U`) from which a modified nucleotide derives; the column `parent_comp_id` of `_pdbx_struct_mod_residue`. It gives the letter of a modified nucleotide when the canonical sequence does not.
 
**Position** — The 1-based index of a residue in the output of the library. With a reference it is the position in the full sequence of the chain. See [[Numbering and Identifiers]].
 
**Provenance** — Where an analysis comes from: the tool name, the tool version (when the tool reports it) and the execution date.
 
**Reference structure** — The mmCIF or PDB file that gives the numbering and the sequence of the chain (downloaded from RCSB by PDB ID, or a local file). See [[Reference Sequence]].
 
**RNAML** — An XML format for RNA structures. `OutputFormat.RNAML` writes version 1.1 of the format. See [[RNAML Export]].
 
**Schema version** — The version of the JSON schema, `schemaVersion` in the document (`0.4.0`). See [[JSON Export]].
 
**Stacking** — The interaction of two consecutive or adjacent bases that lie one above the other. It is not a base pair, and it is not in the BPSEQ formats.
 
---
 
← [[Home]]
