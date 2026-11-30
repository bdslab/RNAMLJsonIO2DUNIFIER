# Reference Sequence
 
An annotation tool describes a structure with **its own numbering**. A *reference structure* (an mmCIF or PDB file) gives every output the same, complete numbering: the position of each residue in the **full sequence of its chain**. This page explains what the reference is, how it is used and what happens to the residues that need special care.
 
---
 
## Why a reference is needed
 
- Every tool numbers the residues in its own way: FR3D and x3dna-DSSR count only the residues that appear in a pair, Barnaba does not count the residues it skips, and RNAview, mc-annotate and bpnet use their own serial numbers. The same residue gets different numbers in the output of different tools (see [[Numbering and Identifiers]]).
- A tool sees only the residues that have **coordinates**. A residue that belongs to the molecule but has no atoms in the file (an *unmodelled* residue) does not exist for the tool, so its numbers drift away from the position of the residue in the real sequence.
 
With a reference, the index of **every** output format (BPSEQ, extended BPSEQ, JSON, RNAML) is the same for all the tools: the position of the residue in the full sequence of the reference chain. Residues without coordinates are part of the sequence, even if no pair can involve them.
 
---
 
## What the reference is
 
| Where it comes from | Methods | File types |
|---------------------|---------|------------|
| Downloaded from RCSB for a PDB ID (the temporary file is deleted after use) | `process`, `parse` with `pdbId` | mmCIF |
| A local file | `processLocal`, `parseLocal` with `referenceFile` | `.cif` (mmCIF), `.pdb`, `.ent` (PDB) |
 
The position of a residue is its `_entity_poly_seq.num` (the SEQRES position), counted from 1, with the unmodelled residues included. The file is read offline with BioJava; see [[Core API]] for the signatures.
 
### The three kinds of reference
 
The behaviour depends on the file and on the chain:
 
| Reference | `ReferenceSource` | Position | Residues without coordinates | JSON `labelSeqId` | JSON `structure.labelAsymId` |
|-----------|-------------------|----------|------------------------------|-------------------|------------------------------|
| mmCIF with `_entity_poly_seq` for the chain | `MMCIF_WITH_SEQRES` | `_entity_poly_seq.num`, the full sequence | In the sequence, with a `null` `authSeqId` | The position | `label_asym_id` of the chain |
| PDB file | `PDB` | Ordinal among the nucleotide residues with atoms | None: the file lists only residues with atoms | `null` | `null` |
| mmCIF without `_entity_poly_seq` for the chain | `MMCIF_WITHOUT_SEQRES` | As for a PDB file; a `WARN` is logged | None | `null` | `label_asym_id` of the chain |
 
For the two cases without the full sequence, a residue counts as a nucleotide when BioJava classifies it as one, or when it is a `HETATM` residue that has the atom `C1'`; waters, ions and ligands without `C1'` are left out. The case is decided chain by chain.
 
Real values for chain B of 4PLX (the files are in `src/test/resources/mmcif/` of the repository: the full file, a copy without `_entity_poly_seq` and a PDB file with chain B only):
 
```
4PLX_chain_B.pdb: PDB, 73 positions, labelAsymId null, labelSeqId of position 1: null
4PLX.cif: MMCIF_WITH_SEQRES, 76 positions, labelAsymId "B", labelSeqId of position 1: 1
4PLX_no_seqres.cif: MMCIF_WITHOUT_SEQRES, 73 positions, labelAsymId "B", labelSeqId of position 1: null
```
 
The code that produced it:
 
```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
String[] references = {"4PLX_chain_B.pdb", "4PLX.cif", "4PLX_no_seqres.cif"};
 
for (String name : references) {
    File reference = new File("src/test/resources/mmcif/" + name);
    ChainReference chain = ChainReferenceReader.read(reference, "B");
    JsonNode document = new ObjectMapper().readTree(
        unifier.processLocal(toolOutput, ToolType.BPNET, OutputFormat.JSON, reference, "B"));
    System.out.println(name + ": " + chain.source() + ", " + chain.length() + " positions"
        + ", labelAsymId " + document.get("structure").get("labelAsymId")
        + ", labelSeqId of position 1: " + document.get("residues").get(0).get("labelSeqId"));
}
```
 
---
 
## Parameters
 
- `authChainId` is the **author** chain identifier (`auth_asym_id`) of the chain of the reference. The chain is always selected by this name, never by `label_asym_id`. The tool output must describe a single chain. The chain must be a polymer chain of the reference, and it must be unique: otherwise an `IllegalArgumentException` lists the author chains that are available.
- `modelNumber` is the 1-based model of the reference (`1` when omitted). A model that does not exist gives an `IllegalArgumentException`.
 
---
 
## How every tool is aligned
 
The tool numbers are matched with the reference residues as follows:
 
| Tool | Key used | Chain check |
|------|----------|-------------|
| FR3D | The author residue number reported by the tool | No (FR3D gives the chain only in the file header) |
| RNAview | The author residue number | Yes |
| mc-annotate | The author residue number | Yes |
| Barnaba | The author residue number | No (Barnaba does not report the chain) |
| bpnet | The author residue number | Yes |
| x3dna-DSSR | The author residue number | Yes |
| RNApolis | The **modelled flags**: the ordinal of a residue among the residues with coordinates is mapped to the corresponding modelled residue of the reference | No |
 
RNApolis reports only a dot-bracket string, without residue numbers. The number of modelled residues of the reference chain must be equal to the length of the RNApolis sequence, otherwise an `IllegalArgumentException` is thrown. For 4PLX chain B, the RNApolis sequence has 73 residues and the reference has 76 positions, 73 of them with coordinates.
 
The nucleotide letter that the tool reports for a pair is kept. If it is A, C, G or U, the reference letter is also A, C, G or U and the two differ, a `WARN` suggests a wrong numbering or chain, and the pair is kept.
 
---
 
## Residues without coordinates
 
A residue without coordinates takes part in no pair, because no tool can annotate it. In the outputs:
 
- **BPSEQ and extended BPSEQ**: the position has its own row, with the letter of the reference sequence and partner `0`.
- **JSON**: the `residues` table has an entry for it, with `authSeqId` `null` and the `labelSeqId` (the only way to recognise it; there is no `modelled` field).
- **RNAML**: the position is in the numbering table and its letter is in `seq-data`; RNAML has no marker for it.
 
Chain B of 4PLX has no coordinates for the positions 56, 57 and 58. The output of bpnet for that chain, without and with the reference (the position of the rows after 58 shifts by three):
 
```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
 
String plain = unifier.process(toolOutput, ToolType.BPNET, OutputFormat.BPSEQ);
String aligned = unifier.processLocal(toolOutput, ToolType.BPNET, OutputFormat.BPSEQ, reference, "B");
 
System.out.println("rows without reference: " + plain.lines().count());
System.out.println("rows with reference:    " + aligned.lines().count());
System.out.println("-- without reference, rows 54-60");
plain.lines().skip(53).limit(7).forEach(System.out::println);
System.out.println("-- with reference, rows 54-60 (56, 57 and 58 have no coordinates)");
aligned.lines().skip(53).limit(7).forEach(System.out::println);
```
 
```
rows without reference: 73
rows with reference:    76
-- without reference, rows 54-60
54 U 2
55 C 0
56 A 0
57 A 0
58 A 0
59 A 0
60 A 0
-- with reference, rows 54-60 (56, 57 and 58 have no coordinates)
54 U 2
55 C 0
56 U 0
57 U 0
58 A 0
59 A 0
60 A 0
```
 
The JSON of the same run, around the missing residues:
 
```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
 
String json = unifier.processLocal(toolOutput, ToolType.BPNET, OutputFormat.JSON, reference, "B");
JsonNode residues = new ObjectMapper().readTree(json).get("residues");
System.out.println("entries in residues: " + residues.size());
for (int position = 55; position <= 59; position++) {
    System.out.println(residues.get(position - 1));
}
```
 
```
entries in residues: 76
{"position":55,"authSeqId":55,"insertionCode":null,"residueName":"C","labelSeqId":55}
{"position":56,"authSeqId":null,"insertionCode":null,"residueName":"U","labelSeqId":56}
{"position":57,"authSeqId":null,"insertionCode":null,"residueName":"U","labelSeqId":57}
{"position":58,"authSeqId":null,"insertionCode":null,"residueName":"A","labelSeqId":58}
{"position":59,"authSeqId":59,"insertionCode":null,"residueName":"A","labelSeqId":59}
```
 
---
 
## Modified nucleotides
 
The letter of a position follows this rule:
 
1. If the residue name is exactly `A`, `C`, `G` or `U`, that is the letter.
2. Otherwise, the letter is the one of the **parent** of the residue, only if the mmCIF file gives it in `_pdbx_struct_mod_residue` (`parent_comp_id`, exactly `A`, `C`, `G` or `U`). The row is found by `label_asym_id` and `label_seq_id` when the chain has the full sequence (also for a residue without coordinates), and by the author chain, number and insertion code for a chain without it.
3. Otherwise the letter is `N`. A PDB file has no such category, so its modified nucleotides are always `N`.
 
The residue name (`residueName`) is never changed, and the letter is never deduced from the name.
 
```java
// mmCIF with _pdbx_struct_mod_residue: the letter of a modified nucleotide is the one of its parent
ChainReference ribosome = ChainReferenceReader.read(new File("src/test/resources/mmcif/5LZA_chain_a_C1prime.cif"), "a");
for (int position : new int[] {515, 526, 1518}) {
    ReferenceResidue r = ribosome.residueAt(position);
    System.out.println("5LZA a, position " + position + ": " + r.residueName() + " -> letter " + r.letter() + ", authSeqId " + r.authSeqId());
}
 
// mmCIF without that category, and a PDB file: the letter of a modified nucleotide is N
ChainReference cif = ChainReferenceReader.read(new File("src/test/resources/mmcif/4PLX.cif"), "B");
ChainReference pdb = ChainReferenceReader.read(new File("src/test/resources/mmcif/4PLX_chain_B.pdb"), "B");
System.out.println("4PLX.cif B,   position 1: " + cif.residueAt(1).residueName() + " -> letter " + cif.residueAt(1).letter());
System.out.println("4PLX.pdb B, position 1: " + pdb.residueAt(1).residueName() + " -> letter " + pdb.residueAt(1).letter()
    + " (" + pdb.source() + ", " + pdb.length() + " positions)");
```
 
```
5LZA a, position 515: PSU -> letter U, authSeqId 516
5LZA a, position 526: G7M -> letter G, authSeqId 527
5LZA a, position 1518: MA6 -> letter A, authSeqId 1519
4PLX.cif B,   position 1: GTP -> letter N
4PLX.pdb B, position 1: GTP -> letter N (PDB, 73 positions)
```
 
---
 
## Insertion codes
 
Today's tools report no insertion code. The rule that is applied is provisional: a residue of the tool is looked up in the reference by its **author number without insertion code**.
 
- If the number exists in the reference only with an insertion code, the pair is discarded, with a `WARN`.
- If the number exists both with and without a code, the residue without code is used, and a `WARN` is logged once for that number.
 
---
 
## Discarded pairs and warnings
 
A pair is discarded, with a `WARN` that names the reason, when one of its residues:
 
- has no identity or no author number in the tool output;
- belongs to a chain different from `authChainId` (for the tools that report the chain);
- is not a modelled residue of the reference with that number (it does not exist or it has no coordinates), or exists only with an insertion code;
- for RNApolis, is at a position outside the sequence.
 
When no pair can be aligned, for instance when the chain of the reference is not the chain of the tool output, every pair is discarded and every row has partner `0`. The log written by a run that uses chain A of 4PLX for an output of chain B (with the logging configuration of [[Logging]], `rna2dunifier` at `INFO`):
 
```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");   // describes chain B
File reference = new File("src/test/resources/mmcif/4PLX.cif");
 
// chain A of the reference is not the chain of the tool output
String bpseq = unifier.processLocal(toolOutput, ToolType.BPNET, OutputFormat.BPSEQ, reference, "A");
long paired = bpseq.lines().filter(row -> !row.endsWith(" 0")).count();
System.out.println(bpseq.lines().count() + " rows, " + paired + " of them paired");
```
 
```
INFO  i.u.c.b.r.l.b.BpnetParserCustomListener - Finished bpnet file: sequence length = 73, total pairs = 35
WARN  i.u.c.b.r.r.ReferenceReindexer - BPNET: pair (5, 51) discarded: chain B is not the reference chain A
WARN  i.u.c.b.r.r.ReferenceReindexer - BPNET: pair (22, 31) discarded: chain B is not the reference chain A
...
INFO  i.u.c.b.r.r.ReferenceReindexer - Reindexed BPNET on chain A: 35 pairs in, 0 kept, 35 discarded
76 rows, 0 of them paired
```
 
Every method with a reference also logs one `INFO` line with the number of pairs read, kept and discarded.
 
---
 
## See also
 
[[Numbering and Identifiers]] · [[Core API]] · [[JSON Export]] · [[Known Limitations]] · [[FAQ]]
 
---
 
← [[Home]]
