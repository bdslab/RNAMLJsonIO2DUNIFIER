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
| Downloaded from RCSB for a PDB ID (the temporary file is deleted after use) | `process`, `processToFile`, `parse` with `pdbId` | mmCIF |
| A local file | `processLocal`, `processToFileLocal`, `parseLocal` with `referenceFile` | `.cif` (mmCIF), `.pdb`, `.ent` (PDB) |
 
The position of a residue is its `_entity_poly_seq.num` (the SEQRES position), counted from 1, with the unmodelled residues included. The file is read offline with BioJava; see [[Core API]] for the signatures.
 
### The three kinds of reference
 
The behaviour depends on the file and on the chain:
 
| Reference | `ReferenceSource` | Position | Residues without coordinates | JSON `labelSeqId` | JSON `structure.labelAsymId` |
|-----------|-------------------|----------|------------------------------|-------------------|------------------------------|
| mmCIF with `_entity_poly_seq` for the chain | `MMCIF_WITH_SEQRES` | `_entity_poly_seq.num`, the full sequence | In the sequence, with a `null` `authSeqId` | The position | `label_asym_id` of the chain |
| PDB file | `PDB` | Ordinal among the nucleotide residues with atoms | None: the file lists only residues with atoms | `null` | `null` |
| mmCIF without `_entity_poly_seq` for the chain | `MMCIF_WITHOUT_SEQRES` | As for a PDB file; a `WARN` is logged | None | `null` | `label_asym_id` of the chain |
 
For the two cases without the full sequence, a residue counts as a nucleotide when BioJava classifies it as one, or when it is a `HETATM` residue that has the atom `C1'`; waters, ions and ligands without `C1'` are left out. The case is decided chain by chain. A `WARN` is logged only for the mmCIF chain; nothing is logged for a PDB file, which never has the full sequence.
 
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
 
The tool numbers are matched with the reference residues in one of three ways, chosen by the tool:

1. **By author number and insertion code** (FR3D, x3dna-DSSR, mc-annotate, Barnaba): the residue is looked up in the reference by the author number and the insertion code that the tool gives (see [Insertion codes](#insertion-codes)).
2. **By compacted index, with checks** (RNAview, bpnet): the position that the tool gives is the ordinal of the residue among the **residues with coordinates** of the reference chain, counted from 1, so the residues without coordinates are skipped. The author chain, the range and the author number that the tool printed check it (see below).
3. **By the modelled flags** (RNApolis): the tool gives no number, and the ordinal of a residue among the residues with coordinates is mapped to the corresponding modelled residue of the reference.
 
| Tool | Key used | Chain check |
|------|----------|-------------|
| FR3D | The author number and the insertion code (the text format gives the code, the JSON format does not) | Text format: yes. JSON format: no (it gives the chain only in the file header) |
| RNAview | The compacted index, checked against the author number | Yes: the chain printed is equal to `authChainId` or is its last part |
| mc-annotate | The author number and the insertion code | Yes |
| Barnaba | The author number (the index of the residue, or the number of the residue map) and the insertion code of the residue map, if any | No (Barnaba does not report the chain) |
| bpnet | The compacted index, checked against the author number | Yes: equal to `authChainId` |
| x3dna-DSSR | The author number and the insertion code | Yes |
| RNApolis | The **modelled flags** | No |

For the first family, a pair is discarded when a residue has an author chain (when the tool gives one) that is not `authChainId`. For the second family the chain is checked first. For bpnet it must be equal to `authChainId`. For RNAview it is accepted when it is equal to `authChainId` or when `authChainId` ends with it: RNAview writes `V` for the author chain `AV` of 4V9D. The rule for RNAview is inferred from that single example. A chain that the tool does not give is not compared. A pair of the second family is also discarded, with a `WARN`, when its position is not between 1 and the number of residues with coordinates of the chain, or when the author number that the tool printed is not the author number of the residue of the reference at that position (wrong numbering or chain). The residue that is kept takes the chain, the author number and the insertion code of the reference residue, and keeps the residue name of the tool.
 
RNApolis reports only a dot-bracket string, without residue numbers. The number of modelled residues of the reference chain must be equal to the length of the RNApolis sequence, otherwise an `IllegalArgumentException` is thrown. For 4PLX chain B, the RNApolis sequence has 73 residues and the reference has 76 positions, 73 of them with coordinates.
 
The nucleotide letter that the tool reports for a pair is kept. If it is A, C, G or U, the reference letter is also A, C, G or U and the two differ, a `WARN` suggests a wrong numbering or chain, and the pair is kept.
 
### Capabilities of every tool

| Tool | Insertion code reported | Author chain reported | Author number reported | Family of alignment |
|------|:-----------------------:|:---------------------:|:----------------------:|---------------------|
| FR3D, text format | Yes (in the unit id) | Yes | Yes | Author number and insertion code |
| FR3D, JSON format | No | No (file header only) | Yes (`seq_id`) | Author number; the code is unknown |
| x3dna-DSSR | Yes (`^X` after the number, as in `A.C190^A`) | Yes | Yes | Author number and insertion code |
| mc-annotate | Yes (`.X` after the number, as in `A190.A`) | Yes | Yes | Author number and insertion code |
| Barnaba | Only with `# residue-map` lines | No | Yes | Author number and insertion code |
| RNAview | No | Yes (it can be shortened) | Yes | Compacted index |
| bpnet | No (its insertion code column is always `?` and is not stored) | Yes | Yes | Compacted index |
| RNApolis | No | No | No | Modelled flags |

A tool that reports the insertion code writes it for every residue that has one, so a residue without a code has none. For a tool that does not, a residue without a code is a residue whose code is unknown.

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
2. Otherwise, for an mmCIF chain with the full sequence, the letter is the one that the **canonical sequence** of the entity (`_entity_poly.pdbx_seq_one_letter_code_can`, in which every modified residue has the letter of its parent) has at the position of the residue, if that letter is exactly `A`, `C`, `G` or `U`.
3. Otherwise, the letter is the one of the **parent** of the residue, only if the mmCIF file gives it in `_pdbx_struct_mod_residue` (`parent_comp_id`, exactly `A`, `C`, `G` or `U`). The row is found by `label_asym_id` and `label_seq_id` when the chain has the full sequence (also for a residue without coordinates), and by the author chain, number and insertion code for a chain without it.
4. Otherwise the letter is `N`. A PDB file has neither category, so its modified nucleotides are always `N`.

The canonical sequence is not used for a chain without the full sequence (an mmCIF chain without `_entity_poly_seq`, or a PDB file): there the position is the ordinal among the residues with atoms, which is not the position of the canonical sequence. If the canonical sequence does not have as many letters as the chain has positions, it is not used and one `WARN` says it. If the canonical sequence and the parent give different letters, the canonical sequence is used and a `WARN` names the chain, the position, the residue name and the two letters.
 
The residue name (`residueName`) is never changed, and the letter is never deduced from the name.
 
```java
// mmCIF with the full sequence: the letter of a modified nucleotide is the one of the canonical sequence (its parent)
ChainReference ribosome = ChainReferenceReader.read(new File("src/test/resources/mmcif/5LZA_chain_a_C1prime.cif"), "a");
for (int position : new int[] {515, 526, 1518}) {
    ReferenceResidue r = ribosome.residueAt(position);
    System.out.println("5LZA a, position " + position + ": " + r.residueName() + " -> letter " + r.letter() + ", authSeqId " + r.authSeqId());
}
 
// 4PLX chain B: the first and the last position are modified nucleotides (GTP and A23).
// With the full sequence they have the letters of the canonical sequence; without it, and for a PDB file, there is
// no parent either, so the letter is N
for (String name : new String[] {"4PLX.cif", "4PLX_no_seqres.cif", "4PLX_chain_B.pdb"}) {
    ChainReference chain = ChainReferenceReader.read(new File("src/test/resources/mmcif/" + name), "B");
    ReferenceResidue first = chain.residueAt(1);
    ReferenceResidue last = chain.residueAt(chain.length());
    System.out.println(name + " B (" + chain.source() + ", " + chain.length() + " positions): position 1: "
        + first.residueName() + " -> letter " + first.letter() + "; position " + chain.length() + ": "
        + last.residueName() + " -> letter " + last.letter());
}
```
 
```
5LZA a, position 515: PSU -> letter U, authSeqId 516
5LZA a, position 526: G7M -> letter G, authSeqId 527
5LZA a, position 1518: MA6 -> letter A, authSeqId 1519
4PLX.cif B (MMCIF_WITH_SEQRES, 76 positions): position 1: GTP -> letter G; position 76: A23 -> letter A
4PLX_no_seqres.cif B (MMCIF_WITHOUT_SEQRES, 73 positions): position 1: GTP -> letter N; position 73: A23 -> letter N
4PLX_chain_B.pdb B (PDB, 73 positions): position 1: GTP -> letter N; position 73: A23 -> letter N
```
 
---
 
## Insertion codes
 
Four tools report the insertion code of a residue: x3dna-DSSR, mc-annotate, FR3D in its text format and Barnaba with a residue map (see the table of the capabilities above). For these tools a residue without a code has none. FR3D in its JSON format, RNAview, bpnet and RNApolis do not report it: for them a residue without a code is a residue whose code is unknown.

For the tools that find the residue by author number, the lookup in the reference is exact on the pair (author number, insertion code), and only residues with coordinates are found:

- A residue **with** a code is looked up by the exact key (number, code), whether or not the tool reports the codes. If the reference has no residue with that number and code, the pair is discarded, with a `WARN` that lists the codes that the number has.
- A residue **without** a code, from a tool that reports the codes, is looked up by the exact key (number, no code). If the number exists in the reference only with codes, the pair is discarded.
- A residue **without** a code, from a tool that does not report the codes (FR3D, JSON format), is kept only if its number is not ambiguous: the number must not exist in the reference both without and with a code. If it does, no residue is preferred, the pair is discarded and a `WARN` is logged once for that number.
 
RNAview and bpnet do not use the insertion code to find the residue: the compacted index identifies it, and the residue that is kept takes the insertion code of the reference residue.
 
---
 
## Discarded pairs and warnings
 
A pair is discarded, with a `WARN` that names the reason, when one of its residues:
 
- has no identity or no author number in the tool output;
- has an author chain that is not accepted for `authChainId`, for the tools that report the chain: it must be equal to `authChainId`, and for RNAview it can also be the last part of it;
- is not a modelled residue of the reference with that number and insertion code (it does not exist or it has no coordinates), exists only with an insertion code, or, for a tool that does not report the codes, has a number that is ambiguous in the reference;
- for RNAview and bpnet, is at a position outside the residues with coordinates of the chain, or has an author number different from the one of the reference at that position;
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
INFO  i.u.c.b.r.l.b.BpnetParserCustomListener - Finished bpnet file: sequence length = 73, total pairs = 33
WARN  i.u.c.b.r.r.ReferenceReindexer - BPNET: pair (2, 54) discarded: chain B is not the reference chain A
WARN  i.u.c.b.r.r.ReferenceReindexer - BPNET: pair (4, 52) discarded: chain B is not the reference chain A
...
INFO  i.u.c.b.r.r.ReferenceReindexer - Reindexed BPNET on chain A: 33 pairs in, 0 kept, 33 discarded
76 rows, 0 of them paired
```
 
Every method with a reference also logs one `INFO` line with the number of pairs read, kept and discarded.
 
---
 
## See also
 
[[Numbering and Identifiers]] · [[Core API]] · [[JSON Export]] · [[Known Limitations]] · [[FAQ]]
 
---
 
← [[Home]]
