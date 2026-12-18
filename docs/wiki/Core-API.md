# Core API
 
## RnaUnifier
 
`RnaUnifier` is the main facade class. Instantiate it with the default constructor, inject a custom `BpseqExporter`, or also a custom `CifDownloader` (for instance in tests, to avoid the network).
 
```java
// Default usage
RnaUnifier unifier = new RnaUnifier();
 
// With custom exporter
RnaUnifier withExporter = new RnaUnifier(myCustomExporter);
 
// With custom exporter and custom downloader of the reference mmCIF files
RnaUnifier withDownloader = new RnaUnifier(myCustomExporter, myDownloader);
```
 
### OutputFormat
 
Every method takes an `OutputFormat` (package `it.unicam.cs.bdslab.rna2dunifier`) that selects the result:
 
| Constant | Result |
|----------|--------|
| `BPSEQ` | Canonical BPSEQ: one row per position, with the partner of the canonical (cWW) pair, or `0` if unpaired. |
| `BPSEQE` | Extended BPSEQ: a header and, for every position, the partners of each of the 12 Leontis–Westhof families. |
| `JSON` | JSON document (schema version `0.4.0`). |
| `RNAML` | RNAML document. |
 
### Methods without a reference
 
The positions are those that the tool output gives.
 
| Method | Description |
|--------|-------------|
| `String process(File, ToolType, OutputFormat)` | Parse `File` using the specified tool parser. |
| `String process(File, OutputFormat)` | Same as above but auto-detects the tool type from the file content. |
| `String process(InputStream, ToolType, OutputFormat)` | Parse from an `InputStream` with explicit tool type. |
| `String process(InputStream, OutputFormat)` | Parse from an `InputStream` with auto-detection (the stream is wrapped in a `BufferedInputStream`). |
| `void processToFile(File, ToolType, File, OutputFormat)` | Parse and write the result directly to an output file. |
| `void processToFile(File, File, OutputFormat)` | Same, with auto-detection of tool type. |
 
### Methods with a reference
 
The reference is an mmCIF file downloaded from RCSB for a PDB ID, or a local mmCIF (`.cif`) or PDB (`.pdb`, `.ent`) file. The index of every output format is then the position of the residue in the full sequence of the reference chain (`_entity_poly_seq.num`, from 1, residues without coordinates included). Six methods exist: `process`, `processLocal`, `parse` and `parseLocal` have eight overloads each, and `processToFile` and `processToFileLocal` have four each, because the tool output is a `File` and never an `InputStream`:
 
| Method (shortest overload) | Description |
|----------------------------|-------------|
| `String process(File, ToolType, OutputFormat, String pdbId, String authChainId)` | Downloads the mmCIF file of `pdbId` from RCSB, aligns the tool output to the chain `authChainId` and returns the requested format. The downloaded file is temporary and is always deleted. |
| `void processToFile(File, ToolType, File outputFile, OutputFormat, String pdbId, String authChainId)` | As `process`, but writes the result to `outputFile` (in UTF-8, overwriting an existing file) instead of returning it. If the call fails, the file is not created or changed. |
| `String processLocal(File, ToolType, OutputFormat, File referenceFile, String authChainId)` | Same, with a local reference file. |
| `void processToFileLocal(File, ToolType, File outputFile, OutputFormat, File referenceFile, String authChainId)` | As `processLocal`, but writes the result to `outputFile`, as `processToFile` does. |
| `EnrichedRNASecondaryStructure parse(File, ToolType, String pdbId, String authChainId)` | As `process`, but returns the enriched model instead of a string. |
| `EnrichedRNASecondaryStructure parseLocal(File, ToolType, File referenceFile, String authChainId)` | As `processLocal`, but returns the enriched model instead of a string. |
 
The overloads are obtained by combining:

- the tool output as a `File` or as an `InputStream` (only a `File` for `processToFile` and `processToFileLocal`);
- the `ToolType` present, or omitted (the tool is then detected automatically);
- an optional trailing `int modelNumber`: the 1-based model of the reference (`1` when omitted).
 
```java
String json = unifier.processLocal(
    new File("4PLX_B.out"), ToolType.BPNET, OutputFormat.JSON, new File("4PLX.cif"), "B");
 
// Auto-detection of the tool, model 2 of the reference
String bpseq = unifier.processLocal(
    new File("4PLX_B.out"), OutputFormat.BPSEQ, new File("4PLX.cif"), "B", 2);

// The same result, written to a file
unifier.processToFileLocal(
    new File("4PLX_B.out"), ToolType.BPNET, new File("4PLX_B.json"), OutputFormat.JSON, new File("4PLX.cif"), "B");
```
 
How the reference is used:
 
- The tool output must describe a **single chain**; `authChainId` is the author chain identifier (`auth_asym_id`) of the chain **of the reference**.
- A pair is discarded, with a `WARN` log, when one of its residues cannot be found in the reference: it has no author number, its chain is not the chain of the reference, it is not a residue of the reference with coordinates, its number is ambiguous and the tool does not report insertion codes, or (RNAview and bpnet) its position is outside the residues with coordinates or its author number differs from the one of the reference. How a residue is found depends on the tool (see [[Reference Sequence]]).
- The reference is read offline (no network access is needed to read it). Only the methods with a PDB ID (`process`, `processToFile` and `parse`) download a file.
- The way the positions are obtained depends on the reference:
 
| Reference | Positions |
|-----------|-----------|
| mmCIF with `_entity_poly_seq` for the chain | `_entity_poly_seq.num`, including the residues without coordinates. |
| PDB file | The ordinal (from 1) among the residues with atoms. |
| mmCIF chain without `_entity_poly_seq` | As for a PDB file; a `WARN` is logged. |
 
- The nucleotide letter of a modified residue is, for an mmCIF reference with the full sequence, the one of the canonical sequence of the entity at its position (if it is exactly A, C, G or U), otherwise the parent of `_pdbx_struct_mod_residue` (if it is exactly A, C, G or U), otherwise `N`. A chain without the full sequence uses only the parent, and a PDB reference gives `N`. The residue name is not changed.
 
Errors:
 
| Exception | When |
|-----------|------|
| `NullPointerException` | An argument is `null` (thrown before anything is read or downloaded). |
| `IllegalArgumentException` | `authChainId` is blank, `modelNumber` is below 1, the PDB ID is not valid, the chain or the model is not in the reference, the reference type is unknown, the tool cannot be detected, or (RNApolis) the lengths do not match. |
| `IOException` | The tool output or the reference cannot be read or downloaded. |
| `ParseException` | The tool output does not conform to the expected format: a lexical or syntax error, an empty input or one with only blank characters, a number out of the range of `int`, or an FR3D text file with more than one chain or model. The message is `line L:C <description>` and the error offset is the column `C`. |
 
> **Note on `OutputFormat`:** `BPSEQE` gives the full extended BPSEQ (all 12 Leontis–Westhof columns); `BPSEQ` gives the canonical BPSEQ (one row per position, with the cWW partner or `0`).
 
---
 
## ToolType
 
An enum listing every supported tool. Import from `it.unicam.cs.bdslab.rna2dunifier.parser.ToolType`.
 
| Constant | Tool / Format |
|----------|---------------|
| `FR3D` | FR3D JSON output |
| `RNAVIEW` | RNAview plain-text output |
| `RNAPOLIS` | RNApolis FASTA + tabular output |
| `MCANNOTATE` | mc-annotate plain-text output |
| `BARNABA` | Barnaba tabular annotation output |
| `BPNET` | bpnet (BPFIND) tabular output |
| `X3DNA` | x3dna-DSSR JSON output |
 
---
 
## ParserFactory
 
A static factory with two responsibilities: creating parser instances and auto-detecting the tool type.
 
```java
// Get a parser manually
RnaStructureParser parser = ParserFactory.getParser(ToolType.RNAPOLIS);
 
// Detect the tool from a stream (stream must support mark/reset)
ToolType detected = ParserFactory.detectTool(bufferedInputStream);
```
 
### Detection heuristics
 
Auto-detection reads the first 4 096 bytes of the stream and looks for format-specific signatures:
 
| Priority | Signal | Detected tool |
|----------|--------|---------------|
| 1 | Contains `BEGIN_base-pair` | `RNAVIEW` |
| 2 | Contains `Residue conformations` | `MCANNOTATE` |
| 3 | Contains `>` **and** `seq ` | `RNAPOLIS` |
| 4 | Contains `# sequence ` | `BARNABA` |
| 5 | JSON (starting with `{` or `[`) with key `"annotations"` | `FR3D` |
| 6 | JSON (starting with `{` or `[`) with key `"pairs"` | `X3DNA` |
| 7 | Lines with `?` separator and `W:WC`-style tokens | `BPNET` |
 
If no signature matches, an `IllegalArgumentException` is thrown.
 
> **Important:** the stream passed to `ParserFactory.detectTool` must support `mark()`/`reset()`. Wrap a plain `FileInputStream` in a `BufferedInputStream` before calling this method. The `RnaUnifier` methods that detect the tool do this for you.
 
---
 
## RnaStructureParser
 
The interface implemented by all seven concrete parsers.
 
```java
public interface RnaStructureParser {
    ExtendedRNASecondaryStructure parse(InputStream inputStream)
            throws IOException, ParseException;
}
```
 
You do not normally need to use the concrete parsers directly — `ParserFactory.getParser(ToolType)` is the preferred way to obtain one.
 
---
 
## ExtendedRNASecondaryStructure
 
The domain model returned by the parsers. Build instances through the nested **Builder**.
 
### Builder usage
 
```java
ExtendedRNASecondaryStructure structure =
    new ExtendedRNASecondaryStructure.Builder()
        .setSequence("AUGCAUGC")
        .addPair(new Pair(0, 7, "A", "U", BondType.LEONTIS_WESTHOF_cWW))
        .addPair(new Pair(1, 6, "U", "G", BondType.LEONTIS_WESTHOF_tWW))
        .addHeaderInfo("PDB ID", "1YMO")
        .addHeaderInfo("Chain ID", "A")
        .build();
```
 
### Key methods
 
| Method | Returns | Description |
|--------|---------|-------------|
| `getSequence()` | `String` | The RNA nucleotide sequence (A, C, G, U, N). |
| `getPairs()` | `List<Pair>` | All base pairs including non-canonical and stacking. |
| `getCanonical()` | `List<Pair>` | Only canonical pairs (cWW). |
| `getHeaderInfo()` | `Map<String,String>` | Metadata such as PDB ID, Chain ID (unmodifiable). |
 
> **Builder note:** `addPair(Pair)` automatically adds the pair to both the full list and — if `pair.getType().isCanonical()` is true (cWW only) — to the canonical list. Use `setPairs()` / `setCanonical()` only when you want to replace the lists wholesale.
 
---
 
## EnrichedRNASecondaryStructure
 
The model that the JSON and RNAML exporters write, and that `parse` and `parseLocal` return. It wraps an `ExtendedRNASecondaryStructure` and adds the interactions, the residue identities and the provenance of the analysis. Instances are immutable.
 
| Method | Returns | Description |
|--------|---------|-------------|
| `getSource()` | `ExtendedRNASecondaryStructure` | The structure that was enriched. |
| `getBasePairInteractions()` | `List<BasePairInteraction>` | The base pairs, with edges, strand orientation and Saenger classification. |
| `getStackingInteractions()` | `List<StackingInteraction>` | The stackings. |
| `getBaseTripleInteractions()` | `List<BaseTripleInteraction>` | The base triples (derived from the pairs). |
| `getResidueByPosition()` | `SortedMap<Integer, ResidueId>` | The identity (author number, residue name, …) of the residues that take part in an interaction, by **zero-based** position (add 1 for the BPSEQ index). |
| `getReferenceResidues()` | `SortedMap<Integer, ResidueId>` | With a reference: one entry for every position of the reference chain (zero-based keys); empty without a reference. |
| `getProvenance()` | `AnalysisProvenance` | Tool, tool version (when reported) and execution date. |
 
---
 
## Pair
 
Represents a single base-pair interaction. Instances are immutable. Two `Pair` objects are equal if they share the same unordered position pair, the same bond type and the same unordered nucleotide labels (i.e., swapping pos1/pos2, together with their nucleotides, still yields the same pair).
 
### Constructors
 
```java
// Minimal: positions + bond type
Pair pair = new Pair(0, 29, BondType.LEONTIS_WESTHOF_cWW);
 
// With nucleotide labels
Pair labelled = new Pair(0, 29, "G", "C", BondType.LEONTIS_WESTHOF_cWW);
 
// Via Builder
Pair built = new Pair.Builder()
    .setPos1(0)
    .setPos2(29)
    .setNucleotide1("G")
    .setNucleotide2("C")
    .setType(BondType.LEONTIS_WESTHOF_cWW)
    .build();
```
 
### Key methods
 
| Method | Returns | Description |
|--------|---------|-------------|
| `getPos1()` | `int` | Zero-based index of the first nucleotide. |
| `getPos2()` | `int` | Zero-based index of the second nucleotide. |
| `getType()` | `BondType` | The Leontis–Westhof bond type. |
| `getNucleotide1()` | `String` | Nucleotide label at pos1 (may be `null`). |
| `getNucleotide2()` | `String` | Nucleotide label at pos2 (may be `null`). |
 
> **Positions are zero-based internally.** The exporters convert them to 1-based indices in the BPSEQ output.
 
---
 
## BondType
 
An enum covering all Leontis–Westhof families plus special types.
 
```java
// Get a BondType from a string label (case-insensitive)
BondType type = BondType.fromString("cWW");   // → LEONTIS_WESTHOF_cWW
BondType other = BondType.fromString("tHS");  // → LEONTIS_WESTHOF_tHS
BondType none = BondType.fromString(null);    // → UNKNOWN
 
// Query the type
type.isCanonical();   // true for cWW only
type.isCis();         // true for all cXX types
type.isTrans();       // true for all tXX types
type.getInfo();       // e.g. "cWW", "tHS", "stacking", "unknown"
 
// Retrieve all 12 LW types in a consistent order
List<BondType> lwFamilies = BondType.getLeontisWesthofFamily();
```
 
### Special values
 
| Constant | Meaning |
|----------|---------|
| `UNKNOWN` | Unclassified or unrecognised bond |
| `STACKING` | Base-stacking interaction (not a base pair) |
 
`fromString` normalises the string: it uppercases it and corrects reversed edge notation (e.g., `SH` → `HS`, `SW` → `WS`, `HW` → `WH`) before matching.
 
---
 
## BpseqExporter
 
Converts an `ExtendedRNASecondaryStructure` into a string. `RnaUnifier` uses it for `OutputFormat.BPSEQ` and `OutputFormat.BPSEQE`.
 
```java
BpseqExporter exporter = new BpseqExporter();
 
// Full extended BPSEQ (12 LW columns)
String extended = exporter.printExtendedBPSEQ(structure);
 
// Canonical BPSEQ (cWW pairs only; a position without a canonical partner has partner 0)
String canonical = exporter.printCanonicalBPSEQ(structure);
```
 
### Extended BPSEQ output structure
 
```
id nt cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS
1  G  29  0   0   0   0   0   0   0   0   0   0   0
2  G  28  0   0   0   0   0   0   0   0   0   0   0
...
```
 
The columns are separated and aligned with spaces. If a nucleotide has multiple partners of the same type (e.g., two cWH interactions), the partners are comma-separated: `3,17`.
 
### Canonical BPSEQ output structure
 
```
1 G 29
2 G 28
...
7 U 0
```
 
> Every position of the sequence has a row; a position with no canonical partner has partner `0`. When a position is in several cWW pairs, only one pair is kept (see [[Output Formats]]).
 
---
 
## JsonExporter and RnamlExporter
 
Both take an `EnrichedRNASecondaryStructure` and return the document as a string with `export`. They are used by `RnaUnifier` for `OutputFormat.JSON` and `OutputFormat.RNAML`.
 
```java
EnrichedRNASecondaryStructure enriched =
    unifier.parseLocal(new File("4PLX_B.out"), ToolType.BPNET, new File("4PLX.cif"), "B");
 
String json = new JsonExporter().export(enriched);
String rnaml = new RnamlExporter().export(enriched);
```
 
**See also:** [[Reference Sequence]] · [[Enriched Model]]
 
---
 
← [[Quick Start]] | Next: [[Supported Input Formats]] →
 
