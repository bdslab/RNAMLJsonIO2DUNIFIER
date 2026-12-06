# JSON Export
 
`OutputFormat.JSON` produces a JSON document that describes **one analysis of one tool on one structure**. This page explains how to read it; the complete specification is in the repository (see below). The current schema version is **0.4.0**.
 
```java
String json = unifier.process(inputFile, ToolType.MCANNOTATE, OutputFormat.JSON);
```
 
---
 
## Structure of the document
 
| Key | Content |
|-----|---------|
| `schemaVersion` | The version of the schema, `"0.4.0"` |
| `structure` | Data of the whole document: `pdbId`, `sequence`, `header`, `modelId`, `authAsymId`, `labelAsymId` and `provenance` |
| `residues` | The table of the residues: `position`, `authSeqId`, `insertionCode`, `residueName`, `labelSeqId` |
| `basePairs` | The base pairs, with the two residues given by their `position` in the table |
| `stackings` | The stacking interactions |
| `baseTriples` | The base triples |
 
### `structure`
 
| Field | Meaning |
|-------|---------|
| `pdbId` | The identifier that the tool reports (FR3D: the structure and chain, such as `4PLX_B`; x3dna-DSSR only in the full JSON variant); otherwise `null` |
| `sequence` | `sequence[position - 1]` is the letter at that position. With a reference it is the sequence of the reference; without one it is the sequence of the tool, or `null` if the tool gives none (FR3D, RNAview, x3dna-DSSR) |
| `header` | The extra information of the tool, as it is (it can be empty: `{}`) |
| `modelId` | The model number: `1` without a reference; with a reference, the `modelNumber` of the reference that was read (also for the residues without interactions) |
| `authAsymId`, `labelAsymId` | The author chain and the label chain (see [[Numbering and Identifiers]]); `labelAsymId` only with an mmCIF reference |
| `provenance` | `toolName` (the name of `ToolType`), `toolVersion` (`null` unless the tool reports it: only the pair-only JSON of x3dna-DSSR) and `executionDate` (ISO-8601, the moment of the execution) |
 
### `residues`
 
One entry per residue. Without a reference, the table has only the residues that take part in an interaction. **With a reference, it has one entry for every position 1...N of the chain, with no gap**; a residue without coordinates has `authSeqId` `null` and its `labelSeqId`.
 
| Field | Meaning |
|-------|---------|
| `position` | The 1-based position; the key that the interactions use |
| `authSeqId` | The author number, `null` for a residue without coordinates (see [[Numbering and Identifiers]] for the tools that give no number) |
| `insertionCode` | The insertion code; `null` when the residue has none. The tools that report it are x3dna-DSSR, mc-annotate, FR3D (text format) and Barnaba (with a residue map); for the other tools the code of a residue of an interaction is `null` without a reference. With a reference, a residue of an interaction has the code that the tool wrote (`null` for the JSON format of FR3D), or, for RNAview, bpnet and RNApolis, the one of the reference residue; every other residue takes the code of the reference, and a residue without coordinates has `null`. It is written only in the JSON document, not in RNAML |
| `residueName` | The residue name as the tool writes it (`A23`, `GTP`...) |
| `labelSeqId` | The position in the full sequence of the reference; only with an mmCIF reference with the full sequence |
 
### `basePairs`, `stackings`, `baseTriples`
 
| Array | Fields |
|-------|--------|
| `basePairs` | `firstResidue`, `secondResidue` (positions), `normalizedFamily` (`cWW`, `tWH`... or `unknown`), `cisTransOrientation`, `firstEdge`, `secondEdge` (`W`, `H` or `S`, as reported for each residue), `strandOrientation` (`parallel`/`antiparallel`: only mc-annotate), `saengerClassification` (as the tool writes it: RNAview, mc-annotate, x3dna-DSSR) |
| `stackings` | `firstResidue`, `secondResidue`, `topology` (`upward`, `downward`, `outward` or `inward`: only mc-annotate). Only RNAview, mc-annotate and Barnaba report stackings |
| `baseTriples` | `residues`: three positions, in increasing order. The triples are derived from the pairs (a residue with at least two partners), because no tool reports them |
 
---
 
## The `null` rule
 
**Every key defined by the schema is always present.** A value that the tool does not report is written as an explicit `null`; a key is never omitted and a placeholder is never invented (`""`, `"n/a"`, `0`). Arrays and objects are never `null`: an empty list is `[]`. The only value that is converted is an empty sequence, which becomes `null`.
 
---
 
## Reading the document with Jackson
 
`jackson-databind` is one of the dependencies of the library, so it is already on the classpath of your project. The positions in `firstResidue` and `secondResidue` are the keys of the `residues` table:
 
```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
 
String text = unifier.processLocal(toolOutput, ToolType.BPNET, OutputFormat.JSON, reference, "B");
JsonNode document = new ObjectMapper().readTree(text);
 
System.out.println("schemaVersion: " + document.get("schemaVersion").asText());
document.fieldNames().forEachRemaining(name -> System.out.println("  key: " + name));
JsonNode structure = document.get("structure");
System.out.println("authAsymId " + structure.get("authAsymId").asText() + ", labelAsymId " + structure.get("labelAsymId").asText()
    + ", tool " + structure.get("provenance").get("toolName").asText());
System.out.println("residues: " + document.get("residues").size() + ", basePairs: " + document.get("basePairs").size()
    + ", stackings: " + document.get("stackings").size() + ", baseTriples: " + document.get("baseTriples").size());
 
// firstResidue and secondResidue are positions of the residues table
JsonNode residues = document.get("residues");
JsonNode pair = document.get("basePairs").get(0);
for (JsonNode candidate : document.get("basePairs")) {   // the pair with the lowest positions
    if (candidate.get("firstResidue").asInt() < pair.get("firstResidue").asInt()) {
        pair = candidate;
    }
}
System.out.println(pair.toPrettyString());
JsonNode first = residues.get(pair.get("firstResidue").asInt() - 1);
System.out.println("first residue: " + first);
```
 
```
schemaVersion: 0.4.0
  key: schemaVersion
  key: structure
  key: residues
  key: basePairs
  key: stackings
  key: baseTriples
authAsymId B, labelAsymId B, tool BPNET
residues: 76, basePairs: 33, stackings: 0, baseTriples: 11
{
  "firstResidue" : 2,
  "secondResidue" : 54,
  "normalizedFamily" : "cWW",
  "cisTransOrientation" : "cis",
  "firstEdge" : "W",
  "secondEdge" : "W",
  "strandOrientation" : null,
  "saengerClassification" : null
}
first residue: {"position":2,"authSeqId":2,"insertionCode":null,"residueName":"G","labelSeqId":2}
```
 
---
 
## What changes with a reference
 
With a reference (see [[Reference Sequence]]):
 
- `position` is the position in the full sequence of the chain, and `residues` has all the positions;
- `authSeqId` is `null` for the residues without coordinates;
- `labelSeqId` and `structure.labelAsymId` are filled when the reference is an mmCIF file (`labelSeqId` only if it has the full sequence), and they are `null` for a PDB reference;
- the sequence is the one of the reference.
 
---
 
## Which tool gives what
 
| Information | Tools |
|-------------|-------|
| Residue name as written by the tool | FR3D, RNAview, mc-annotate, bpnet, x3dna-DSSR |
| Strand orientation | mc-annotate |
| Saenger classification | RNAview, mc-annotate, x3dna-DSSR |
| Stackings | RNAview, mc-annotate, Barnaba |
| Stacking topology | mc-annotate |
| Tool version | x3dna-DSSR (pair-only JSON) |
 
All the other fields are filled by the library for every tool.
 
---
 
## Versioning of the schema
 
`schemaVersion` always travels with the document. A change that only adds keys or values increases the minor number (`0.3.0` to `0.4.0` added `labelSeqId` and `labelAsymId` and allowed `authSeqId` to be `null`); a key that is removed, renamed or changed in type makes a new major version. A consumer that validates the document with a strict schema should check `schemaVersion` first.
 
---
 
## Validating the document
 
The schema is written for JSON Schema draft 2020-12 and it forbids additional properties. Any validator that supports that draft can check a document against it: read the schema file, read the JSON text, and report the violations. The tests of the repository validate the documents of all the sample files in this way, using a validator that is a test-only dependency (it is not a dependency of the library, and it is not needed to read the documents).
 
---
 
## Where to find the specification
 
In the repository, in the folder `docs/design/json-export/`:
 
- `json-schema-spec.md`: the complete specification, field by field;
- `rna2dunifier-structure.schema.json`: the JSON Schema;
- `examples/`: complete documents produced by the library (`1YMO_A.mcannotate.example.json`, `1YMO_A.x3dna.example.json` and `4PLX_B.bpnet.reference.example.json`, with a reference).
 
---
 
## See also
 
[[Output Formats]] · [[RNAML Export]] · [[Enriched Model]] · [[Reference Sequence]]
 
---
 
← [[Home]]
