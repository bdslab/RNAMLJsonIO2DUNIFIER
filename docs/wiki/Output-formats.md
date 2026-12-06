# Output Formats
 
`RnaUnifier` produces four output formats, selected with the `OutputFormat` enum:
 
| `OutputFormat` | Output |
|----------------|--------|
| `BPSEQ` | [Canonical BPSEQ](#canonical-bpseq) |
| `BPSEQE` | [Extended BPSEQ](#extended-bpseq) |
| `JSON` | [JSON document](#json) |
| `RNAML` | [RNAML document](#rnaml) |
 
---
 
## Canonical BPSEQ
 
The canonical BPSEQ follows the classic three-column format (`index nucleotide partner`). It has **one row for every position** of the sequence, and the partner is `0` for a position that is not in a canonical pair. **Only cWW pairs are canonical**:
 
```
1 G 29
2 G 28
3 G 27
4 C 26
5 U 25
6 G 24
7 U 0
8 U 0
...
```
 
The canonical BPSEQ is one-to-one. When a position appears in more than one cWW pair, the pairs are stably sorted by their first position and scanned in that order: a pair is kept only if neither of its positions is already used by a kept pair, otherwise it is discarded (with a `WARN` log, except when it repeats a kept pair).
 
To produce canonical BPSEQ, pass `OutputFormat.BPSEQ`:
 
```java
String result = unifier.process(inputFile, ToolType.FR3D, OutputFormat.BPSEQ);
```
 
---
 
## Extended BPSEQ
 
The extended BPSEQ is a text file with a header line and one row per nucleotide position. The columns are separated and aligned with spaces: `id`, `nt`, and one column per Leontis–Westhof interaction family:
 
```
id nt cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS
1  G  29  0   0   0   0   0   0   0   0   0   0   0
2  G  28  0   0   0   0   0   0   0   0   0   0   0
3  G  27  0   0   0   0   0   0   0   0   0   0   0
...
```
 
- Every nucleotide in the sequence appears (one row per position).
- `0` means no partner of that type.
- Multiple partners for a single type at one position are listed as comma-separated values (e.g., `3,17`).
 
To produce extended BPSEQ, pass `OutputFormat.BPSEQE`:
 
```java
String result = unifier.process(inputFile, ToolType.FR3D, OutputFormat.BPSEQE);
```
 
---
 
## JSON
 
`OutputFormat.JSON` produces a JSON document that follows the schema version `0.4.0`. Its top-level keys are:
 
| Key | Content |
|-----|---------|
| `schemaVersion` | The version of the schema (`"0.4.0"`). |
| `structure` | `pdbId`, `sequence`, `header`, `modelId`, `authAsymId`, `labelAsymId` and the `provenance` of the analysis (`toolName`, `toolVersion`, `executionDate`). |
| `residues` | The residue table: `position`, `authSeqId`, `insertionCode`, `residueName` and `labelSeqId`. It is the only output that has the author number and the insertion code. |
| `basePairs` | The base pairs: the two residues (by `position`), the family, cis/trans orientation, the two edges, the strand orientation and the Saenger classification. |
| `stackings` | The stacking interactions. |
| `baseTriples` | The base triples. |
 
A missing value is written as an explicit `null`. A fragment:
 
```json
{
  "schemaVersion": "0.4.0",
  "structure": {
    "authAsymId": "B",
    "labelAsymId": "B",
    "provenance": { "toolName": "BPNET", "toolVersion": null }
  },
  "residues": [
    { "position": 1, "authSeqId": 1, "insertionCode": null, "residueName": "GTP", "labelSeqId": 1 }
  ]
}
```
 
- **Without a reference** the residue table lists only the residues that take part in an interaction, and `position` is the index used by the BPSEQ output.
- **With a reference** (see [[Core API]]) the table has one entry for every position 1…N of the reference chain, and `position` is the position in the full sequence of the chain. A residue without coordinates in the reference has a `null` `authSeqId`; `labelSeqId` is filled when the reference is an mmCIF file with the full sequence, and `structure.labelAsymId` when it is an mmCIF file (both are `null` with a PDB reference).
 
```java
String result = unifier.process(inputFile, ToolType.MCANNOTATE, OutputFormat.JSON);
```
 
---
 
## RNAML
 
`OutputFormat.RNAML` produces an RNAML document (version 1.1) with the sequence, a single numbering table that runs from 1 to the number of positions, the base pairs, the stackings and the provenance of the analysis (an `analysis` element with the tool name, its version when reported and the execution date). Base triples are not written to RNAML. RNAML has the positions and the sequence, but not the author number and the insertion code of the residues, which are only in the JSON document.
 
```xml
<rnaml version="1.1">
  <molecule analysis-ids="an1" id="mol1">
    <sequence>
      <numbering-system id="num1" used-in-file="true">
        <numbering-table length="47">1 2 3 4 5 6 7 8 9 10
...
```
 
```java
String result = unifier.process(inputFile, ToolType.MCANNOTATE, OutputFormat.RNAML);
```
 
**See also:** [[JSON Export]] · [[RNAML Export]]
 
---
 
← [[Supported Input Formats]] | Next: [[Auto-Detection]] →
 
