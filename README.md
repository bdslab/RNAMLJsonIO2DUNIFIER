# RNA2DUnifier

**RNA2DUnifier** is a Java library for parsing and unifying RNA secondary structure annotation files produced by multiple bioinformatics tools into a single, consistent format.

It is designed for researchers and developers who need a reliable, tool-agnostic representation of RNA base-pair interactions annotated with the full Leontis–Westhof nomenclature.

---

## 📚 Documentation

For detailed documentation please visit the [**RNA2DUnifier Wiki**](https://github.com/bdslab/RNAMLJsonIO2DUNIFIER/wiki).

---

## 🧬 Overview

RNA secondary structure annotation tools (FR3D, RNAview, RNApolis, mc-annotate, Barnaba, bpnet, x3dna-DSSR) each produce different, incompatible output formats.  
**RNA2DUnifier** provides a unified pipeline to:

- Automatically **detect the source tool** from file content
- **Parse** the tool-specific output using ANTLR4-based grammars
- **Convert** annotations into a unified model, classifying every interaction according to the **Leontis–Westhof** geometric nomenclature
- Optionally **align** the positions to a **reference structure** (an mmCIF or PDB file, downloaded from RCSB by PDB ID or given as a local file): the index of every output is then the position of the residue in the full sequence of the reference chain
- Export the result as **canonical BPSEQ**, **extended BPSEQ**, **JSON** or **RNAML**

**Scope of this release**: the library handles structures with a **single chain** (PDB or mmCIF). Support for structures with several chains is planned for a future version.

The library uses an **ANTLR4-based parser** for each supported tool, ensuring robust and formal parsing of all supported formats.

---

## 🔬 Supported Tools

| Tool | Output Format |
|------|--------------|
| **FR3D** | JSON (`"annotations"` key) |
| **RNAview** | Plain text (`BEGIN_base-pair` block) |
| **RNApolis** | FASTA header, `seq` line and one dot-bracket line per interaction family |
| **mc-annotate** | Plain text (`Residue conformations` section) |
| **Barnaba** | Tabular residue–pair annotations |
| **bpnet (BPFIND)** | Tabular pairs with `?` separator |
| **x3dna-DSSR** | JSON (`"pairs"` key) |

---

## ⚙️ Requirements

- Java **21+**
- Maven **3.8+**
- Libraries: ANTLR 4 runtime 4.13.2, SLF4J 2.0.17 with Logback 1.5.32, Jackson Databind 2.22.3 and BioJava (`biojava-structure`) 6.0.0 — Maven brings them all as transitive dependencies of the library, so there is nothing to add by hand
- Network access **only** for the methods that take a PDB ID (`process`, `processToFile` and `parse`, which download the mmCIF file from RCSB); every other method works offline, including the reading of a local reference file

---

## 📦 Installation

Build the library locally:

```bash
mvn clean install
```

Add dependency:

```xml
<dependency>
    <groupId>it.unicam.cs.bdslab</groupId>
    <artifactId>rna2d-unifier</artifactId>
    <version>1.0.0</version>
</dependency>
```

---

## 🚀 Basic Usage

### Parse a File with Explicit Tool Type

```java
RnaUnifier unifier = new RnaUnifier();

String result = unifier.process(
    new File("barnaba_output.out"),
    ToolType.BARNABA,
    OutputFormat.BPSEQE   // BPSEQ (canonical), BPSEQE (extended), JSON or RNAML
);

System.out.println(result);
```

---

### Parse with Auto-Detection

```java
RnaUnifier unifier = new RnaUnifier();

// Tool type is inferred automatically from the file content
String result = unifier.process(new File("rnaview_output.txt"), OutputFormat.BPSEQE);
```

---

### Write Output Directly to File

```java
unifier.processToFile(
    new File("fr3d_output.json"),
    ToolType.FR3D,
    new File("out.bpseq"),
    OutputFormat.BPSEQE
);
```

With a reference (see below), the result is written in the same way: `processToFileLocal` for a local mmCIF or PDB file, and `processToFile` with a PDB ID, which downloads the mmCIF file from RCSB:

```java
unifier.processToFileLocal(
    new File("4PLX_B.out"), ToolType.BPNET, new File("out.bpseq"), OutputFormat.BPSEQ, new File("4PLX.cif"), "B");

unifier.processToFile(
    new File("4PLX_B.out"), ToolType.BPNET, new File("out.bpseq"), OutputFormat.BPSEQ, "4PLX", "B");
```

The file is written in UTF-8 and an existing file is overwritten; if the call fails, the file is not created or changed.

---

### Parse from an InputStream

```java
try (InputStream is = new FileInputStream(myFile)) {
    String result = unifier.process(is, ToolType.RNAPOLIS, OutputFormat.BPSEQE);
}
```

---

### Align to a Reference Structure

With a reference, the index of every output format is the position of the residue in the **full sequence of the reference chain** (`_entity_poly_seq.num`, counted from 1, residues without coordinates included), instead of the numbering of the tool output. The tool output must describe a single chain, and `authChainId` is the author chain identifier (`auth_asym_id`) of the chain of the reference.

```java
// The reference is the mmCIF file of a PDB ID, downloaded from RCSB (and deleted after use)
String bpseq = unifier.process(
    new File("4PLX_B.out"), ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "B");

// The reference is a local mmCIF (.cif) or PDB (.pdb, .ent) file
String json = unifier.processLocal(
    new File("4PLX_B.out"), ToolType.BPNET, OutputFormat.JSON, new File("4PLX.cif"), "B");

// The enriched model, before any export (use parse for a PDB ID, parseLocal for a local file)
EnrichedRNASecondaryStructure model = unifier.parseLocal(
    new File("4PLX_B.out"), ToolType.BPNET, new File("4PLX.cif"), "B");
```

- `process`, `processLocal`, `parse` and `parseLocal` also exist without the `ToolType` (it is then detected automatically), with an `InputStream` instead of a `File`, and with a trailing `int modelNumber` (1-based, `1` when omitted) to select the model of the reference. `processToFile` and `processToFileLocal` take a `File` and also exist without the `ToolType` and with the `modelNumber`.
- Only the methods that take a PDB ID (`process`, `processToFile`, `parse`) use the network. The PDB ID can have four characters (`4PLX`) or the extended form (`pdb_00004plx`), in upper or lower case.
- A pair is discarded, with a `WARN` log, when one of its residues cannot be found in the reference: it has no author number, its chain is not the chain of the reference, it is not a residue of the reference with coordinates, its number is ambiguous in the reference and the tool does not report insertion codes, or (RNAview and bpnet) its position is outside the residues with coordinates or its author number differs from the one of the reference at that position.
- How a residue is found depends on the tool: by author number and insertion code (FR3D, x3dna-DSSR, mc-annotate, Barnaba), by its ordinal among the residues with coordinates, checked against the chain and the author number (RNAview, bpnet), or by the modelled flags (RNApolis). The capabilities of every tool (insertion code, chain and author number reported, family of alignment) are in the table of [Reference Sequence](https://github.com/bdslab/RNAMLJsonIO2DUNIFIER/wiki/Reference-sequence#capabilities-of-every-tool).
- After the alignment, the letters of the tool are compared with the ones of the reference, for every tool: the residues of the kept pairs where both letters are `A`, `C`, `G` or `U`, each position counted once. If at least 10 residues are compared and at least 20% of them differ, an `IllegalArgumentException` is thrown and no file is written: the numbering, the chain or the structure is probably wrong (for Barnaba, also a PDB file that was renumbered before the annotation, with no `# residue-map` lines in the output). Fewer different letters give one `WARN` with their positions, and the pairs are kept.
- RNAview can write only the last part of the chain name (`V` for `AV` in 4V9D). Such a chain is accepted, with one `WARN`: another chain whose name ends in the same way (`BV`) cannot be told apart with certainty.
- The letter of a modified nucleotide (a residue whose name is not exactly `A`, `C`, `G` or `U`) in an mmCIF reference with `_entity_poly_seq` is the one that the canonical sequence of the entity (`_entity_poly.pdbx_seq_one_letter_code_can`) has at its position, if it is `A`, `C`, `G` or `U`; otherwise the one of its parent in `_pdbx_struct_mod_residue`; otherwise `N`. An mmCIF chain without `_entity_poly_seq` uses only the parent, and a PDB reference always gives `N`. In 4PLX chain B the positions 1 (`GTP`) and 76 (`A23`) have the letters `G` and `A`.
- A PDB reference, or an mmCIF chain without `_entity_poly_seq`, has no full sequence: the positions are the ordinal among the residues with atoms. A `WARN` is logged for the mmCIF chain and none for a PDB file.

---

## 📄 Output Format

RNA2DUnifier produces four output formats, selected with the `OutputFormat` enum:

| `OutputFormat` | Output |
|----------------|--------|
| `BPSEQ` | Canonical BPSEQ: one row per position, with the partner of the canonical (cWW) pair, or `0` |
| `BPSEQE` | Extended BPSEQ: a header and, for every position, the partners of each Leontis–Westhof family |
| `JSON` | JSON document (schema version `0.4.0`) |
| `RNAML` | RNAML document |

**Canonical BPSEQ** — classic three-column format (`index nucleotide partner`), one row for every position of the sequence; `0` means unpaired. Only **cWW** pairs are canonical:

```
1 G 29
2 G 28
3 G 27
4 C 26
5 U 25
6 G 24
7 U 0
8 U 0
```

The canonical BPSEQ is one-to-one. When a position appears in more than one cWW pair, the pairs are stably sorted by the position of their first residue and scanned in that order: a pair is kept only if neither of its positions is used by a pair already kept, otherwise it is discarded and reported with a `WARN` log.

**Extended BPSEQ** — the columns `id nt` followed by one column per Leontis–Westhof family, aligned with spaces:

```
id nt cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS
1  G  29  0   0   0   0   0   0   0   0   0   0   0
2  G  28  0   0   0   0   0   0   0   0   0   0   0
3  G  27  0   0   0   0   0   0   0   0   0   0   0
```

> `0` means no partner of that type. Multiple partners of the same type at one position are comma-separated (e.g., `3,17`).

**JSON** and **RNAML** carry more than the BPSEQ formats. The JSON document lists every base pair with its family, edges, strand orientation and Saenger classification, plus the stackings, the base triples and a table of the residues; the RNAML document lists the base pairs and the stackings (no base triples). Both carry the provenance of the analysis (tool, tool version when the tool reports it, execution date). The author number and the insertion code of a residue are written only in the JSON document (`residues`): the RNAML document has the numbering table 1..N and the sequence, and neither of them. Without a reference the JSON residue table lists only the residues that take part in an interaction; with a reference it has one entry for every position of the chain, and a residue without coordinates has a `null` `authSeqId`. The structure of both documents is described in the design specifications: [JSON schema](docs/design/json-export/json-schema-spec.md) and [RNAML mapping](docs/design/rnaml-export/rnaml-mapping-spec.md).

---

## 🔬 Leontis–Westhof Nomenclature

All base-pair interactions are classified into the 12 geometric families:

| Code | Edges | Orientation |
|------|-------|-------------|
| cWW / tWW | Watson–Crick / Watson–Crick | cis / trans |
| cWH / tWH | Watson–Crick / Hoogsteen | cis / trans |
| cWS / tWS | Watson–Crick / Sugar Edge | cis / trans |
| cHH / tHH | Hoogsteen / Hoogsteen | cis / trans |
| cHS / tHS | Hoogsteen / Sugar Edge | cis / trans |
| cSS / tSS | Sugar Edge / Sugar Edge | cis / trans |

Canonical Watson–Crick pairs (A–U, G–C) are classified as **cWW**. **cWW is the only canonical family** for the library: the canonical BPSEQ contains cWW pairs only, while **tWW** and the other ten families appear in the extended BPSEQ, JSON and RNAML.

---

## 🔄 Tool Auto-Detection

When no `ToolType` is provided, RNA2DUnifier scans the first 4 096 bytes of the input for format-specific signatures:

The signals are checked in this order:

| Signal in content | Detected tool |
|-------------------|--------------|
| `BEGIN_base-pair` | RNAview |
| `Residue conformations` | mc-annotate |
| `>` **and** `seq ` | RNApolis |
| `# sequence `, or a line that starts with `# residue-map ` | Barnaba |
| JSON (starting with `{` or `[`) with `"annotations"` | FR3D |
| JSON (starting with `{` or `[`) with `"pairs"` | x3dna-DSSR |
| `?` separator + `W:WC`-style tokens | bpnet |
| First line that is not blank made of five or more fields separated by `\|` (the fifth an integer) followed by a TAB | FR3D (text format) |

The text format of FR3D is checked last. An initial UTF-8 byte order mark is ignored. If no signature matches, an `IllegalArgumentException` is thrown.

> The `RnaUnifier` methods wrap the input in a `BufferedInputStream` themselves. Only a direct call to `ParserFactory.detectTool(InputStream)` needs a stream that supports `mark()`/`reset()`.

---

## 📊 Logging

The library uses **SLF4J + Logback**. All parsing listeners emit structured log messages during processing.

| Level | When it appears |
|-------|----------------|
| `TRACE` | Residue-to-index mapping details |
| `DEBUG` | Entry/exit of parse sections |
| `INFO` | End-of-parse summaries (sequence length, pair count) |
| `WARN` | Skipped residues, malformed tokens, unresolvable pairs, pairs discarded by the reference alignment or by the canonical BPSEQ |

The library does not ship a `logback.xml`, so without one Logback logs everything from `DEBUG` up. The BioJava library, which reads the reference structure, is very verbose at that level (hundreds of `DEBUG` lines for a single chain): when you use a reference, keep `org.biojava` at `WARN`.

Place a `logback.xml` on the classpath to configure verbosity:

```xml
<configuration>
    <appender name="CONSOLE" class="ch.qos.logback.core.ConsoleAppender">
        <encoder>
            <pattern>%d{HH:mm:ss} %-5level %logger{36} – %msg%n</pattern>
        </encoder>
    </appender>
    <logger name="org.biojava" level="WARN"/>
    <logger name="it.unicam.cs.bdslab.rna2dunifier" level="WARN"/>
    <root level="WARN">
        <appender-ref ref="CONSOLE"/>
    </root>
</configuration>
```

---

## 🧪 Typical Use Cases

- Unifying RNA annotation datasets from heterogeneous tools
- Preprocessing interaction data for graph-based or ML pipelines
- Comparing base-pair annotations across different tools on the same structure
- Extracting specific LW interaction families for downstream analysis
- Batch conversion of tool outputs into a single normalized format

---

## ⚠️ Limitations

- Auto-detection reads only the first **4 096 bytes** — very short files may not be identified
- Nucleotide positions are **zero-based** internally; output is **1-based** (BPSEQ convention)
- Stacking interactions are parsed and stored but are **not exported** to BPSEQ and extended BPSEQ (they are in the JSON and RNAML documents)
- Without a reference, formats without explicit sequence data result in **`N` placeholders** in the output sequence; with a reference the sequence is the one of the reference, and a modified nucleotide gets the letter of the canonical sequence of the entity or of its parent when the mmCIF reference says it (`_entity_poly`, `_pdbx_struct_mod_residue`), otherwise `N`
- The canonical BPSEQ keeps **one partner per position**: when a position is in several cWW pairs, only the first pair, in the order described in the Output Format section, is kept
- Only structures with a **single chain** (PDB or mmCIF) are handled in this version; support for several chains is planned for a future version. A file with several chains can be split into one file per chain before it is annotated
- With a reference, the pairs with a residue that is not in the reference or has no coordinates are discarded
- The methods that take a PDB ID need **network access** to RCSB
- The other known limits (insertion codes, RNAview, Barnaba, bpnet, MC-Annotate) are listed in [Known Limitations](https://github.com/bdslab/RNAMLJsonIO2DUNIFIER/wiki/Known-limitations)
- Base triples are written to the JSON document only
- A direct call to `ParserFactory.detectTool` requires a stream that supports **mark/reset** (`BufferedInputStream`); the `RnaUnifier` methods wrap the input themselves

---

## 🧱 Architecture (Simplified)

```text
RnaUnifier                    ← Main facade
OutputFormat                  ← Enum: BPSEQ, BPSEQE, RNAML, JSON

parser/
  ToolType                    ← Enum of supported tools
  ParserFactory               ← Instantiates parsers, auto-detects tool
  RnaStructureParser          ← Common parser interface
  impl/                       ← One parser per tool

listeners/                    ← ANTLR tree-walk listeners (one per tool)

reference/                    ← Reference structure (mmCIF / PDB) and alignment
  ChainReferenceReader        ← Reads one chain of a reference file (BioJava, offline)
  ReferenceReindexer          ← Moves the tool positions onto the reference positions
  CifDownloader               ← PDB ID → temporary mmCIF file (RcsbCifDownloader: RCSB)

enrichment/
  RnaModelEnricher            ← ExtendedRNASecondaryStructure → EnrichedRNASecondaryStructure

models/
  ExtendedRNASecondaryStructure
  EnrichedRNASecondaryStructure
  Pair
  BondType
  ResidueId, Interaction, AnalysisProvenance, …

exporter/
  BpseqExporter               ← Converts model → BPSEQ / extended BPSEQ
  JsonExporter                ← Enriched model → JSON
  RnamlExporter               ← Enriched model → RNAML
```

---

## ❗ Error Handling

- `IOException` → file or stream could not be read, or the reference could not be read or downloaded
- `ParseException` → the input does not conform to the expected grammar: the message is `line L:C <description>` and the error offset is the column `C`; also for an empty input or one with only blank characters, a number out of the range of `int`, and an FR3D text file with more than one chain or model
- `IllegalArgumentException` → tool type cannot be auto-detected; with a reference, also a blank chain identifier, a `modelNumber` below 1, an invalid PDB ID, a chain or model that is not in the reference, or too many letters of the tool that differ from the ones of the reference
- `NullPointerException` → a `null` argument (thrown before anything is read)

---

## 🏛️ Project Information

- `Group`: it.unicam.cs.bdslab
- `Artifact`: rna2d-unifier
- `Version`: 1.0.0
- `Institution`: University of Camerino

---

## 🙏 Credits

RNA2DUnifier is based on the original library by Francesco Palozzi (University of Camerino). This version extends it and is maintained by Leonardo Castignani (University of Camerino).

The work was carried out at the University of Camerino under the supervision of Prof. Luca Tesei and Prof. Michela Quadrini, with Federico Di Petta.

---

## 📜 License
This project is licensed under the **Apache License, Version 2.0** – see the [LICENSE](LICENSE) file for details.

[![License](https://img.shields.io/badge/License-Apache%202.0-blue.svg)](https://opensource.org/licenses/Apache-2.0)
