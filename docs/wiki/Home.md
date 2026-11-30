# RNA2DUnifier Wiki
 
> **Version:** 0.0.1 · **Java:** 21 · **Build system:** Maven
 
**RNA2DUnifier** is a Java library that reads the output of several RNA secondary structure analysis tools and converts it into a single, unified representation, available as **canonical BPSEQ**, **extended BPSEQ**, **JSON** and **RNAML**. When a reference structure (an mmCIF or PDB file) is given, the residues are indexed by their position in the full sequence of the reference chain. This allows downstream tools and pipelines to work with a consistent representation regardless of which tool produced the original annotation.
 
## Supported Tools
 
| Tool | Format type |
|------|-------------|
| FR3D | JSON |
| RNAview | Plain text |
| RNApolis | FASTA + tabular |
| mc-annotate | Plain text |
| Barnaba | Tabular annotations |
| bpnet (BPFIND) | Tabular annotations |
| x3dna-DSSR | JSON |
 
All interactions are classified using the **Leontis–Westhof** geometric nomenclature. In the extended BPSEQ each nucleotide position is associated with its pairing partners for every interaction family; the JSON and RNAML exports also carry the stackings and the provenance of the analysis.
 
---
 
## Wiki Pages
 
| Page | Description |
|------|-------------|
| [[Background]] | BPSEQ format, extended BPSEQ, and Leontis–Westhof nomenclature |
| [[Glossary]] | Definitions of the terms used in the Wiki |
| [[Architecture]] | Package structure and component overview |
| [[Getting Started]] | Prerequisites, build instructions, and adding as a dependency |
| [[Quick Start]] | Code examples to get running immediately, with or without a reference structure |
| [[Examples]] | Complete recipes with real output: the seven tools, references, files, streams, offline use, logging |
| [[Core API]] | Full reference for all public classes and methods |
| [[Enriched Model]] | The enriched model returned by `parse` and `parseLocal`, and how to read it |
| [[Reference Sequence]] | Aligning the positions to an mmCIF or PDB reference: cases, tools, unmodelled and modified residues |
| [[Numbering and Identifiers]] | Positions, author and label numbers and chains, and what each tool reports |
| [[Migration Guide]] | From the `boolean` API to `OutputFormat`, and the changes in behaviour |
| [[Supported Input Formats]] | Format details and examples for each of the seven tools |
| [[Output Formats]] | Canonical BPSEQ, extended BPSEQ, JSON and RNAML output structure |
| [[JSON Export]] | How to read the JSON document (schema 0.4.0) |
| [[RNAML Export]] | Structure of the RNAML document (mapping 0.3.0) |
| [[Auto-Detection]] | How tool type auto-detection works |
| [[Logging]] | Configuring SLF4J / Logback |
| [[Error Handling]] | Exception types and common causes |
| [[Running Tests]] | Running the test suite |
| [[Advanced Usage]] | Streams, reference structures, programmatic construction, custom exporters |
| [[Troubleshooting]] | Common issues and solutions |
| [[Known Limitations]] | What the library does not do, and what to do about it |
| [[FAQ]] | Short answers to common questions |
