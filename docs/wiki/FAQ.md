# FAQ
 
---
 
## Why are the positions different from the numbers of the tool?
 
Every tool numbers the residues in its own way, and the library uses its own positions: without a reference they are the positions of the tool output, with a reference they are the positions in the full sequence of the chain. The author number of the tool is in the JSON `residues` table. See [[Numbering and Identifiers]] and [[Reference Sequence]].
 
## What is the chain parameter?
 
`authChainId` is the author chain identifier (`auth_asym_id`) of the chain **of the reference** to which the tool output is aligned. The tool output must describe that single chain. See [[Reference Sequence]].
 
## Do I need the internet?
 
Only for the methods that take a PDB ID (`process`, `processToFile` and `parse`): they download the mmCIF file from RCSB. Every other method works offline, including the reading of a local reference file. You can also give your own `CifDownloader`. See [[Getting Started]] and [[Examples]].
 
## Why is there an `N` in the sequence?
 
The tool gave no letter for the position, or the residue is a modified nucleotide whose letter is not known: with an mmCIF reference that has the full sequence, the canonical sequence of the entity or `_pdbx_struct_mod_residue` gives it; a chain without the full sequence uses only `_pdbx_struct_mod_residue`, and a PDB reference gives no letter. See [[Reference Sequence]] and [[Troubleshooting]].
 
## Why does a pair disappear?
 
With a reference, a pair is discarded when one of its residues cannot be found in the reference (it is in another chain, it is not in the reference or has no coordinates, its number is ambiguous, or its position or number is not the one of the reference); every discard is reported with a `WARN`. With or without a reference, the parser also discards a pair, with a `WARN`, when a position or the bond type is missing or out of range. In the canonical BPSEQ, only one cWW pair is kept for each position. See [[Reference Sequence]] and [[Output Formats]].
 
## Which output format should I use?
 
| Need | Format |
|------|--------|
| A classic three-column secondary structure | `BPSEQ` |
| All the pairs of every Leontis-Westhof family in a text table | `BPSEQE` |
| To read the structure from a program, with residues, stackings and triples | `JSON` |
| To exchange the structure with software that reads RNAML | `RNAML` |
 
See [[Output Formats]], [[JSON Export]] and [[RNAML Export]].
 
## How do I reduce the messages of BioJava?
 
Set the level of the logger `org.biojava` to `WARN` in your `logback.xml`. See [[Logging]].
 
## How do I process several chains or several models?
 
Call the method once for each chain, with the tool output of that chain and its `authChainId`; use the `modelNumber` overloads to select the model of the reference. See [[Core API]] and [[Known Limitations]].
 
## How do I move from the `boolean` to `OutputFormat`?
 
`true` is `OutputFormat.BPSEQE` and `false` is `OutputFormat.BPSEQ`. See [[Migration Guide]].
 
## Why is `authAsymId` `null` in the JSON?
 
The tool does not report the chain of the residues (Barnaba) and there is nothing to take it from; RNApolis receives the chain of the reference. See [[Numbering and Identifiers]].
 
## Where are the specifications and the examples?
 
In the repository, in `docs/design/json-export/` (schema, specification and example documents) and in `docs/design/rnaml-export/` (mapping and examples). See [[JSON Export]] and [[RNAML Export]].
 
---
 
← [[Home]]
