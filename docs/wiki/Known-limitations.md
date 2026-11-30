# Known Limitations
 
What the library does not do, or does with a rule that may change. Each row says what happens and what to do.
 
---
 
## Input
 
| Limitation | Effect | What to do |
|------------|--------|------------|
| One chain per document | With a reference, the tool output must describe a single chain; a pair that has a residue of another chain is discarded (for the tools that report the chain). The JSON and RNAML documents describe one chain | Call the method once for each chain, with the output of the tool for that chain (see [[Reference Sequence]]) |
| x3dna-DSSR: only the JSON, only the top-level `pairs` | Pairs inside `helices`, `stems` and similar sections are not read; the text output of DSSR is not supported | Use the JSON output of DSSR |
| RNApolis: no residue numbers, first strand only | The positions are the indices of the sequence; without a reference the JSON `authSeqId` is a copy of the position. A file with several strands gives only the first one. With a reference, the number of residues with coordinates must match the length of the sequence | Give one strand per file; see [[Numbering and Identifiers]] |
| Barnaba: no chain, skipped residues | `structure.authAsymId` is `null`; the residues that Barnaba skips (such as `GTP1`) are not in the sequence and not in the positions | Pass the chain with `authChainId` when you use a reference |
| Insertion codes | No tool reports them. With a reference, a residue is looked up by its author number without insertion code; a number that exists only with a code is not found. The rule is provisional | See [[Reference Sequence]] |
| Auto-detection reads 4 096 bytes | A file whose signature is after the first 4 096 bytes is not recognised (`IllegalArgumentException`) | Give the `ToolType` explicitly |
 
## Reference structure
 
| Limitation | Effect | What to do |
|------------|--------|------------|
| PDB file as a reference | No full sequence: the positions are the ordinal among the residues with atoms, so there are no unmodelled residues, `labelSeqId` and `labelAsymId` are `null` and modified nucleotides have the letter `N`. A residue counts as a nucleotide when BioJava classifies it as one or when it is a `HETATM` residue with the atom `C1'` (provisional rule) | Prefer an mmCIF file |
| mmCIF chain without `_entity_poly_seq` | Treated as a PDB file, with a `WARN`; `labelAsymId` is filled, `labelSeqId` is `null` | |
| The letter of a modified nucleotide | Only the mmCIF category `_pdbx_struct_mod_residue` gives the parent, and only if it is exactly A, C, G or U; otherwise the letter is `N`. The letter is never deduced from the name | |
| The model | `structure.modelId` is always `1`, also when another `modelNumber` is used for the reference | |
| The network | The methods `process` and `parse` with a PDB ID download the file from RCSB and fail with an `IOException` without network | Download the file and use `processLocal`, or give a `CifDownloader` (see [[Examples]]) |
| No `processToFile` with a reference | There is no overload that writes the result to a file | Use `processLocal` and write the string (see [[Examples]]) |
| BioJava | It writes hundreds of `DEBUG` lines per chain without a `logback.xml`, and its provider setting is global to the JVM during the reading of a reference | See [[Logging]] and [[Migration Guide]] |
 
## Output
 
| Limitation | Effect | What to do |
|------------|--------|------------|
| Canonical BPSEQ | Only `cWW` is canonical, and each position has one partner; the other pairs of the position are discarded with a `WARN` | Use the extended BPSEQ or the JSON to see all the pairs |
| Stackings | Not in BPSEQ and extended BPSEQ | Use the JSON or the RNAML (only RNAview, mc-annotate and Barnaba report stackings) |
| Base triples | Only in the JSON; they are derived from the pairs, not reported by the tools | |
| RNAML | No base triples, no author numbers and no insertion codes, no chains, no Saenger classification, no stacking topology; no marker for residues without coordinates. It has not been validated with an external DTD validator | Use the JSON for this information (see [[RNAML Export]]) |
| JSON `sequence` | `null` when the tool gives no sequence and there is no reference (FR3D, RNAview, x3dna-DSSR) | Use a reference |
 
---
 
## See also
 
[[FAQ]] · [[Troubleshooting]] · [[Reference Sequence]]
 
---
 
← [[Home]]
