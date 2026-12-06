# Troubleshooting
 
## "Unable to detect the tool type from the provided input"
 
The auto-detection heuristic did not recognise any known signature in the first 4 096 bytes. Use the explicit `ToolType` overload instead, or verify that the file is not corrupted or empty.
 
---
 
## Sequence contains many `N` characters
 
When a parser cannot find an explicit nucleotide label for a position, it inserts `'N'` as a placeholder. This is expected for positions that appear in interaction lines but not in the sequence header. A `WARN` log entry is emitted for each such case.
 
When you align to a reference, the sequence is the one of the reference. A modified nucleotide keeps `N` unless the reference is an mmCIF file that gives its letter: the canonical sequence of the entity (for a chain with the full sequence) or the parent of `_pdbx_struct_mod_residue`, in both cases exactly A, C, G or U; with a PDB reference every modified nucleotide is `N`.
 
---
 
## `IOException: mark/reset not supported`
 
This happens when `ParserFactory.detectTool` is called directly with a stream that does not support `mark()`/`reset()`. Wrap your `InputStream` in `new BufferedInputStream(...)` first:
 
```java
try (BufferedInputStream bis = new BufferedInputStream(new FileInputStream(myFile))) {
    ToolType tool = ParserFactory.detectTool(bis);
}
```
 
The auto-detecting methods of `RnaUnifier` wrap the input themselves, so they do not need this.
 
---
 
## The log is flooded with `DEBUG` lines when I use a reference
 
BioJava, which reads the reference structure, writes hundreds of `DEBUG` lines for a single chain when no `logback.xml` is present. Set the level of `org.biojava` to `WARN`; see [[Logging]].
 
---
 
## `IllegalArgumentException` when I pass a reference
 
Check that `authChainId` is the author chain identifier (`auth_asym_id`) of a chain of the reference, that `modelNumber` (if any) is at least 1 and exists in the reference, and that the PDB ID is valid. See [[Error Handling]] for the full list.
 
---
 
## Pairs are missing when I use a reference
 
A pair is discarded, with a `WARN` log, when one of its residues cannot be found in the reference: its chain is not the chain of the reference, it is not in the reference, has no coordinates, has an ambiguous number or (RNAview, bpnet) is at a position or has a number that is not the one of the reference. Make sure that the tool output and the reference describe the same chain of the same structure. With or without a reference, the parser also discards, with a `WARN`, a pair with a missing position or bond type, or with a position out of range.
 
---
 
## Wrong pairs or missing interactions
 
- Make sure you passed the correct `ToolType`. A mismatched tool type usually throws a `ParseException` with the line and the column of the first error; no partial structure is returned.
- Check `WARN`-level log output: skipped pairs are always reported with a reason. See [[Logging]] for how to enable `WARN` output.
---
 
## Pairs on the wrong residues with a Barnaba file of a compacted structure

The output of Barnaba for a PDB file that was compacted before running it has the indexes of the compacted file, not the author numbers. Without the `# residue-map` lines the index is read as the author number, and the pairs of a reference with insertion codes can end up on other residues, with `WARN` messages that say that the tool and the reference letters differ at a position. Keep the `# residue-map` lines; see [[Known Limitations]].

---

## Numbers don't match expected output
 
Positions in the `Pair` model are **zero-based**. The BPSEQ output is **1-based** (the exporter adds 1 when printing). If you read positions from `Pair.getPos1()` / `getPos2()` directly, add 1 to compare with BPSEQ output.
 
With a reference, the index of every output is the position of the residue in the full sequence of the reference chain, so it can differ from the residue numbers of the tool output. In the JSON document, the `residues` table gives for every `position` the `authSeqId` (the author number) and the `labelSeqId`.
 
**See also:** [[FAQ]] · [[Known Limitations]]
 
---
 
← [[Advanced Usage]] | [[Home]] →
 
