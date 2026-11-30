# Troubleshooting
 
## "Unable to detect the tool type from the provided input"
 
The auto-detection heuristic did not recognise any known signature in the first 4 096 bytes. Use the explicit `ToolType` overload instead, or verify that the file is not corrupted or empty.
 
---
 
## Sequence contains many `N` characters
 
When a parser cannot find an explicit nucleotide label for a position, it inserts `'N'` as a placeholder. This is expected for positions that appear in interaction lines but not in the sequence header. A `WARN` log entry is emitted for each such case.
 
When you align to a reference, the sequence is the one of the reference. A modified nucleotide keeps `N` unless the reference is an mmCIF file whose `_pdbx_struct_mod_residue` category gives a parent that is exactly A, C, G or U; with a PDB reference every modified nucleotide is `N`.
 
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
 
A pair is discarded, with a `WARN` log, when one of its residues belongs to a different chain, is not in the reference or has no coordinates. Make sure that the tool output and the reference describe the same chain of the same structure.
 
---
 
## Wrong pairs or missing interactions
 
- Make sure you passed the correct `ToolType`. Mismatched tool types can cause a grammar mismatch and silently produce incomplete structures or throw `ParseException`.
- Check `WARN`-level log output: skipped pairs are always reported with a reason. See [[Logging]] for how to enable `WARN` output.
---
 
## Numbers don't match expected output
 
Positions in the `Pair` model are **zero-based**. The BPSEQ output is **1-based** (the exporter adds 1 when printing). If you read positions from `Pair.getPos1()` / `getPos2()` directly, add 1 to compare with BPSEQ output.
 
With a reference, the index of every output is the position of the residue in the full sequence of the reference chain, so it can differ from the residue numbers of the tool output. In the JSON document, the `residues` table gives for every `position` the `authSeqId` (the author number) and the `labelSeqId`.
 
**See also:** [[FAQ]] · [[Known Limitations]]
 
---
 
← [[Advanced Usage]] | [[Home]] →
 
