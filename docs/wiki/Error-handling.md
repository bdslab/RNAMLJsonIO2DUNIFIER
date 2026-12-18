# Error Handling
 
All parsing methods declare `IOException` and `ParseException`. The auto-detecting overloads additionally throw `IllegalArgumentException` when the format cannot be identified. The methods with a reference also throw `IllegalArgumentException` for an invalid argument (see below), and every method throws `NullPointerException` for a `null` argument (before anything is read).
 
```java
try {
    String result = unifier.process(inputFile, OutputFormat.BPSEQE);
} catch (IOException e) {
    // File could not be read (or, with a reference, it could not be read or downloaded)
    System.err.println("I/O error: " + e.getMessage());
} catch (java.text.ParseException e) {
    // File was readable but content did not match the expected grammar
    System.err.println("Parse error at offset " + e.getErrorOffset() + ": " + e.getMessage());
} catch (IllegalArgumentException e) {
    // Auto-detection failed — the format was not recognised
    System.err.println("Unknown format: " + e.getMessage());
}
```
 
---
 
## Common Causes of `ParseException`
 
- The file is in a valid format for tool A but you passed `ToolType.B`.
- The file is truncated or corrupted.
- The tool version produced output with a minor format variation not covered by the grammar.
- The input is empty or has only blank characters: the message is `line 1:0 the input is empty or has only blank characters`.
- A lexical or syntax error: the message is `line L:C <description>` of the first error, the error offset of the exception is the column `C`, and no partial result is returned.
- A number that is out of the range of `int`.
- An FR3D text file with more than one chain or more than one model. The message gives the line and the column of the first residue of the second chain or model and lists the models and the chains of the file. It is thrown when the file is read, before the alignment to a reference.
- A Barnaba file with an inconsistent residue map (a malformed `# residue-map` line, an index that appears twice, or a residue index with no entry).
- An mc-annotate file that lists the same residue (chain, number and insertion code together) twice in the `Residue conformations` section. The message is `line L:C the residue 'A5' appears twice in the residue list`, with the line and the column of the second occurrence.
 
## Common Causes of `IllegalArgumentException` (auto-detection)
 
- The file is empty or too small (fewer than a few lines).
- The format is entirely custom or not one of the seven supported tools.
 
## Common Causes of `IllegalArgumentException` (reference)
 
- `authChainId` is blank, or the chain is not in the reference (remember that it is the author chain identifier, `auth_asym_id`, of the reference).
- `modelNumber` is below 1, or the model is not in the reference.
- The PDB ID is not valid (it must be four characters: a digit followed by three letters or digits).
- The type of the reference file is unknown (use a `.cif`, `.pdb` or `.ent` file).
- (RNApolis) the length of the sequence in the tool output does not match the reference chain.
 
## Common Causes of `IOException` (reference)
 
- The reference file cannot be read.
- The mmCIF file of a PDB ID cannot be downloaded from RCSB (for instance, there is no network access).
 
---
 
← [[Logging]] | Next: [[Running Tests]] →
 
