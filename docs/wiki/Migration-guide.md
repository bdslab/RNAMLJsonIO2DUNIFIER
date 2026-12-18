# Migration Guide
 
This page is for code written for the first version of the API, in which the output was chosen with a `boolean`. The methods with a `boolean` have been replaced and the code needs a small change. The behaviour of some outputs changed too.
 
---
 
## Methods
 
| Before | Now |
|--------|-----|
| `process(File, ToolType, boolean)` | `process(File, ToolType, OutputFormat)` |
| `process(File, boolean)` | `process(File, OutputFormat)` |
| `process(InputStream, ToolType, boolean)` | `process(InputStream, ToolType, OutputFormat)` |
| `process(InputStream, boolean)` | `process(InputStream, OutputFormat)` |
| `processToFile(File, ToolType, File, boolean)` | `processToFile(File, ToolType, File, OutputFormat)` |
| `processToFile(File, File, boolean)` | `processToFile(File, File, OutputFormat)` |
 
The `boolean` becomes an `OutputFormat`:
 
| `boolean extended` | `OutputFormat` |
|--------------------|----------------|
| `true` (extended BPSEQ) | `OutputFormat.BPSEQE` |
| `false` (canonical BPSEQ) | `OutputFormat.BPSEQ` |
 
The overloads with a `boolean` do not exist any more, so the old calls do not compile: the compiler points to every place to change. A `null` format throws a `NullPointerException` before the file is read. The same call with the new type:
 
```java
RnaUnifier unifier = new RnaUnifier();
File input = new File("src/test/resources/rna-output/mc-annotate/txt/1YMO_A.txt");
 
String canonical = unifier.process(input, ToolType.MCANNOTATE, OutputFormat.BPSEQ);    // was: false
String extended = unifier.process(input, ToolType.MCANNOTATE, OutputFormat.BPSEQE);    // was: true
 
long paired = canonical.lines().filter(row -> !row.endsWith(" 0")).count();
System.out.println("canonical BPSEQ: " + canonical.lines().count() + " rows, " + paired + " of them paired");
canonical.lines().skip(5).limit(4).forEach(System.out::println);
System.out.println("extended BPSEQ:  " + extended.lines().count() + " lines (header + one row per position)");
```
 
```
canonical BPSEQ: 47 rows, 32 of them paired
6 G 24
7 U 0
8 U 0
9 U 0
extended BPSEQ:  48 lines (header + one row per position)
```
 
---
 
## New in the API
 
- `OutputFormat.JSON` and `OutputFormat.RNAML`, besides the two BPSEQ formats (see [[JSON Export]] and [[RNAML Export]]).
- The methods with a reference structure: `process` and `processToFile` with a PDB ID, `processLocal`, `processToFileLocal`, `parse` and `parseLocal` (see [[Reference Sequence]]).
- The enriched model returned by `parse` and `parseLocal` (see [[Enriched Model]]).
- A constructor that accepts a `CifDownloader`, to avoid the network in tests.
 
---
 
## Changes in the behaviour
 
| Area | Before | Now |
|------|--------|-----|
| Canonical BPSEQ, rows | Only the positions that have a canonical pair | One row for every position of the sequence; `0` when the position has no canonical partner |
| Canonical BPSEQ, a position in several pairs | The first pair found for the position | One partner per position: the pairs are stably sorted by their first position and a pair is kept only if neither position is already used; the discarded pair is reported with a `WARN` |
| Canonical pair | Only `cWW` | Only `cWW` (unchanged: `tWW` has never been canonical, even if some pages of the old wiki said so) |
| Extended BPSEQ | Header `id nt cWW ... tSS`, space-aligned columns | Unchanged |
| Sequence and letters | Sequence of the tool, `N` where it is unknown | The same without a reference. With a reference, the sequence of the reference chain; a modified nucleotide has the letter of the canonical sequence of the entity at its position or of its parent in `_pdbx_struct_mod_residue` when the mmCIF file says it, otherwise `N` (a PDB reference always gives `N`) |
| x3dna-DSSR identifiers | Only a name made of letters followed by the number (`G2`, `GTP1`) | Also names that start or contain digits (`2MG966`, `G7M527`) and the slash form (`A23/76`) |
| bpnet insertion code | - | The column of bpnet (always `?`) is not stored: the insertion code of the residue is `null` |
| Author number | - | FR3D, Barnaba and the other tools keep the number that the tool reports (`ResidueId.getAuthSeqId()`); see [[Numbering and Identifiers]] |
 
---
 
## New dependencies and log output
 
- The library now depends on BioJava 6.0.0 (to read the reference structures) and Jackson Databind 2.22.3 (JSON export), with their own dependencies: about 14 MB more in the runtime classpath (see [[Getting Started]]). The Log4j 2 modules that BioJava brings are excluded in the `pom.xml`.
- Reading a reference with BioJava writes hundreds of `DEBUG` lines when there is no `logback.xml`. Set `org.biojava` to `WARN` (see [[Logging]]).
 
---
 
## BioJava global state
 
BioJava keeps the provider of the chemical component definitions in a **static, global** setting, and its default provider downloads the definitions from RCSB while a structure is read. To read the reference offline, `ChainReferenceReader.read` does this, for every file:
 
1. it takes a static lock;
2. it saves the current provider and sets BioJava's `ReducedChemCompProvider`, which does not use the network;
3. it reads the file;
4. in a `finally` block, it restores the previous provider.
 
The lock serialises the calls of RNA2DUnifier, but the setting is global to the JVM: if other code of your application uses BioJava **at the same time**, it can see the reduced provider while a reference is being read. Avoid reading a reference concurrently with other BioJava work.
 
---
 
## See also
 
[[Core API]] · [[Output Formats]] · [[FAQ]]
 
---
 
← [[Home]]
