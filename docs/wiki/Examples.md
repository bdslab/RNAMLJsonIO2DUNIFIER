# Examples
 
Complete recipes, each with the code and the output that it really produces. All the input files are in the repository: the outputs of the tools in `src/test/resources/rna-output/` and the reference structures (mmCIF and PDB) in `src/test/resources/mmcif/`. The paths are relative to the root of the repository, and the code omits the imports (the classes of `it.unicam.cs.bdslab.rna2dunifier` and its sub-packages, and `java.io`). Some output is shortened with `...`.
 
---
 
## 1. The seven tools, with automatic detection
 
Every sample is read without telling the library which tool wrote it. The first column is the file, the second the tool that `ParserFactory.detectTool` recognises, the third the number of rows of the canonical BPSEQ. The rows differ because every tool numbers the residues in its own way (see [[Numbering and Identifiers]]).
 
```java
RnaUnifier unifier = new RnaUnifier();
String dir = "src/test/resources/rna-output/";
String[] files = {
    "fr3d/4PLX_B_B_basepair.json", "rnaview/4PLX_A.pdb.out", "rnapolis/4PLX_B.3db", "mc-annotate/txt/4PLX_B.txt",
    "barnaba/4PLX_B.pdb.ANNOTATE.pairing.out", "bpnet/4PLX_B.4PLX_B.out", "x3dna-dssr/4PLX_B_dssr.json"
};
for (String name : files) {
    File file = new File(dir + name);
    ToolType detected;
    try (BufferedInputStream in = new BufferedInputStream(new FileInputStream(file))) {
        detected = ParserFactory.detectTool(in);
    }
    String bpseq = unifier.process(file, OutputFormat.BPSEQ);   // the tool is detected again inside
    System.out.printf("%-42s %-10s %d rows%n", name, detected, bpseq.lines().count());
}
```
 
```
fr3d/4PLX_B_B_basepair.json                FR3D       53 rows
rnaview/4PLX_A.pdb.out                     RNAVIEW    76 rows
rnapolis/4PLX_B.3db                        RNAPOLIS   73 rows
mc-annotate/txt/4PLX_B.txt                 MCANNOTATE 73 rows
barnaba/4PLX_B.pdb.ANNOTATE.pairing.out    BARNABA    71 rows
bpnet/4PLX_B.4PLX_B.out                    BPNET      73 rows
x3dna-dssr/4PLX_B_dssr.json                X3DNA      64 rows
```
 
---
 
## 2. A local reference, in three formats
 
bpnet output for chain B of 4PLX, aligned to the local mmCIF file `4PLX.cif` (see [[Reference Sequence]]). The BPSEQ has 76 rows, one for every position of the chain, while the output of the tool alone has 73.
 
```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
 
for (OutputFormat format : new OutputFormat[] {OutputFormat.BPSEQ, OutputFormat.JSON, OutputFormat.RNAML}) {
    String result = unifier.processLocal(toolOutput, ToolType.BPNET, format, reference, "B");
    System.out.println("--- " + format + " (" + result.lines().count() + " lines)");
    result.lines().limit(format == OutputFormat.BPSEQ ? 3 : 6).forEach(System.out::println);
}
```
 
```
--- BPSEQ (76 lines)
1 G 0
2 G 54
3 A 0
--- JSON (962 lines)
{
  "schemaVersion": "0.4.0",
  "structure": {
    "pdbId": null,
    "sequence": "GGAAGGUUUUUCUUUUCCUGAGGCGAAAGUCUCAGGUUUUGCUUUUUGGCCUUUCUUAAAAAAAAAAAAAGCAAAA",
    "header": { },
--- RNAML (538 lines)
<?xml version="1.0"?>
<!DOCTYPE rnaml SYSTEM "rnaml.dtd">
<rnaml version="1.1">
  <molecule analysis-ids="an1" id="mol1">
    <sequence>
      <numbering-system id="num1" used-in-file="true">
```
 
---
 
## 3. Writing to a file
 
`processToFile` writes the result of a method without a reference. With a reference, `processToFileLocal` (a local reference file) and `processToFile` with a PDB ID (see section 6) write the result of `processLocal` and `process`. The file is written in UTF-8 and an existing file is overwritten; if the call fails, the file is not created or changed. Without a reference:
 
```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("src/test/resources/rna-output/mc-annotate/txt/1YMO_A.txt");
File output = File.createTempFile("1YMO_A", ".bpseqe");
 
unifier.processToFile(toolOutput, ToolType.MCANNOTATE, output, OutputFormat.BPSEQE);
System.out.println(output.length() + " bytes written");
Files.readAllLines(output.toPath()).stream().limit(4).forEach(System.out::println);
output.delete();
```
 
```
2592 bytes written
id nt cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS
1  G  29  0   0   0   0   0   0   0   0   0   0   0
2  G  28  0   0   0   0   0   0   0   0   0   0   0
3  G  27  0   0   0   0   0   0   0   0   0   0   0
```

With a local reference, bpnet output for chain B of 4PLX:

```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
File output = File.createTempFile("4PLX_B", ".bpseq");

unifier.processToFileLocal(toolOutput, ToolType.BPNET, output, OutputFormat.BPSEQ, reference, "B");
System.out.println(Files.readAllLines(output.toPath()).size() + " rows written");
Files.readAllLines(output.toPath()).stream().limit(3).forEach(System.out::println);
output.delete();
```

```
76 rows written
1 G 0
2 G 54
3 A 0
```
 
---
 
## 4. Reading the interactions
 
`parseLocal` returns the enriched model. The first five pairs of the Watson-Crick family, with the position of each residue and its name and author number (see [[Enriched Model]]):
 
```java
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
EnrichedRNASecondaryStructure model = new RnaUnifier().parseLocal(toolOutput, ToolType.BPNET, reference, "B");
 
Map<ResidueId, Integer> positionOf = new IdentityHashMap<>();
model.getResidueByPosition().forEach((zeroBased, id) -> positionOf.put(id, zeroBased + 1));
 
List<BasePairInteraction> pairs = new ArrayList<>(model.getBasePairInteractions());
pairs.sort(Comparator.comparingInt((BasePairInteraction p) -> positionOf.get(p.getFirstResidue()))
    .thenComparingInt(p -> positionOf.get(p.getSecondResidue())));
 
int count = 0;
for (BasePairInteraction pair : pairs) {
    if (pair.getNormalizedFamily() != BondType.LEONTIS_WESTHOF_cWW) {
        continue;
    }
    System.out.println(positionOf.get(pair.getFirstResidue()) + " - " + positionOf.get(pair.getSecondResidue())
        + "  (" + pair.getFirstResidue().getResidueName() + ":" + pair.getFirstResidue().getAuthSeqId()
        + " - " + pair.getSecondResidue().getResidueName() + ":" + pair.getSecondResidue().getAuthSeqId() + ")");
    if (++count == 5) {
        break;
    }
}
```
 
```
2 - 54  (G:2 - U:54)
4 - 52  (A:4 - U:52)
5 - 51  (G:5 - C:51)
6 - 50  (G:6 - C:50)
17 - 36  (C:17 - G:36)
```
 
---
 
## 5. An `InputStream` and a reference
 
The tool output can be a stream. Here the tool is not given, so it is detected from the stream:
 
```java
RnaUnifier unifier = new RnaUnifier();
File reference = new File("src/test/resources/mmcif/4PLX.cif");
 
try (InputStream in = new FileInputStream("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out")) {
    // the tool is not given: it is detected from the stream
    String bpseq = unifier.processLocal(in, OutputFormat.BPSEQ, reference, "B");
    System.out.println(bpseq.lines().count() + " rows");
    bpseq.lines().limit(3).forEach(System.out::println);
}
```
 
```
76 rows
1 G 0
2 G 54
3 A 0
```
 
---
 
## 6. Working offline with a PDB ID
 
The methods that take a PDB ID download the mmCIF file. Give the facade your own `CifDownloader` to avoid the network: it must return a temporary `.cif` file for the PDB ID, and the library deletes it after use.
 
```java
// a downloader that does not use the network: it copies a local file into a temporary one
CifDownloader offline = pdbId -> {
    File copy = File.createTempFile("reference-" + pdbId, ".cif");
    Files.copy(Path.of("src/test/resources/mmcif/4PLX.cif"), copy.toPath(), StandardCopyOption.REPLACE_EXISTING);
    return copy;   // RnaUnifier deletes it after use
};
RnaUnifier unifier = new RnaUnifier(new BpseqExporter(), offline);
 
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
String bpseq = unifier.process(toolOutput, ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "B");
System.out.println(bpseq.lines().count() + " rows");
```
 
```
76 rows
```

The same call with `processToFile` writes the result to a file (the `unifier` and the `toolOutput` are the ones above):

```java
File output = File.createTempFile("4PLX_B", ".json");
unifier.processToFile(toolOutput, ToolType.BPNET, output, OutputFormat.JSON, "4PLX", "B");
JsonNode document = new ObjectMapper().readTree(output);
System.out.println(document.get("residues").size() + " residues, labelAsymId " + document.get("structure").get("labelAsymId"));
output.delete();
```

```
76 residues, labelAsymId "B"
```
 
---
 
## 7. Configuring the log
 
The call below writes a few lines of log, and the result depends only on the `logback.xml` on the classpath:
 
```java
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
 
// the log written by this call depends only on the logback.xml found on the classpath
String bpseq = new RnaUnifier().processLocal(toolOutput, ToolType.BPNET, OutputFormat.BPSEQ, reference, "B");
System.out.println(bpseq.lines().count() + " rows");
```
 
With this `logback.xml` (BioJava at `WARN`, the library at `INFO`):
 
```xml
<configuration>
    <appender name="CONSOLE" class="ch.qos.logback.core.ConsoleAppender">
        <encoder>
            <pattern>%-5level %logger{36} - %msg%n</pattern>
        </encoder>
    </appender>
    <logger name="org.biojava" level="WARN"/>
    <logger name="it.unicam.cs.bdslab.rna2dunifier" level="INFO"/>
    <root level="WARN">
        <appender-ref ref="CONSOLE"/>
    </root>
</configuration>
```
 
the output is:
 
```
INFO  i.u.c.b.r.l.b.BpnetParserCustomListener - Finished bpnet file: sequence length = 73, total pairs = 33
INFO  i.u.c.b.r.r.ReferenceReindexer - Reindexed BPNET on chain B: 33 pairs in, 33 kept, 0 discarded
76 rows
```
 
Without any `logback.xml`, the same call writes 658 lines of log, 643 of them from `org.biojava`. See [[Logging]].
 
---
 
## See also
 
[[Quick Start]] · [[Core API]] · [[Advanced Usage]] · [[FAQ]]
 
---
 
← [[Home]]
