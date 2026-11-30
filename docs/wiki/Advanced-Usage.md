# Advanced Usage
 
## Processing an InputStream Directly
 
Useful when the input comes from a network connection, a ZIP entry, or any source that is not a plain file:
 
```java
InputStream rawStream = mySource.openStream();
BufferedInputStream bis = new BufferedInputStream(rawStream);
 
RnaUnifier unifier = new RnaUnifier();
String result = unifier.process(bis, ToolType.FR3D, OutputFormat.BPSEQE);
```
 
---
 
## Using a Reference Structure
 
When the tool output uses a numbering that is not the one of the full chain, give a reference and get the positions of the reference sequence. The reference can be downloaded from RCSB or be a local file, and the methods that return a model (`parse`, `parseLocal`) let you inspect the result before any export:
 
```java
RnaUnifier unifier = new RnaUnifier();
 
// Local mmCIF or PDB file, chain B, model 1
EnrichedRNASecondaryStructure model = unifier.parseLocal(
    new File("4PLX_B.out"), ToolType.BPNET, new File("4PLX.cif"), "B");
 
// The author number of the first residue of every base pair
model.getBasePairInteractions().forEach(bp ->
    System.out.println(bp.getFirstResidue().getAuthSeqId()));
 
// The same, selecting the second model of the reference
String json = unifier.processLocal(
    new File("4PLX_B.out"), ToolType.BPNET, OutputFormat.JSON, new File("4PLX.cif"), "B", 2);
```
 
To avoid the network in tests, give the facade your own `CifDownloader`, which returns a local file for a PDB ID (the facade deletes it after use):
 
```java
CifDownloader downloader = pdbId -> File.createTempFile("reference", ".cif"); // copy a fixture into it
RnaUnifier unifier = new RnaUnifier(new BpseqExporter(), downloader);
```
 
---
 
## Building a Structure Programmatically
 
You can construct an `ExtendedRNASecondaryStructure` by hand without going through a parser — useful for testing or for integrating with other data sources:
 
```java
ExtendedRNASecondaryStructure structure =
    new ExtendedRNASecondaryStructure.Builder()
        .setSequence("GCAUGC")
        .addPair(new Pair(0, 5, "G", "C", BondType.LEONTIS_WESTHOF_cWW))
        .addPair(new Pair(1, 4, "C", "G", BondType.LEONTIS_WESTHOF_cWW))
        .addPair(new Pair(0, 3, "G", "U", BondType.LEONTIS_WESTHOF_tWH))
        .addHeaderInfo("Source", "manual")
        .build();
 
BpseqExporter exporter = new BpseqExporter();
System.out.println(exporter.printExtendedBPSEQ(structure));
```
 
---
 
## Inspecting Pairs After Parsing
 
After parsing, you can iterate over all pairs and filter by type:
 
```java
RnaStructureParser parser = ParserFactory.getParser(ToolType.RNAPOLIS);
ExtendedRNASecondaryStructure structure;
try (InputStream is = new FileInputStream("input.txt")) {
    structure = parser.parse(is);
}
 
// All canonical pairs
structure.getCanonical().forEach(p ->
    System.out.println((p.getPos1() + 1) + " → " + (p.getPos2() + 1))
);
 
// All cHS pairs
structure.getPairs().stream()
    .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cHS)
    .forEach(System.out::println);
```
 
---
 
## Custom Exporter
 
If you need a different BPSEQ output, extend `BpseqExporter` and inject your implementation:
 
```java
public class MyExporter extends BpseqExporter {
    @Override
    public String printExtendedBPSEQ(ExtendedRNASecondaryStructure s) {
        // your custom logic
        return super.printExtendedBPSEQ(s);
    }
}
 
RnaUnifier unifier = new RnaUnifier(new MyExporter());
```
 
The custom exporter is used for `OutputFormat.BPSEQ` and `OutputFormat.BPSEQE`; `OutputFormat.JSON` and `OutputFormat.RNAML` always use `JsonExporter` and `RnamlExporter`.
 
---
 
← [[Running Tests]] | Next: [[Troubleshooting]] →
 
