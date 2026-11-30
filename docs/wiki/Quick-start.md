# Quick Start
 
## Parse a file with explicit tool type
 
```java
import it.unicam.cs.bdslab.rna2dunifier.OutputFormat;
import it.unicam.cs.bdslab.rna2dunifier.RnaUnifier;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
 
import java.io.File;
 
public class Example {
    public static void main(String[] args) throws Exception {
        RnaUnifier unifier = new RnaUnifier();
 
        File inputFile = new File("path/to/barnaba_output.out");
 
        // BPSEQE → extended BPSEQ (all 12 LW families)
        // BPSEQ  → canonical BPSEQ only (cWW)
        // JSON, RNAML → JSON and RNAML documents
        String result = unifier.process(inputFile, ToolType.BARNABA, OutputFormat.BPSEQE);
 
        System.out.println(result);
    }
}
```
 
---
 
## Parse a file with auto-detection
 
```java
RnaUnifier unifier = new RnaUnifier();
File inputFile = new File("path/to/rnaview_output.txt");
 
// Tool type is inferred automatically from file content
String result = unifier.process(inputFile, OutputFormat.BPSEQE);
System.out.println(result);
```
 
---
 
## Write the output directly to a file
 
```java
RnaUnifier unifier = new RnaUnifier();
File inputFile  = new File("path/to/fr3d_output.json");
File outputFile = new File("path/to/output.bpseq");
 
unifier.processToFile(inputFile, ToolType.FR3D, outputFile, OutputFormat.BPSEQE);
```
 
---
 
## Align the positions to a reference structure
 
Pass a PDB ID (the mmCIF file is downloaded from RCSB) or a local mmCIF / PDB file, and the author chain identifier of the chain of the reference. The index of the output is then the position of the residue in the full sequence of the reference chain:
 
```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("path/to/4PLX_B.out");
 
// Reference downloaded from RCSB
String bpseq = unifier.process(toolOutput, ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "B");
 
// Local reference file
String json = unifier.processLocal(toolOutput, ToolType.BPNET, OutputFormat.JSON, new File("path/to/4PLX.cif"), "B");
```
 
See [[Core API]] for all the overloads and [[Output Formats]] for the result.
 
**See also:** [[Examples]]
 
---
 
← [[Getting Started]] | Next: [[Core API]] →
