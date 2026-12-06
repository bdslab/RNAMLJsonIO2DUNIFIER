# RNAML Export
 
`OutputFormat.RNAML` produces an RNAML document (RNAML version 1.1, the only one that the DTD allows), written following the mapping version **0.3.0**. It contains the molecule with its sequence and numbering, the base pairs, the stackings and the provenance of the analysis.
 
```java
String rnaml = unifier.process(inputFile, ToolType.MCANNOTATE, OutputFormat.RNAML);
```
 
---
 
## Structure of the document
 
| Element | Content |
|---------|---------|
| `rnaml` | The root, `version="1.1"` |
| `molecule` | One molecule for the whole document, linked to the analysis with `analysis-ids` |
| `sequence/numbering-system` | One numbering system, `used-in-file="true"`, with a `numbering-table` of the integers `1 2 ... N` |
| `sequence/seq-data` | The sequence, without line breaks |
| `sequence/seq-annotation/modification` | One entry for each residue with a name other than `A`, `C`, `G`, `U` that takes part in an interaction (`modified-type` is the residue name) |
| `structure/model/str-annotation` | The `base-pair` and `base-stack` elements |
| `base-id` | `base-id/position` is the position of the residue, the same number as in the BPSEQ and JSON outputs |
| `analysis` | `prog-name`, `prog-version` (only if the tool reports it) and the `date` of the execution |
 
A `base-pair` has the two residues (`base-id-5p` is the one with the lower position, `base-id-3p` the one with the higher position), the edges of each residue, `bond-orientation` (`c` or `t`) and, when the tool reports it, `strand-orientation`. The Leontis-Westhof family is not written: it can be rebuilt from the two edges and `bond-orientation`. A value that is not reported is not written (there is no `null` in XML).
 
A real document, for mc-annotate and chain B of 4PLX with the local reference (positions 56-58 have no coordinates; the parts that are left out are marked with `...`). The `base-pair` has a `strand-orientation` because mc-annotate reports it:
 
```java
File toolOutput = new File("src/test/resources/rna-output/mc-annotate/txt/4PLX_B.txt");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
String rnaml = new RnaUnifier().processLocal(toolOutput, ToolType.MCANNOTATE, OutputFormat.RNAML, reference, "B");
 
// print `count` lines from the first line that contains `marker`
List<String> lines = rnaml.lines().toList();
BiConsumer<String, Integer> show = (marker, count) -> {
    int start = IntStream.range(0, lines.size()).filter(i -> lines.get(i).contains(marker)).findFirst().orElseThrow();
    lines.subList(start, Math.min(lines.size(), start + count)).forEach(System.out::println);
    System.out.println("...");
};
show.accept("<numbering-system", 3);
show.accept("<seq-data>", 1);
show.accept("<base-pair>", 18);
show.accept("<base-stack>", 12);
show.accept("<analysis", 10);
```
 
```
      <numbering-system id="num1" used-in-file="true">
        <numbering-table length="76">1 2 3 4 5 6 7 8 9 10
11 12 13 14 15 16 17 18 19 20
...
      <seq-data>GGAAGGUUUUUCUUUUCCUGAGGCGAAAGUCUCAGGUUUUGCUUUUUGGCCUUUCUUAAAAAAAAAAAAAGCAAAA</seq-data>
...
          <base-pair>
            <base-id-5p>
              <base-id>
                <position>2</position>
              </base-id>
            </base-id-5p>
            <base-id-3p>
              <base-id>
                <position>54</position>
              </base-id>
            </base-id-3p>
            <edge-5p>W</edge-5p>
            <edge-3p>W</edge-3p>
            <bond-orientation>c</bond-orientation>
            <strand-orientation>antiparallel</strand-orientation>
          </base-pair>
          <base-pair>
            <base-id-5p>
...
          <base-stack>
            <base-id>
              <position>2</position>
            </base-id>
            <base-id>
              <position>3</position>
            </base-id>
          </base-stack>
          <base-stack>
            <base-id>
              <position>3</position>
            </base-id>
...
  <analysis id="an1">
    <program>
      <prog-name>MCANNOTATE</prog-name>
    </program>
    <date>
      <day>30</day>
      <month>11</month>
      <year>2026</year>
    </date>
  </analysis>
...
```
 
A residue with a name other than `A`, `C`, `G`, `U` that takes part in an interaction gets a `modification` entry. For bpnet and the same chain, residue `A23` is at position 76:
 
```java
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
String rnaml = new RnaUnifier().processLocal(toolOutput, ToolType.BPNET, OutputFormat.RNAML, reference, "B");
 
// bpnet writes the residue names of the file: A23 is a modified residue that takes part in a pair
List<String> lines = rnaml.lines().toList();
int start = lines.indexOf("        <modification>");
lines.subList(start, start + 6).forEach(System.out::println);
```
 
```
        <modification>
          <base-id>
            <position>76</position>
          </base-id>
          <modified-type>A23</modified-type>
        </modification>
```
 
The numbering table is always `1 2 ... N`, where N is the number of positions: with a reference, the positions of the full sequence of the chain (76 here); without one, the length of the sequence of the tool, or the highest position used by an interaction.
 
---
 
## Numbering and unmodelled residues
 
- The **author number and the insertion code are not exported** to RNAML: the numbering table contains the positions, never the author numbers. The author numbers and the insertion codes are available in the JSON document.
- A residue without coordinates keeps its position in the numbering table and its letter in `seq-data`. **There is no marker for it** in RNAML.
- Without the sequence of the tool, the letter of each position is the one of `residueName` if it is `A`, `C`, `G` or `U`, otherwise `N` (also for a position that no interaction uses). With a reference the sequence is the one of the reference.
 
---
 
## What is not exported
 
| Information | Where to find it |
|-------------|------------------|
| Base triples | Only in the JSON document |
| Author numbers and insertion codes | JSON (`residues`) |
| Author and label chain identifiers | JSON (`structure`) |
| Saenger classification | JSON (`basePairs`) |
| Stacking topology | JSON (`stackings`) |
| The `header` information of the tool | JSON (`structure.header`) |
| The Leontis-Westhof family | It is rebuilt from the edges and the orientation |
 
The RNAML elements for helices, pseudoknots, loops, 3D coordinates and constraints are not written.
 
The inspection of the mc-annotate document with the standard XML parser of Java:
 
```java
RnaUnifier unifier = new RnaUnifier();
File toolOutput = new File("src/test/resources/rna-output/mc-annotate/txt/4PLX_B.txt");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
 
String rnaml = unifier.processLocal(toolOutput, ToolType.MCANNOTATE, OutputFormat.RNAML, reference, "B");
 
var builder = DocumentBuilderFactory.newInstance();
builder.setFeature("http://apache.org/xml/features/nonvalidating/load-external-dtd", false);   // do not fetch rnaml.dtd
Document xml = builder.newDocumentBuilder().parse(new ByteArrayInputStream(rnaml.getBytes("UTF-8")));
System.out.println("numbering-table length: " + ((Element) xml.getElementsByTagName("numbering-table").item(0)).getAttribute("length"));
System.out.println("seq-data: " + xml.getElementsByTagName("seq-data").item(0).getTextContent().length() + " characters");
System.out.println("base-pair elements: " + xml.getElementsByTagName("base-pair").getLength()
    + ", base-stack elements: " + xml.getElementsByTagName("base-stack").getLength()
    + ", base-triple elements: " + xml.getElementsByTagName("base-triple").getLength());
NodeList modified = xml.getElementsByTagName("modified-type");
for (int i = 0; i < modified.getLength(); i++) {
    System.out.println("modification: " + modified.item(i).getTextContent());
}
Element analysis = (Element) xml.getElementsByTagName("analysis").item(0);
System.out.println("analysis: " + analysis.getElementsByTagName("prog-name").item(0).getTextContent());
```
 
```
numbering-table length: 76
seq-data: 76 characters
base-pair elements: 37, base-stack elements: 51, base-triple elements: 0
analysis: MCANNOTATE
```
 
---
 
## Validation
 
The document is checked by the tests of the repository for well-formedness and for the main rules of the DTD (cardinality, order of the children, `ID` attributes). The files have **not** been validated with an external DTD validator: the declared DTD (`rnaml.dtd`) is not distributed with the library, so the XML parser above is told not to load it. If you validate the documents yourself, put a copy of the DTD where the parser can resolve it.
 
---
 
## Where to find the specification
 
In the repository, in the folder `docs/design/rnaml-export/`:
 
- `rnaml-mapping-spec.md`: the mapping field by field, with the transcription of the DTD;
- `examples/`: documents produced by the library (`1YMO_A.mcannotate.example.rnaml.xml` and `1YMO_A.x3dna.example.rnaml.xml`).
 
---
 
## See also
 
[[Output Formats]] · [[JSON Export]] · [[Reference Sequence]]
 
---
 
← [[Home]]
