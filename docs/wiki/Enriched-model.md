# Enriched Model
 
`EnrichedRNASecondaryStructure` is the model that the JSON and RNAML exporters write and that `parse` and `parseLocal` return. It wraps the `ExtendedRNASecondaryStructure` that the parsers produce and adds the interactions, the identity of the residues and the provenance of the analysis. All its classes are immutable and are in the package `it.unicam.cs.bdslab.rna2dunifier.models`.
 
---
 
## The classes
 
| Class | Content |
|-------|---------|
| `EnrichedRNASecondaryStructure` | The whole analysis (see below) |
| `Interaction` | Abstract base of the interactions; `getProvenance()` |
| `BasePairInteraction` | A base pair: `getFirstResidue()`, `getSecondResidue()`, `getNormalizedFamily()` (a `BondType`), `getCisTransOrientation()`, `getFirstEdge()`, `getSecondEdge()`, `getStrandOrientation()`, `getSaengerClassification()` |
| `StackingInteraction` | A stacking: `getFirstResidue()`, `getSecondResidue()`, `getTopology()` |
| `BaseTripleInteraction` | A base triple: `getResidues()` (three `ResidueId`), `isConfirmedByTool()`, `isDerivedFromPairs()` |
| `ResidueId` | The identity of a residue (see below) |
| `AnalysisProvenance` | `getToolName()`, `getToolVersion()` (`null` if the tool gives none), `getExecutionDate()` (ISO-8601) |
 
### `ResidueId`
 
Every field is optional: a getter returns `null` when the information is not available.
 
| Getter | Meaning |
|--------|---------|
| `getPdbId()` | The structure identifier that the tool reports |
| `getModelId()` | The model number: `1` without a reference; the `modelNumber` of the reference with one |
| `getAuthAsymId()` | The author chain |
| `getAuthSeqId()` | The author number; `null` for a residue of the reference without coordinates |
| `getInsertionCode()` | The insertion code; `null` when the residue has none or the tool does not report it |
| `getResidueName()` | The residue name |
| `getLabelAsymId()` | The label chain, from an mmCIF reference |
| `getLabelSeqId()` | The position in the full sequence, from an mmCIF reference with the full sequence |
 
### `EnrichedRNASecondaryStructure`
 
| Method | Returns |
|--------|---------|
| `getSource()` | The `ExtendedRNASecondaryStructure` (sequence, pairs, header) that was enriched |
| `getBasePairInteractions()` | The base pairs |
| `getStackingInteractions()` | The stackings |
| `getBaseTripleInteractions()` | The base triples, derived from the pairs |
| `getResidueByPosition()` | A sorted map from the **zero-based** position to the `ResidueId`, **only for the residues that take part in an interaction** |
| `getReferenceResidues()` | With a reference: the same kind of map for **every** position of the reference chain, including the residues without coordinates; **empty** without a reference |
| `getProvenance()` | The `AnalysisProvenance` of the document |
 
The keys of both maps are zero-based: add 1 to obtain the position of the BPSEQ and JSON outputs.
 
---
 
## What `parse` and `parseLocal` return
 
`parse` (reference downloaded for a PDB ID) and `parseLocal` (local reference) return this model, with the positions of the reference, before any export. Without a reference you can obtain the model with a parser and `RnaModelEnricher.enrich(structure, toolType)`.
 
```java
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
EnrichedRNASecondaryStructure model = new RnaUnifier().parseLocal(toolOutput, ToolType.BPNET, reference, "B");
 
System.out.println("tool: " + model.getProvenance().getToolName());
System.out.println("base pairs: " + model.getBasePairInteractions().size()
    + ", stackings: " + model.getStackingInteractions().size()
    + ", base triples: " + model.getBaseTripleInteractions().size());
System.out.println("residues with interactions: " + model.getResidueByPosition().size()
    + ", residues of the reference: " + model.getReferenceResidues().size());
 
// the interactions keep the ResidueId objects, not the positions: invert the map by identity
Map<ResidueId, Integer> positionOf = new IdentityHashMap<>();
model.getResidueByPosition().forEach((zeroBased, id) -> positionOf.put(id, zeroBased + 1));
 
// the list is not sorted: take the pairs in the order of their positions
List<BasePairInteraction> pairs = new ArrayList<>(model.getBasePairInteractions());
pairs.sort(Comparator.comparingInt((BasePairInteraction p) -> positionOf.get(p.getFirstResidue()))
    .thenComparingInt(p -> positionOf.get(p.getSecondResidue())));
for (BasePairInteraction pair : pairs.subList(0, 4)) {
    ResidueId first = pair.getFirstResidue(), second = pair.getSecondResidue();
    System.out.println(pair.getNormalizedFamily().getInfo()
        + "  position " + positionOf.get(first) + " (" + first.getResidueName() + ":" + first.getAuthSeqId() + ")"
        + " - position " + positionOf.get(second) + " (" + second.getResidueName() + ":" + second.getAuthSeqId() + ")");
}
 
// residues of the reference that have no coordinates
model.getReferenceResidues().forEach((zeroBased, id) -> {
    if (id.getAuthSeqId() == null) {
        System.out.println("position " + (zeroBased + 1) + ": " + id.getResidueName() + ", no author number, labelSeqId " + id.getLabelSeqId());
    }
});
```
 
```
tool: BPNET
base pairs: 33, stackings: 0, base triples: 11
residues with interactions: 55, residues of the reference: 76
cWW  position 2 (G:2) - position 54 (U:54)
cWW  position 4 (A:4) - position 52 (U:52)
cWW  position 5 (G:5) - position 51 (C:51)
cWW  position 6 (G:6) - position 50 (C:50)
position 56: U, no author number, labelSeqId 56
position 57: U, no author number, labelSeqId 57
position 58: A, no author number, labelSeqId 58
```
 
---
 
## Comparing residues: no `equals`
 
`ResidueId` does not define `equals()` or `hashCode()`: two instances with the same values are **different objects**. The library guarantees that every interaction that refers to a position uses **the same instance** that `getResidueByPosition()` holds for that position (and `getReferenceResidues()` holds the same instance for the positions with interactions). Therefore:
 
- to find the position of the residue of an interaction, invert the map **by identity** (an `IdentityHashMap`), as the snippet above does;
- to compare residues that you build yourself, or that come from different models, compare the fields (chain, author number and insertion code).
 
```java
ResidueId a = new ResidueId.Builder().setAuthAsymId("B").setAuthSeqId(14).setResidueName("U").build();
ResidueId b = new ResidueId.Builder().setAuthAsymId("B").setAuthSeqId(14).setResidueName("U").build();
 
System.out.println("a.equals(b): " + a.equals(b));   // identity, not value
boolean sameResidue = Objects.equals(a.getAuthAsymId(), b.getAuthAsymId())
    && Objects.equals(a.getAuthSeqId(), b.getAuthSeqId())
    && Objects.equals(a.getInsertionCode(), b.getInsertionCode());
System.out.println("same chain, number and insertion code: " + sameResidue);
```
 
```
a.equals(b): false
same chain, number and insertion code: true
```
 
---
 
## Exporting by hand
 
The exporters can be used directly on the model. `JsonExporter` and `RnamlExporter` take the enriched model; `BpseqExporter` takes the structure that the model wraps (`getSource()`):
 
```java
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
EnrichedRNASecondaryStructure model = new RnaUnifier().parseLocal(toolOutput, ToolType.BPNET, reference, "B");
 
String json = new JsonExporter().export(model);
String rnaml = new RnamlExporter().export(model);
// the BPSEQ exporter works on the structure that the enriched model wraps
String bpseqe = new BpseqExporter().printExtendedBPSEQ(model.getSource());
 
System.out.println("JSON:   " + json.lines().count() + " lines");
System.out.println("RNAML:  " + rnaml.lines().count() + " lines");
System.out.println("BPSEQE: " + bpseqe.lines().count() + " lines (header + 76 positions)");
bpseqe.lines().limit(3).forEach(System.out::println);
```
 
```
JSON:   962 lines
RNAML:  538 lines
BPSEQE: 77 lines (header + 76 positions)
id nt cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS
1  G  0   0   0   0   0   0   0   0   0   0   0   0
2  G  54  0   0   0   0   0   0   0   0   0   0   0
```
 
---
 
## See also
 
[[Core API]] · [[Examples]] · [[JSON Export]] · [[RNAML Export]] · [[Reference Sequence]]
 
---
 
← [[Home]]
