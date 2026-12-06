# Numbering and Identifiers
 
A residue can be numbered in three ways, and a chain can be named in two ways. This page explains each of them, where they appear in the outputs and what every tool reports.
 
---
 
## The three numberings
 
| Name | Meaning | mmCIF item |
|------|---------|------------|
| **Position** | The 1-based index of the residue in the output of RNA2DUnifier. Without a reference it is the numbering of the tool output; with a reference it is the position in the full sequence of the reference chain (see [[Reference Sequence]]) | `_entity_poly_seq.num` |
| **Author number** (`authSeqId`) with the **insertion code** | The residue number that the authors of the structure gave, as it appears in the PDB file. Insertion codes distinguish residues with the same number. It can have gaps, and it is not unique without the insertion code | `auth_seq_id`, `pdbx_PDB_ins_code` |
| **Label number** (`labelSeqId`) | The position of the residue in the full sequence of the entity, assigned by the PDB | `label_seq_id` (the same as `_entity_poly_seq.num`) |
 
## The two chain identifiers
 
| Name | Meaning | mmCIF item |
|------|---------|------------|
| **Author chain** (`authAsymId`) | The chain name that the authors gave; it is the chain name of a PDB file. It is the one to pass as `authChainId` | `auth_asym_id` |
| **Label chain** (`labelAsymId`) | The chain identifier assigned by the PDB, unique in the file. It can differ from the author chain: in 5LZA the author chain `a` is the label chain `A`, while the author chain `A` is a different molecule | `label_asym_id` |
 
---
 
## Where each one appears
 
| Output | Position | Author number and insertion code | Label number | Author chain | Label chain |
|--------|:--------:|:--------------------------------:|:------------:|:------------:|:-----------:|
| BPSEQ, extended BPSEQ | Row index | - | - | - | - |
| JSON | `residues[].position`, `firstResidue`, `secondResidue`, `baseTriples[].residues` | `residues[].authSeqId`, `residues[].insertionCode` | `residues[].labelSeqId` | `structure.authAsymId` | `structure.labelAsymId` |
| RNAML | `base-id/position` and the numbering table | - | - | - | - |
 
In the JSON document, `labelSeqId` and `labelAsymId` are filled only with an mmCIF reference (see [[Reference Sequence]] for the exact cases). With the full sequence, the label number is equal to the position.
 
---
 
## What the position is without a reference
 
Without a reference, the position is decided by each tool parser. The tables of this page come from the test files in `src/test/resources/rna-output/` of the repository (4PLX chain B, and chain A for RNAview, which has no sample for chain B).
 
| Tool | Position without a reference | Sequence |
|------|------------------------------|----------|
| FR3D | A dense rank among the residues that appear in the file, ordered by number and then by insertion code (JSON format: the pairs and the modified residues; text format: the residues of the pairs): residues that take part in no pair are not counted | Not reported |
| RNAview | The number that RNAview assigns to the residue in the first column of every pair (`1_29,`) | Not reported |
| RNApolis | The index in the sequence and in the dot-bracket strings | Reported |
| mc-annotate | The index of the residue in the `Residue conformations` section | Reported |
| Barnaba | The ordinal over the residues listed in the `# sequence` line; the residues that Barnaba skips are not counted | Reported (without the skipped residues) |
| bpnet | The serial number in the first column of the file | Reported |
| x3dna-DSSR | A dense rank among the residues that appear in the pairs, ordered by number and, with the same number, the one without insertion code first | Not reported |
 
The result of reading the seven samples of chain B of 4PLX. `positions` gives the lowest and the highest position used by a pair, and the last column the identity of the first residue of the pair with the lowest positions; every tool refers to its own positions:
 
```java
String dir = "src/test/resources/rna-output/";
Object[][] samples = {
    {ToolType.FR3D, dir + "fr3d/4PLX_B_B_basepair.json"},
    {ToolType.RNAVIEW, dir + "rnaview/4PLX_A.pdb.out"},
    {ToolType.RNAPOLIS, dir + "rnapolis/4PLX_B.3db"},
    {ToolType.MCANNOTATE, dir + "mc-annotate/txt/4PLX_B.txt"},
    {ToolType.BARNABA, dir + "barnaba/4PLX_B.pdb.ANNOTATE.pairing.out"},
    {ToolType.BPNET, dir + "bpnet/4PLX_B.4PLX_B.out"},
    {ToolType.X3DNA, dir + "x3dna-dssr/4PLX_B_dssr.json"},
};
for (Object[] sample : samples) {
    ToolType tool = (ToolType) sample[0];
    ExtendedRNASecondaryStructure structure;
    try (InputStream in = new FileInputStream((String) sample[1])) {
        structure = ParserFactory.getParser(tool).parse(in);
    }
    int lowest = Integer.MAX_VALUE, highest = 0;
    for (Pair pair : structure.getPairs()) {
        lowest = Math.min(lowest, Math.min(pair.getPos1(), pair.getPos2()) + 1);
        highest = Math.max(highest, Math.max(pair.getPos1(), pair.getPos2()) + 1);
    }
    Pair lowestPair = structure.getPairs().stream()
        .min(Comparator.comparingInt(Pair::getPos1).thenComparingInt(Pair::getPos2)).get();
    ResidueId id = lowestPair.getResidue1();
    String identity = id == null
        ? "none"
        : "chain=" + id.getAuthAsymId() + " authSeqId=" + id.getAuthSeqId() + " insertionCode=" + id.getInsertionCode() + " name=" + id.getResidueName();
    System.out.printf("%-10s sequence=%-3d pairs=%-3d positions=%d..%-3d first residue of the lowest pair: %s%n",
        tool, structure.getSequence().length(), structure.getPairs().size(), lowest, highest, identity);
}
```
 
```
FR3D       sequence=0   pairs=31  positions=2..53  first residue of the lowest pair: chain=null authSeqId=4 insertionCode=null name=A
RNAVIEW    sequence=0   pairs=44  positions=2..76  first residue of the lowest pair: chain=A authSeqId=2 insertionCode=null name=G
RNAPOLIS   sequence=73  pairs=36  positions=2..73  first residue of the lowest pair: none
MCANNOTATE sequence=73  pairs=88  positions=2..72  first residue of the lowest pair: chain=B authSeqId=2 insertionCode=null name=G
BARNABA    sequence=71  pairs=38  positions=1..71  first residue of the lowest pair: chain=null authSeqId=2 insertionCode=null name=null
BPNET      sequence=73  pairs=33  positions=2..73  first residue of the lowest pair: chain=B authSeqId=2 insertionCode=null name=G
X3DNA      sequence=0   pairs=38  positions=1..64  first residue of the lowest pair: chain=B authSeqId=1 insertionCode=null name=GTP
```
 
The positions of the different tools do not agree: they are the numbers of each tool, not of the molecule.
 
---
 
## What each tool reports
 
| Tool | Author number | Author chain | Insertion code | Residue name |
|------|:-------------:|:------------:|:--------------:|:------------:|
| FR3D | Yes (`seq_id` in the JSON format) | Text format: yes. JSON format: only in the file header | Text format: yes. JSON format: no | Yes |
| RNAview | Yes | Yes (it can be shortened) | No | Yes |
| RNApolis | No | No | No | No |
| mc-annotate | Yes | Yes | Yes (`A190.A`) | Yes |
| Barnaba | Yes | No | Only with `# residue-map` lines | No (the nucleotide letter is used) |
| bpnet | Yes | Yes | No (its insertion-code column is always `?` and is not stored) | Yes |
| x3dna-DSSR | Yes | Yes | Yes (`A.C190^A`) | Yes |

The same table, with the family of alignment that uses each of them, is in [[Reference Sequence]].
 
When the tool gives no chain, the JSON `structure.authAsymId` is taken from the header of the structure when there is one (FR3D). It is `null` for Barnaba, and for RNApolis without a reference (with a reference RNApolis receives the chain of the reference).
 
### The fallback of the author number
 
For a residue that has no author number the JSON writes `position` as `authSeqId`. This happens **only for RNApolis**, which has no residue identity at all; every other tool reports the author number. The JSON of the two tools, for the same chain:
 
```java
RnaUnifier unifier = new RnaUnifier();
String dir = "src/test/resources/rna-output/";
Object[][] samples = {
    {ToolType.RNAPOLIS, dir + "rnapolis/4PLX_B.3db"},
    {ToolType.FR3D, dir + "fr3d/4PLX_B_B_basepair.json"},
};
for (Object[] sample : samples) {
    String text = unifier.process(new File((String) sample[1]), (ToolType) sample[0], OutputFormat.JSON);
    JsonNode residues = new ObjectMapper().readTree(text).get("residues");
    System.out.println(sample[0] + " " + residues.get(0));
    System.out.println(sample[0] + " " + residues.get(1));
}
```
 
```
RNAPOLIS {"position":2,"authSeqId":2,"insertionCode":null,"residueName":"G","labelSeqId":null}
RNAPOLIS {"position":4,"authSeqId":4,"insertionCode":null,"residueName":"A","labelSeqId":null}
FR3D {"position":2,"authSeqId":4,"insertionCode":null,"residueName":"A","labelSeqId":null}
FR3D {"position":3,"authSeqId":5,"insertionCode":null,"residueName":"G","labelSeqId":null}
```
 
For RNApolis, `authSeqId` is only a copy of the position, not a number of the structure; for FR3D it is the real number reported by the tool (`position 2` is the residue `4`). With a reference the fallback is not used: RNApolis receives the author numbers of the reference, and a residue without coordinates has `authSeqId` `null`.
 
---
 
## The correspondence with a reference
 
With a reference, every residue has its position in the sequence, its author number (when it has coordinates) and its label number. FR3D, x3dna-DSSR, mc-annotate and Barnaba are found by the author number (and the insertion code) that the tool gives; for RNAview and bpnet the position of the tool is the ordinal among the residues with coordinates, checked against the author number (see [[Reference Sequence]]). For bpnet and chain B of 4PLX, the residues before the gap (positions 56-58, without coordinates) have the same position and number, while the residues after the gap have a position that is larger by three than in the output without the reference:
 
```java
File toolOutput = new File("src/test/resources/rna-output/bpnet/4PLX_B.4PLX_B.out");
File reference = new File("src/test/resources/mmcif/4PLX.cif");
 
// without a reference: the position is the one of the tool output
ExtendedRNASecondaryStructure parsed;
try (InputStream in = new FileInputStream(toolOutput)) {
    parsed = ParserFactory.getParser(ToolType.BPNET).parse(in);
}
EnrichedRNASecondaryStructure plain = RnaModelEnricher.enrich(parsed, ToolType.BPNET);
// with a reference: the position in the full sequence of the chain
EnrichedRNASecondaryStructure aligned = new RnaUnifier().parseLocal(toolOutput, ToolType.BPNET, reference, "B");
 
Map<Integer, Integer> plainPosition = new TreeMap<>();
plain.getResidueByPosition().forEach((zeroBased, id) -> plainPosition.put(id.getAuthSeqId(), zeroBased + 1));
Map<Integer, ResidueId> alignedResidue = new TreeMap<>();
Map<Integer, Integer> alignedPosition = new TreeMap<>();
aligned.getResidueByPosition().forEach((zeroBased, id) -> {
    alignedResidue.put(id.getAuthSeqId(), id);
    alignedPosition.put(id.getAuthSeqId(), zeroBased + 1);
});
 
System.out.println("authSeqId  position (no reference)  position (reference)  labelSeqId");
for (int authSeqId : new int[] {8, 54, 64, 70, 76}) {
    System.out.printf("%9d  %23d  %20d  %10d%n", authSeqId, plainPosition.get(authSeqId),
        alignedPosition.get(authSeqId), alignedResidue.get(authSeqId).getLabelSeqId());
}
```
 
```
authSeqId  position (no reference)  position (reference)  labelSeqId
        8                        8                     8           8
       54                       54                    54          54
       64                       61                    64          64
       70                       67                    70          70
       76                       73                    76          76
```
 
The JSON `residues` table is the map between the three numberings: each entry has `position`, `authSeqId` and `labelSeqId`. Which tools give a chain when they are aligned to the reference:
 
```java
RnaUnifier unifier = new RnaUnifier();
String dir = "src/test/resources/rna-output/";
File reference = new File("src/test/resources/mmcif/4PLX.cif");
Object[][] samples = {
    {ToolType.FR3D, dir + "fr3d/4PLX_B_B_basepair.json", "B"},
    {ToolType.RNAVIEW, dir + "rnaview/4PLX_A.pdb.out", "A"},
    {ToolType.RNAPOLIS, dir + "rnapolis/4PLX_B.3db", "B"},
    {ToolType.MCANNOTATE, dir + "mc-annotate/txt/4PLX_B.txt", "B"},
    {ToolType.BARNABA, dir + "barnaba/4PLX_B.pdb.ANNOTATE.pairing.out", "B"},
    {ToolType.BPNET, dir + "bpnet/4PLX_B.4PLX_B.out", "B"},
    {ToolType.X3DNA, dir + "x3dna-dssr/4PLX_B_dssr.json", "B"},
};
for (Object[] sample : samples) {
    ToolType tool = (ToolType) sample[0];
    JsonNode document = new ObjectMapper().readTree(
        unifier.processLocal(new File((String) sample[1]), tool, OutputFormat.JSON, reference, (String) sample[2]));
    JsonNode structure = document.get("structure");
    System.out.printf("%-10s chain %s: authAsymId=%s labelAsymId=%s, %d residues, %d base pairs%n", tool, sample[2],
        structure.get("authAsymId"), structure.get("labelAsymId"), document.get("residues").size(), document.get("basePairs").size());
}
```
 
```
FR3D       chain B: authAsymId="B" labelAsymId="B", 76 residues, 31 base pairs
RNAVIEW    chain A: authAsymId="A" labelAsymId="A", 76 residues, 40 base pairs
RNAPOLIS   chain B: authAsymId="B" labelAsymId="B", 76 residues, 36 base pairs
MCANNOTATE chain B: authAsymId="B" labelAsymId="B", 76 residues, 37 base pairs
BARNABA    chain B: authAsymId=null labelAsymId="B", 76 residues, 38 base pairs
BPNET      chain B: authAsymId="B" labelAsymId="B", 76 residues, 33 base pairs
X3DNA      chain B: authAsymId="B" labelAsymId="B", 76 residues, 38 base pairs
```
 
(Only RNAview is run on chain A, the only one in its sample.) `structure.authAsymId` is `null` for Barnaba because the tool reports no chain; `labelAsymId` comes from the reference.
 
---
 
## See also
 
[[Reference Sequence]] · [[JSON Export]] · [[Glossary]] · [[Supported Input Formats]]
 
---
 
← [[Home]]
