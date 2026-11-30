# Architecture
 
```
RNA2DUnifier
│
├── RnaUnifier                  ← Main entry point (facade)
├── OutputFormat                ← Enum: BPSEQ, BPSEQE, RNAML, JSON
│
├── parser/
│   ├── RnaStructureParser      ← Interface
│   ├── ToolType                ← Enum of supported tools
│   ├── ParserFactory           ← Instantiates and auto-detects parsers
│   └── impl/
│       ├── BarnabaParser
│       ├── BpnetParser
│       ├── Fr3dParser
│       ├── McAnnotateParser
│       ├── RnapolisParser
│       ├── RnaviewParser
│       └── X3dnaParser
│
├── listeners/                  ← ANTLR tree-walk listeners (one per tool)
│   ├── barnaba/
│   ├── bpnet/
│   ├── fr3d/
│   ├── mcAnnotate/
│   ├── RNApolis/
│   ├── RNAview/
│   └── x3dna/
│
├── reference/                  ← Reference structure (mmCIF / PDB) and alignment
│   ├── ChainReferenceReader    ← Reads one chain of a reference file (BioJava, offline)
│   ├── ChainReference          ← The residues of the chain, in the order of the full sequence
│   ├── ReferenceResidue        ← One residue of the reference
│   ├── ReferenceSource         ← PDB / mmCIF with or without _entity_poly_seq
│   ├── ReferenceReindexer      ← Moves the tool positions onto the reference positions
│   ├── CifDownloader           ← Interface: PDB ID → temporary mmCIF file
│   └── RcsbCifDownloader       ← Downloads the mmCIF file from RCSB
│
├── enrichment/
│   └── RnaModelEnricher        ← ExtendedRNASecondaryStructure → EnrichedRNASecondaryStructure
│
├── models/
│   ├── ExtendedRNASecondaryStructure  ← Domain model returned by the parsers
│   ├── EnrichedRNASecondaryStructure  ← Enriched model: interactions, residues, provenance
│   ├── Pair                           ← A single base pair
│   ├── BondType                       ← Leontis–Westhof enum
│   ├── ResidueId                      ← Identity of a residue
│   ├── Interaction                    ← Base class of the interactions
│   │   ├── BasePairInteraction
│   │   ├── StackingInteraction
│   │   └── BaseTripleInteraction
│   └── AnalysisProvenance             ← Tool, tool version, execution date
│
└── exporter/
    ├── BpseqExporter           ← Converts model → BPSEQ / extended BPSEQ string
    ├── JsonExporter            ← Converts the enriched model → JSON
    └── RnamlExporter           ← Converts the enriched model → RNAML
```
 
Each parser uses an ANTLR-generated lexer/parser driven by a grammar (`.g4`) defined in `src/main/antlr4/`. The grammar walks are handled by custom **listeners** that populate `ExtendedRNASecondaryStructure` through its **Builder**.
 
## Pipeline
 
1. The parser selected by `ToolType` (or by auto-detection) reads the tool output into an `ExtendedRNASecondaryStructure`.
2. *With a reference only*: `ChainReferenceReader` reads the chain of the reference file and `ReferenceReindexer` moves the positions of the tool onto those of the reference.
3. The structure is exported. `BpseqExporter` writes BPSEQ and extended BPSEQ directly; for JSON and RNAML the structure is first enriched by `RnaModelEnricher` into an `EnrichedRNASecondaryStructure`, which `JsonExporter` or `RnamlExporter` then write.
 
---
 
← [[Home]]
