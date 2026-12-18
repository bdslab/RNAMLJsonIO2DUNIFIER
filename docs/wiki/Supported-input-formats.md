# Supported Input Formats
 
## Barnaba
 
Barnaba produces two output files per structure: a **pairing** file and a **stacking** file. RNA2DUnifier processes the pairing file.
 
**Typical content:**
 
```
# Loading /data/preprocessed/1YMO_A.pdb
# ./barnaba/bin/barnaba ANNOTATE --pdb /data/preprocessed/1YMO_A.pdb
#RES1       RES2       ANNO
# PDB 1YMO_A.pdb
# sequence G_1_0-G_2_0-G_3_0-C_4_0-U_5_0-G_6_0-...
G_1_0      C_29_0      WCc
G_2_0      C_28_0      WCc
G_3_0      C_27_0      WCc
```
 
The `# sequence` header line lists the residues of the structure. Each interaction line contains two residue identifiers (`nucleotide_number_chain index`) and a Leontis–Westhof annotation in Barnaba's compact notation (e.g., `WCc` = Watson–Crick/cis). The `# sequence` line is also the signal used by [[Auto-Detection]].
 
A residue is written `name_index_chain`. A name of more than one character (for instance `4SU`) becomes `N` in the sequence, with a `WARN`, and the number can be negative.

**Compacted structures.** For a PDB file that was compacted before running Barnaba (the residues renumbered from 1), the output can carry one line `# residue-map <index> <number> [<code>]` for each residue, which gives the author number and the insertion code of the residue with that index:

```
# residue-map 17 17
# residue-map 18 17 A
# residue-map 19 18
```

With the map lines, the index only links the lines of the file, the author number and the insertion code come from the map, and the structure reports the insertion codes. Without any map line the index of a residue is read as its author number. A map with a malformed line, an index that appears twice, or a residue index with no entry makes the parser throw a `ParseException`. A map line also makes the file recognisable by [[Auto-Detection]] when the `# sequence` line is beyond the first 4 096 bytes. See [[Known Limitations]] for the output of a compacted file without a map.

---
 
## bpnet
 
bpnet produces a structured plain-text report. A data line looks like:
 
```
5       5   U ? A       25    25   A ? A    W:WC BP 0.24    35    35   A ? A    S:HC TP 1.59
```
 
The `W:WC` token encodes the bond type in BPFIND notation. The first number of a line is the serial number of the residue, which is its position, and the second is its author number; the column that follows the name is the insertion code, always `?`, and it is not stored.
 
---
 
## FR3D
 
FR3D outputs JSON or text. For the JSON format RNA2DUnifier looks for the keys `"modified"` and `"annotations"` at the top level. A pair without `seq_id1`, `seq_id2` or `bp` is discarded with a `WARN`; a negative `seq_id` is valid. The JSON format has no insertion codes.
 
```json
{
  "pdb_id": "1YMO_A",
  "chain_id": "A",
  "modified": [],
  "annotations": [
    {
      "seq_id1": "19",
      "3d_id1": "19",
      "nt1": "A",
      "unit1": "A",
      "bp": "cWW",
      "seq_id2": "42",
      "nt2": "U",
      "unit2": "U",
      "3d_id2": "42",
      "crossing": "0"
    }
  ]
}
```
 
**Text format** (`*_basepair.txt`). Every line has a unit id, the interaction family, a second unit id and the crossing, separated by TAB (here by spaces):

```
UNKNOWN|1|A|C|187    cWW    UNKNOWN|1|A|U|190|||L    0
```

The unit id has the fields `pdbId|model|chain|name|number|atom|alternate|insertion code` (the last ones can be empty): in the example, the residue 190 with the insertion code `L`. FR3D writes every interaction in both directions, and the library keeps each pair once. Only the 12 Leontis-Westhof families (`cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS`) are read; the lines of any other family are discarded, with one `WARN` for each family. The file must have a single chain and a single model, otherwise the parser throws a `ParseException` with the line and the column of the first residue of the second chain or model. The format has no header: `pdbId` is `null` and the RNAML document has no `database-entry`.

---
 
## mc-annotate
 
mc-annotate produces a plain-text report with a `Residue conformations` section followed by stacking and pairing sections. A pairing line looks like:
 
```
A1-A29 : G-C Ww/Ww pairing antiparallel cis XIX
```
 
The insertion code of a residue is written after a dot: `A190.A` is the residue 190 with the code `A`. `A190` and `A190.A` are two residues, and so is the same number in two chains. A residue that is listed twice in the `Residue conformations` section makes the parser throw a `ParseException` with the line and the column of the second occurrence.

---
 
## RNApolis
 
RNApolis output begins with a FASTA-style header (`>...`) that introduces a strand, followed by a `seq` line with the sequence and one dot-bracket line for each interaction family (`cWW`, `cWH`, ...). RNA2DUnifier reads the first strand of the file.
 
```
>strand_A
seq GGGCUGUUUUUCUCGCUGACUUUCAGCCCCAAACAAAAAAGUCAGCA
cWW [[[[[[........((.((((((]]]]]]........)))))).)).
cWH ......<{([..........................>})].......
```
 
---
 
## RNAview
 
RNAview output contains a `BEGIN_base-pair` block. Interaction lines have the form:
 
```
1_29, A:     1 G-C    29 A: +/+ cis         XIX
```
 
The last field is the Saenger Classification (e.g., `XIX` = cWW in Leontis–Westhof notation). The numbers before the comma are the numbers that RNAview assigns to the residues, counted from 1; a pair with a number below 1 is discarded with a `WARN`. RNAview reports no insertion code, and it can write the chain in a shortened form.
 
---
 
## x3dna-DSSR
 
x3dna-DSSR produces JSON. RNA2DUnifier identifies this format by the presence of the `"pairs"` key, and reads the top-level `pairs` array (the pair-only and the full DSSR JSON are both supported). A residue is written `chain.nameNumber`, with `^X` after the number when it has an insertion code (`A.C190^A`). A pair without `LW` (absent or `null`) is discarded with a `WARN`.
 
```json
{
  "pairs": [
    {
      "index": 1,
      "nt1": "A.G1",
      "nt2": "A.C29",
      "bp": "G-C",
      "name": "WC",
      "Saenger": "19-XIX",
      "LW": "cWW",
      "DSSR": "cW-W"
    }
  ]
}
```
 
**See also:** [[Numbering and Identifiers]]
 
---
 
← [[Core API]] | Next: [[Output Formats]] →
 
