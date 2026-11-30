/*
 * Copyright 2026 Francesco Palozzi, Leonardo Castignani
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

package it.unicam.cs.bdslab.rna2dunifier.exporter;

import static org.junit.jupiter.api.Assertions.*;

import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for {@link BpseqExporter}.
 */
@DisplayName("BpseqExporter")
class BpseqExporterTest {

    private BpseqExporter exporter;

    @BeforeEach
    void setUp() {
        exporter = new BpseqExporter();
    }

    // ------------------------------------------------------------------ //
    //  printCanonicalBPSEQ                                               //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("canonical BPSEQ: empty structure produces empty string")
    void canonicalEmptyStructure() {
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder().setSequence("").build();
        String result = exporter.printCanonicalBPSEQ(s);
        assertTrue(result.isEmpty());
    }

    @Test
    @DisplayName("canonical BPSEQ: a pair cWW produces one row per position, partner 0 for the unpaired ones")
    void canonicalSinglePair() {
        // pos 0 (G) - pos 5 (C), cWW => indici 1-based: 1 e 6
        Pair p = new Pair(0, 5, "G", "C", BondType.LEONTIS_WESTHOF_cWW);
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GAAAAC")
            .addPair(p)
            .build();

        String result = exporter.printCanonicalBPSEQ(s);
        String[] lines = result.strip().split("\n");

        // Una riga per ogni posizione della sequenza (6), anche per le non appaiate
        assertEquals(6, lines.length);

        // prima riga: posizione 1, G, partner 6
        String[] col1 = lines[0].split(" ");
        assertEquals("1", col1[0]);
        assertEquals("G", col1[1]);
        assertEquals("6", col1[2]);

        // ultima riga: posizione 6, C, partner 1
        String[] col2 = lines[5].split(" ");
        assertEquals("6", col2[0]);
        assertEquals("C", col2[1]);
        assertEquals("1", col2[2]);

        // le posizioni 2-5 non sono appaiate: partner 0
        for (int i = 1; i <= 4; i++) {
            String[] col = lines[i].split(" ");
            assertEquals(String.valueOf(i + 1), col[0]);
            assertEquals("0", col[2], "Unpaired position " + (i + 1) + " should have partner 0");
        }
    }

    @Test
    @DisplayName("canonical BPSEQ: non-canonical pair is not used as a partner (all rows have partner 0)")
    void canonicalIgnoresNonCanonicalPairs() {
        Pair nonCanonical = new Pair(0, 5, "G", "A", BondType.LEONTIS_WESTHOF_cWH);
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GAAAAA")
            .addPair(nonCanonical)
            .build();

        String result = exporter.printCanonicalBPSEQ(s);
        // Una riga per posizione (6); la coppia non canonica non compare come partner
        assertEquals(6, result.lines().count());
        result.lines().forEach(line -> assertEquals("0", line.split(" ")[2], "Non-canonical pairs should not give a partner: " + line));
    }

    @Test
    @DisplayName("canonical BPSEQ: two canonical pairs on a 6-nt sequence produce 6 rows (4 paired, 2 with partner 0)")
    void canonicalTwoPairs() {
        Pair p1 = new Pair(0, 5, "G", "C", BondType.LEONTIS_WESTHOF_cWW);
        Pair p2 = new Pair(1, 4, "A", "U", BondType.LEONTIS_WESTHOF_cWW);

        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GAAACG") // lunghezza 6
            .addPair(p1)
            .addPair(p2)
            .build();

        String result = exporter.printCanonicalBPSEQ(s);
        long lineCount = result
            .lines()
            .filter(l -> !l.isBlank())
            .count();
        assertEquals(6, lineCount);
        long paired = result
            .lines()
            .filter(l -> !l.isBlank())
            .filter(l -> !l.endsWith(" 0"))
            .count();
        assertEquals(4, paired, "Positions 1,2,5,6 are paired; positions 3 and 4 have partner 0");
    }

    // ------------------------------------------------------------------ //
    //  printCanonicalBPSEQ - one row per position                        //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("canonical BPSEQ: exact output for a single cWW pair 0-5 on 6 nucleotides")
    void canonicalExactOutputSinglePair() {
        Pair p = new Pair(0, 5, "G", "C", BondType.LEONTIS_WESTHOF_cWW);
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GAAAAC")
            .addPair(p)
            .build();

        assertEquals(
            List.of("1 G 6", "2 A 0", "3 A 0", "4 A 0", "5 A 0", "6 C 1"),
            exporter.printCanonicalBPSEQ(s).lines().toList()
        );
    }

    @Test
    @DisplayName("canonical BPSEQ: only non-canonical pairs (tWH, cHS) -> every row has partner 0, rows = sequence length")
    void canonicalOnlyNonCanonicalPairs() {
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GAUCGAUC")
            .addPair(new Pair(0, 5, "G", "A", BondType.LEONTIS_WESTHOF_tWH))
            .addPair(new Pair(2, 7, "U", "C", BondType.LEONTIS_WESTHOF_cHS))
            .build();

        List<String> lines = exporter.printCanonicalBPSEQ(s).lines().toList();
        assertEquals(8, lines.size());
        for (int i = 0; i < lines.size(); i++) {
            String[] cols = lines.get(i).split(" ");
            assertEquals(String.valueOf(i + 1), cols[0]);
            assertEquals("0", cols[2], "No canonical pair: partner must be 0 in row " + (i + 1));
        }
    }

    @Test
    @DisplayName("canonical BPSEQ: no sequence and no pairs produce an empty string")
    void canonicalNoSequenceNoPairs() {
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder().build();
        assertEquals("", exporter.printCanonicalBPSEQ(s));
    }

    // ------------------------------------------------------------------ //
    //  printCanonicalBPSEQ - multiple partners (Extrarnas rule)           //
    // ------------------------------------------------------------------ //

    /** Sequence used by the multi-partner tests: positions 0-7 are A C G U A C G U. */
    private static final String SEQ8 = "ACGUACGU";

    private static Pair cww(int pos1, int pos2) {
        return new Pair(pos1, pos2, "N", "N", BondType.LEONTIS_WESTHOF_cWW);
    }

    private static ExtendedRNASecondaryStructure structure(String sequence, Pair... pairs) {
        ExtendedRNASecondaryStructure.Builder b = new ExtendedRNASecondaryStructure.Builder().setSequence(sequence);
        for (Pair p : pairs) {
            b.addPair(p);
        }
        return b.build();
    }

    /** For every row {@code i -> j} with j != 0, row j must have partner i; also checks the row shape. */
    private static void assertSymmetric(List<String> rows) {
        int[] partner = new int[rows.size()];
        for (int i = 0; i < rows.size(); i++) {
            String[] cols = rows.get(i).split(" ");
            assertEquals(3, cols.length, "row shape: " + rows.get(i));
            assertEquals(String.valueOf(i + 1), cols[0], "consecutive indices");
            partner[i] = Integer.parseInt(cols[2]);
        }
        for (int i = 0; i < partner.length; i++) {
            if (partner[i] != 0) {
                assertTrue(partner[i] <= partner.length, "partner out of range in row " + (i + 1));
                assertEquals(i + 1, partner[partner[i] - 1], "row " + (i + 1) + " -> " + partner[i] + " is not symmetric");
            }
        }
    }

    private List<String> canonicalRows(ExtendedRNASecondaryStructure s) {
        return exporter.printCanonicalBPSEQ(s).lines().toList();
    }

    @Test
    @DisplayName("canonical BPSEQ multi-partner: conflict on pos1, pairs (0,5) then (0,7) -> (0,5) wins, position 8 unpaired")
    void canonicalConflictOnPos1() {
        List<String> rows = canonicalRows(structure(SEQ8, cww(0, 5), cww(0, 7)));
        assertEquals(List.of("1 A 6", "2 C 0", "3 G 0", "4 U 0", "5 A 0", "6 C 1", "7 G 0", "8 U 0"), rows);
        assertSymmetric(rows);
    }

    @Test
    @DisplayName("canonical BPSEQ multi-partner: conflict on pos2, pairs (0,7) and (3,7) -> (0,7) wins (lower pos1), position 4 unpaired")
    void canonicalConflictOnPos2() {
        List<String> expected = List.of("1 A 8", "2 C 0", "3 G 0", "4 U 0", "5 A 0", "6 C 0", "7 G 0", "8 U 1");

        List<String> rows = canonicalRows(structure(SEQ8, cww(0, 7), cww(3, 7)));
        assertEquals(expected, rows);
        assertSymmetric(rows);

        // The winner depends on the sort by pos1, not on the insertion order of pairs with different pos1
        List<String> reversed = canonicalRows(structure(SEQ8, cww(3, 7), cww(0, 7)));
        assertEquals(expected, reversed);
        assertSymmetric(reversed);
    }

    @Test
    @DisplayName("canonical BPSEQ multi-partner: same pos1, the pair inserted first wins (stable sort); inverting the insertion order inverts the winner")
    void canonicalSamePos1InsertionOrderDecides() {
        // (0,5) first -> 0<->5 (same as canonicalConflictOnPos1)
        List<String> first05 = canonicalRows(structure(SEQ8, cww(0, 5), cww(0, 7)));
        assertEquals("1 A 6", first05.get(0));
        assertEquals("6 C 1", first05.get(5));
        assertEquals("8 U 0", first05.get(7));

        // (0,7) first -> 0<->7, position 6 now unpaired
        List<String> first07 = canonicalRows(structure(SEQ8, cww(0, 7), cww(0, 5)));
        assertEquals(List.of("1 A 8", "2 C 0", "3 G 0", "4 U 0", "5 A 0", "6 C 0", "7 G 0", "8 U 1"), first07);

        assertSymmetric(first05);
        assertSymmetric(first07);
    }

    @Test
    @DisplayName("canonical BPSEQ multi-partner: duplicate pair (a,b)/(b,a) is kept once, no anomalous row")
    void canonicalDuplicatePair() {
        List<String> expected = List.of("1 A 0", "2 C 0", "3 G 7", "4 U 0", "5 A 0", "6 C 0", "7 G 3", "8 U 0");

        // same pair twice, then inverted, in the three possible insertion orders
        for (Pair[] pairs : new Pair[][] {
            { cww(2, 6), cww(6, 2) },
            { cww(6, 2), cww(2, 6) },
            { cww(2, 6), cww(2, 6), cww(6, 2) },
        }) {
            List<String> rows = canonicalRows(structure(SEQ8, pairs));
            assertEquals(expected, rows);
            assertSymmetric(rows);
        }
    }

    @Test
    @DisplayName("canonical BPSEQ multi-partner: getCanonical() is not modified and two calls give the same output")
    void canonicalDoesNotMutateAndIsRepeatable() {
        // Deliberately unsorted by pos1 and with conflicts, so that a sort or a removal in place would show up
        ExtendedRNASecondaryStructure s = structure(SEQ8, cww(5, 6), cww(3, 7), cww(0, 7), cww(0, 5), cww(6, 5));
        List<Pair> before = new ArrayList<>(s.getCanonical());
        List<Pair> pairsBefore = new ArrayList<>(s.getPairs());

        String first = exporter.printCanonicalBPSEQ(s);
        String second = exporter.printCanonicalBPSEQ(s);

        assertEquals(first, second);
        assertEquals(before.size(), s.getCanonical().size());
        for (int i = 0; i < before.size(); i++) {
            assertSame(before.get(i), s.getCanonical().get(i), "getCanonical() changed at index " + i);
        }
        assertEquals(pairsBefore.size(), s.getPairs().size());
        for (int i = 0; i < pairsBefore.size(); i++) {
            assertSame(pairsBefore.get(i), s.getPairs().get(i), "getPairs() changed at index " + i);
        }
    }

    @Test
    @DisplayName("canonical BPSEQ multi-partner: chain of conflicts and duplicates gives a symmetric one-to-one output")
    void canonicalChainOfConflictsIsSymmetric() {
        // Insertion order (3,7) (0,7) (0,5) (5,6) (1,4) (4,2) (8,9) (9,8); sorted by pos1:
        // (0,7) (0,5) (1,4) (3,7) (4,2) (5,6) (8,9) (9,8)
        // accepted: (0,7) (1,4) (5,6) (8,9); discarded: (0,5) [pos 0], (3,7) [pos 7], (4,2) [pos 4],
        // (9,8) [duplicate, silent]
        ExtendedRNASecondaryStructure s = structure(
            "ACGUACGUAC",
            cww(3, 7),
            cww(0, 7),
            cww(0, 5),
            cww(5, 6),
            cww(1, 4),
            cww(4, 2),
            cww(8, 9),
            cww(9, 8)
        );
        List<String> rows = canonicalRows(s);
        assertEquals(
            List.of(
                "1 A 8",
                "2 C 5",
                "3 G 0",
                "4 U 0",
                "5 A 2",
                "6 C 7",
                "7 G 6",
                "8 U 1",
                "9 A 10",
                "10 C 9"
            ),
            rows
        );
        assertSymmetric(rows);
    }

    // ------------------------------------------------------------------ //
    //  printExtendedBPSEQ – header                                       //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("extended BPSEQ: the first row is the header with the 12 bond types LW")
    void extendedBpseqHeader() {
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder().setSequence("A").build();

        String result = exporter.printExtendedBPSEQ(s);
        String header = result.lines().findFirst().orElse("");

        assertTrue(header.contains("id"), "Header should contain 'Index'");
        assertTrue(header.contains("nt"), "Header should contain 'Nucleotide'");
        assertTrue(header.contains("cWW"), "Header should contain cWW");
        assertTrue(header.contains("tWW"), "Header should contain tWW");
        assertTrue(header.contains("cWH"), "Header should contain cWH");
        assertTrue(header.contains("tWH"), "Header should contain tWH");
        assertTrue(header.contains("cWS"), "Header should contain cWS");
        assertTrue(header.contains("tWS"), "Header should contain tWS");
        assertTrue(header.contains("cHH"), "Header should contain cHH");
        assertTrue(header.contains("tHH"), "Header should contain tHH");
        assertTrue(header.contains("cHS"), "Header should contain cHS");
        assertTrue(header.contains("tHS"), "Header should contain tHS");
        assertTrue(header.contains("cSS"), "Header should contain cSS");
        assertTrue(header.contains("tSS"), "Header should contain tSS");
    }

    @Test
    @DisplayName("extended BPSEQ: every data row has 2 + 12 = 14 tab-separated column")
    void extendedBpseqColumnCount() {
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder().setSequence("GAUC").build();

        String result = exporter.printExtendedBPSEQ(s);
        // La prima riga è l'intestazione; le successive sono dati
        result
            .lines()
            .skip(1)
            .filter(l -> !l.isBlank())
            .forEach(line -> {
                String[] cols = line.split("\\s+");
                assertEquals(
                    14,
                    cols.length,
                    "Every data row should have 14 column (Index + Nucleotide + 12 bond types LW): " + line
                );
            });
    }

    @Test
    @DisplayName("extended BPSEQ: position without pair has 0 for all LW bond type")
    void extendedBpseqUnpairedPosition() {
        // Nessuna coppia -> tutti 0
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder().setSequence("ACGU").build();

        String result = exporter.printExtendedBPSEQ(s);
        result
            .lines()
            .skip(1)
            .filter(l -> !l.isBlank())
            .forEach(line -> {
                String[] cols = line.split("\t");
                for (int i = 2; i < cols.length; i++) {
                    assertEquals(
                        "0",
                        cols[i],
                        "Position without pair should have 0 for all LW bond type, row: " + line
                    );
                }
            });
    }

    @Test
    @DisplayName("extended BPSEQ: cWW pair produces the correct partner in the column cWW")
    void extendedBpseqCWWPartner() {
        // pos 0 (G) appaiata a pos 3 (C) con cWW
        Pair p = new Pair(0, 3, "G", "C", BondType.LEONTIS_WESTHOF_cWW);
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GAUC")
            .addPair(p)
            .build();

        String result = exporter.printExtendedBPSEQ(s);
        // La riga della posizione 1 (indice 0) deve avere "4" nella colonna cWW (indice 2)
        String firstDataLine = result.lines().skip(1).findFirst().orElse("");
        String[] cols = firstDataLine.split("\\s+");

        assertEquals("1", cols[0], "Index should be 1");
        assertEquals("G", cols[1], "Nucleotide should be G");
        assertEquals("4", cols[2], "Column cWW should indicate the partner 4 (1-based)");
    }

    @Test
    @DisplayName("extended BPSEQ: the number of row data is equal to the length of the sequence")
    void extendedBpseqRowCountMatchesSequenceLength() {
        String seq = "GCAUGCAU";
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder().setSequence(seq).build();

        String result = exporter.printExtendedBPSEQ(s);
        long dataLines = result
            .lines()
            .skip(1)
            .filter(l -> !l.isBlank())
            .count();
        assertEquals(seq.length(), dataLines);
    }

    // ------------------------------------------------------------------ //
    //  Reconstruction of the sequence from the nucleotides of the pairs  //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("extended BPSEQ: without explicit sequence reconstruct 'N' in the unknown positions")
    void extendedBpseqReconstructSequenceWithN() {
        // Coppia tra pos 0 e pos 2 con nucleotidi noti; pos 1 non è in nessuna coppia
        Pair p = new Pair(0, 2, "G", "C", BondType.LEONTIS_WESTHOF_cWW);
        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder().addPair(p).build();

        String result = exporter.printExtendedBPSEQ(s);
        // Riga indice 2 (pos 1): nucleotide deve essere N
        String secondLine = result.lines().skip(2).findFirst().orElse("");
        String[] cols = secondLine.split("\\s+");
        assertEquals("N", cols[1], "The position without nucleotide should be 'N'");
    }

    // ------------------------------------------------------------------ //
    //  Pair with multiple partner of the same type                       //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("extended BPSEQ: position with two partner cWW listed with comma")
    void extendedBpseqMultiplePartnersCommaList() {
        // pos 0 appaiata sia con pos 3 che con pos 5 entrambe cWW
        Pair p1 = new Pair(0, 3, "G", "C", BondType.LEONTIS_WESTHOF_cWW);
        Pair p2 = new Pair(0, 5, "G", "C", BondType.LEONTIS_WESTHOF_cWW);

        ExtendedRNASecondaryStructure s = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GAUCUC")
            .addPair(p1)
            .addPair(p2)
            .build();

        String result = exporter.printExtendedBPSEQ(s);
        String firstDataLine = result.lines().skip(1).findFirst().orElse("");
        String[] cols = firstDataLine.split("\\s+");

        // La colonna cWW (indice 2) deve contenere "4,6" o "6,4"
        String cWWCol = cols[2];
        assertTrue(
            cWWCol.contains("4") && cWWCol.contains("6") && cWWCol.contains(","),
            "Two cWW partner should be listed separately by a comma: " + cWWCol
        );
    }
}
