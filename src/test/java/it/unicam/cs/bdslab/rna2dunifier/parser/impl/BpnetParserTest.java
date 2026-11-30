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

package it.unicam.cs.bdslab.rna2dunifier.parser.impl;

import static org.junit.jupiter.api.Assertions.*;

import it.unicam.cs.bdslab.rna2dunifier.OutputFormat;
import it.unicam.cs.bdslab.rna2dunifier.RnaUnifier;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.ByteArrayInputStream;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

@DisplayName("BpnetParser – BPFIND output files")
class BpnetParserTest {

    private BpnetParser parser;

    @BeforeEach
    void setUp() {
        parser = new BpnetParser();
    }

    private InputStream resource(String resourceName) {
        InputStream is = getClass()
            .getClassLoader()
            .getResourceAsStream("rna-output/bpnet/" + resourceName);
        assertNotNull(is, "Resource not found: " + resourceName);
        return is;
    }

    private boolean containsPair(List<Pair> pairs, int pos1, int pos2) {
        return pairs
            .stream()
            .anyMatch(
                p -> (p.getPos1() == pos1 && p.getPos2() == pos2) || (p.getPos1() == pos2 && p.getPos2() == pos1)
            );
    }

    // -------------------------------------------------------------------------
    // 1YMO_A.1YMO_A.out
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("1YMO_A – sequence")
    void test1YMO_A_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.1YMO_A.out"));
        assertEquals("GGGCUGUUUUUCUCGCUGACUUUCAGCCCCAAACAAAAAAGUCAGCA", s.getSequence());
    }

    @Test
    @DisplayName("1YMO_A – total unique pairs")
    void test1YMO_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.1YMO_A.out"));
        assertEquals(21, s.getPairs().size());
    }

    @Test
    @DisplayName("1YMO_A – canonical (cWW) count")
    void test1YMO_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.1YMO_A.out"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(15, cww);
        assertEquals(cww, s.getCanonical().size());
    }

    @Test
    @DisplayName("1YMO_A – specific pairs")
    void test1YMO_A_specificPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.1YMO_A.out"));
        assertTrue(containsPair(s.getPairs(), 0, 28));
        Pair p = s
            .getPairs()
            .stream()
            .filter(pr -> (pr.getPos1() == 0 && pr.getPos2() == 28))
            .findFirst()
            .get();
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, p.getType());

        assertTrue(containsPair(s.getPairs(), 4, 34));
        p = s
            .getPairs()
            .stream()
            .filter(pr -> (pr.getPos1() == 4 && pr.getPos2() == 34))
            .findFirst()
            .get();
        assertEquals(BondType.LEONTIS_WESTHOF_cHS, p.getType());

        assertTrue(containsPair(s.getPairs(), 5, 35));
        p = s
            .getPairs()
            .stream()
            .filter(pr -> (pr.getPos1() == 5 && pr.getPos2() == 35))
            .findFirst()
            .get();
        assertNotEquals(BondType.UNKNOWN, p.getType());
    }

    // -------------------------------------------------------------------------
    // 2K95_A.2K95_A.out
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("2K95_A – sequence")
    void test2K95_A_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.2K95_A.out"));
        assertEquals("GGGCUGUUUUUCUCGCUGACUUUCAGCCCCAAACAAAAAAUGUCAGCA", s.getSequence());
    }

    @Test
    @DisplayName("2K95_A – total unique pairs")
    void test2K95_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.2K95_A.out"));
        assertEquals(24, s.getPairs().size());
    }

    @Test
    @DisplayName("2K95_A – canonical count")
    void test2K95_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.2K95_A.out"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(15, cww);
    }

    @Test
    @DisplayName("2K95_A – pair with S:HC (cHS)")
    void test2K95_A_cHS() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.2K95_A.out"));
        assertTrue(containsPair(s.getPairs(), 4, 34));
        Pair p = s
            .getPairs()
            .stream()
            .filter(pr -> (pr.getPos1() == 4 && pr.getPos2() == 34))
            .findFirst()
            .get();
        assertEquals(BondType.LEONTIS_WESTHOF_cHS, p.getType());
    }

    // -------------------------------------------------------------------------
    // 2M8K_A.2M8K_A.out
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("2M8K_A – sequence")
    void test2M8K_A_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A.2M8K_A.out"));
        assertEquals("GGUUUCUUUUUAGUGAUUUUUCCAAACCCCUUUGUGCAAAAAUCAUUA", s.getSequence());
    }

    @Test
    @DisplayName("2M8K_A – total unique pairs")
    void test2M8K_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A.2M8K_A.out"));
        assertEquals(24, s.getPairs().size());
    }

    @Test
    @DisplayName("2M8K_A – canonical count")
    void test2M8K_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A.2M8K_A.out"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(17, cww);
    }

    @Test
    @DisplayName("2M8K_A – non‑canonical w:sT")
    void test2M8K_A_nonCanonical() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A.2M8K_A.out"));
        assertTrue(containsPair(s.getPairs(), 3, 32));
    }

    // -------------------------------------------------------------------------
    // 4PLX_A.4PLX_A.out (con residui non comuni)
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("4PLX_A – sequence includes first char of uncommon residues")
    void test4PLX_A_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A.4PLX_A.out"));
        assertEquals(76, s.getSequence().length());
        assertEquals('N', s.getSequence().charAt(0)); // GTP -> N
        assertEquals('N', s.getSequence().charAt(75)); // A23 -> N
    }

    @Test
    @DisplayName("4PLX_A – total unique pairs")
    void test4PLX_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A.4PLX_A.out"));
        assertEquals(38, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_A – canonical count")
    void test4PLX_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A.4PLX_A.out"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(25, cww);
    }

    // -------------------------------------------------------------------------
    // 4PLX_B.4PLX_B.out
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("4PLX_B – sequence")
    void test4PLX_B_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.4PLX_B.out"));
        assertEquals(73, s.getSequence().length());
        assertEquals('N', s.getSequence().charAt(0));
        assertEquals('N', s.getSequence().charAt(72));
    }

    @Test
    @DisplayName("4PLX_B – total unique pairs")
    void test4PLX_B_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.4PLX_B.out"));
        assertEquals(35, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_B – canonical count")
    void test4PLX_B_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.4PLX_B.out"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(23, cww);
    }

    // -------------------------------------------------------------------------
    // 4PLX_C.4PLX_C.out
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("4PLX_C – sequence")
    void test4PLX_C_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_C.4PLX_C.out"));
        assertEquals(71, s.getSequence().length());
        assertEquals('N', s.getSequence().charAt(0));
        assertEquals('N', s.getSequence().charAt(70));
    }

    @Test
    @DisplayName("4PLX_C – total unique pairs")
    void test4PLX_C_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_C.4PLX_C.out"));
        assertEquals(34, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_C – canonical count")
    void test4PLX_C_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_C.4PLX_C.out"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(22, cww);
    }

    @ParameterizedTest
    @CsvSource({
        "1YMO_A.1YMO_A.out",
        "2K95_A.2K95_A.out",
        "2M8K_A.2M8K_A.out",
        "4PLX_A.4PLX_A.out",
        "4PLX_B.4PLX_B.out",
        "4PLX_C.4PLX_C.out",
    })
    @DisplayName("No duplicate pairs (unordered)")
    void testNoDuplicatePairs(String resourceName) throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource(resourceName));
        for (Pair p : s.getPairs()) {
            for (Pair p2 : s.getPairs()) {
                if (p != p2) {
                    assertNotEquals(p, p2, "Duplicate pair " + p.toString() + " in " + resourceName);
                }
            }
        }
    }

    @ParameterizedTest
    @CsvSource({
        "1YMO_A.1YMO_A.out",
        "2K95_A.2K95_A.out",
        "2M8K_A.2M8K_A.out",
        "4PLX_A.4PLX_A.out",
        "4PLX_B.4PLX_B.out",
        "4PLX_C.4PLX_C.out",
    })
    @DisplayName("No UNKNOWN bond type for annotated pairs")
    void testNoUnknownBondTypes(String resourceName) throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource(resourceName));
        for (Pair p : s.getPairs()) {
            assertNotEquals(BondType.UNKNOWN, p.getType(), "Pair " + p + " in " + resourceName + " has UNKNOWN type");
        }
    }

    @ParameterizedTest
    @CsvSource({
        "1YMO_A.1YMO_A.out",
        "2K95_A.2K95_A.out",
        "2M8K_A.2M8K_A.out",
        "4PLX_A.4PLX_A.out",
        "4PLX_B.4PLX_B.out",
        "4PLX_C.4PLX_C.out",
    })
    @DisplayName("All bond type annotations are correctly mapped")
    void testAllBondTypesCorrectlyMapped(String resourceName) throws Exception {
        ExtendedRNASecondaryStructure struct = parser.parse(resource(resourceName));

        // We need to re-parse the file to extract the raw annotation codes (e.g., "W:WC", "S:HC")
        // because the Pair object does not store the original annotation.
        // Instead, we'll read the file line by line, locate the annotation column,
        // and for each pair we find in the structure, verify its type matches the mapping.
        try (InputStream is = resource(resourceName)) {
            java.util.Scanner scanner = new java.util.Scanner(is);
            while (scanner.hasNextLine()) {
                String line = scanner.nextLine();
                // Skip header lines and empty lines
                if (line.startsWith("#") || line.trim().isEmpty()) continue;

                // Split by whitespace; format example:
                // "     1       1   G ? A       29    29   C ? A    W:WC BP 0.37"
                String[] parts = line.trim().split("\\s+");
                if (parts.length < 11) continue; // not a data line

                try {
                    // Parse serial numbers (1‑based)
                    int serial1 = Integer.parseInt(parts[0]);
                    int serial2 = Integer.parseInt(parts[6]);
                    // Convert to 0‑based indices (same as parser does)
                    int pos1 = serial1 - 1;
                    int pos2 = serial2 - 1;

                    // Extract annotation code (e.g., "W:WC")
                    String annotation = parts[10]; // column 11 in 0‑based indexing

                    // Find the corresponding Pair in the parsed structure
                    Pair pair = struct
                        .getPairs()
                        .stream()
                        .filter(
                            p ->
                                (p.getPos1() == pos1 && p.getPos2() == pos2) ||
                                (p.getPos1() == pos2 && p.getPos2() == pos1)
                        )
                        .findFirst()
                        .orElse(null);

                    if (pair != null) {
                        BondType expected = mapBpfindAnnotationToBondType(annotation);
                        assertEquals(
                            expected,
                            pair.getType(),
                            "Annotation " +
                                annotation +
                                " for pair (" +
                                pos1 +
                                "," +
                                pos2 +
                                ") mapped to " +
                                pair.getType() +
                                " but expected " +
                                expected
                        );
                    }
                    // If pair is null, it might be a stacking or tertiary interaction? Skip.
                } catch (NumberFormatException e) {
                    // Not a valid data line
                }
            }
            scanner.close();
        }
    }

    /**
     * Maps BPFIND annotation codes (e.g., "W:WC", "S:HC", "W:ST") to BondType.
     * This logic must match the parser's implementation exactly.
     */
    private BondType mapBpfindAnnotationToBondType(String annotation) {
        // Remove anything after space (e.g., "W:WC BP" -> "W:WC")
        String code = annotation.split("\\s+")[0];

        // Mapping table based on BPFIND output
        switch (code) {
            case "W:WC":
                return BondType.LEONTIS_WESTHOF_cWW; // Watson-Crick cis
            case "W:ST":
                return BondType.LEONTIS_WESTHOF_tWS; // Watson-Crick trans? Actually "W:ST" is Watson-Crick/Sugar trans -> tWS
            case "w:sC":
                return BondType.LEONTIS_WESTHOF_cWS; // sugar edge cis
            case "w:sT":
                return BondType.LEONTIS_WESTHOF_tWS; // sugar edge trans
            case "W:HC":
                return BondType.LEONTIS_WESTHOF_cWH; // Watson-Crick/Hoogsteen cis
            case "H:WC":
                return BondType.LEONTIS_WESTHOF_cWH; // Hoogsteen/Watson-Crick cis (same family)
            case "S:HC":
                return BondType.LEONTIS_WESTHOF_cHS; // Sugar/Hoogsteen cis -> cHS
            case "H:SC":
                return BondType.LEONTIS_WESTHOF_cHS; // Hoogsteen/Sugar cis -> cHS
            case "S:WT":
                return BondType.LEONTIS_WESTHOF_tWS; // Sugar/Watson-Crick trans -> tWS
            case "+:HC":
                return BondType.LEONTIS_WESTHOF_cWH; // non-standard but cis Watson‑Crick/Hoogsteen
            case "H:+C":
                return BondType.LEONTIS_WESTHOF_cWH; // non-standard but cis Watson Crick/Hoogsteen
            case "s:sC":
                return BondType.LEONTIS_WESTHOF_cSS; // sugar/sugar cis
            case "s:sT":
                return BondType.LEONTIS_WESTHOF_tSS; // sugar/sugar trans
            case "h:wC":
                return BondType.LEONTIS_WESTHOF_cWH; // Hoogsteen/Watson-Crick cis (same as H:WC)
            default:
                // If code is "W:??" or something else, fallback to UNKNOWN
                return BondType.UNKNOWN;
        }
    }

    // -------------------------------------------------------------------------
    // WP5 task #3: chain identifier, tool-reported residue number, insertion code
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("1YMO_A – first pair carries authAsymId and authSeqId, insertionCode is null")
    void test1YMO_A_residueIdPopulated() throws Exception {
        // Line: "1 1 G ? A 29 29 C ? A W:WC BP 0.37" -> zero-based pair (0,28)
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.1YMO_A.out"));
        Pair pair = s
            .getPairs()
            .stream()
            .filter(p -> (p.getPos1() == 0 && p.getPos2() == 28) || (p.getPos1() == 28 && p.getPos2() == 0))
            .findFirst()
            .orElse(null);
        assertNotNull(pair, "Expected pair (0,28)");
        assertNotNull(pair.getResidue1());
        assertNotNull(pair.getResidue2());
        assertEquals("A", pair.getResidue1().getAuthAsymId());
        assertEquals("A", pair.getResidue2().getAuthAsymId());
        assertEquals(1, pair.getResidue1().getAuthSeqId());
        assertEquals(29, pair.getResidue2().getAuthSeqId());
        // The file has "?" in the insertion code column ("no insertion code"): not stored
        assertNull(pair.getResidue1().getInsertionCode());
        assertNull(pair.getResidue2().getInsertionCode());
    }

    // -------------------------------------------------------------------------
    // WP5 task #5: raw residueName on ResidueId
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("1YMO_A – first pair residueName matches the raw TEXT token")
    void test1YMO_A_rawResidueNamePopulated() throws Exception {
        // No bpnet sample has a modified residue (the "GTP" header at position 1 in the 4PLX_*
        // files) that actually participates in a bond line - it is always an isolated header
        // with no pair* children and never appears as a partner elsewhere. So this only confirms
        // residueName is correctly wired for standard residues (raw == normalised here, "G"/"C"
        // need no truncation); the "raw differs from normalised" case for bpnet specifically
        // relies on the same mechanism already exercised with real modified-residue data for
        // RNAview/FR3D/x3dna.
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.1YMO_A.out"));
        Pair pair = s
            .getPairs()
            .stream()
            .filter(p -> (p.getPos1() == 0 && p.getPos2() == 28) || (p.getPos1() == 28 && p.getPos2() == 0))
            .findFirst()
            .orElse(null);
        assertNotNull(pair, "Expected pair (0,28)");
        assertEquals(pair.getNucleotide1(), pair.getResidue1().getResidueName());
        assertEquals(pair.getNucleotide2(), pair.getResidue2().getResidueName());
    }

    // -------------------------------------------------------------------------
    // task #20: authSeqId = PDB residue number (2nd integer), not the serial number
    // -------------------------------------------------------------------------

    /** Returns the pair between the two zero-based positions, regardless of orientation. */
    private Pair findPair(ExtendedRNASecondaryStructure s, int posA, int posB) {
        return s
            .getPairs()
            .stream()
            .filter(
                p -> (p.getPos1() == posA && p.getPos2() == posB) || (p.getPos1() == posB && p.getPos2() == posA)
            )
            .findFirst()
            .orElse(null);
    }

    /** authSeqId of the residue sitting at the given zero-based position within the pair. */
    private int authSeqIdAt(Pair pair, int pos) {
        return (pair.getPos1() == pos ? pair.getResidue1() : pair.getResidue2()).getAuthSeqId();
    }

    @Test
    @DisplayName("2K95_A – pair (23,36): authSeqId are the PDB numbers 116 and 173, not serials 24 and 37")
    void test2K95_A_authSeqIdDiffersFromSerial_23_36() throws Exception {
        // Line: "24 116 C ? A 37 173 A ? A S:WC BP 1.56"
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.2K95_A.out"));
        Pair pair = findPair(s, 23, 36);
        assertNotNull(pair, "Expected pair (23,36)");
        assertEquals(116, authSeqIdAt(pair, 23));
        assertEquals(173, authSeqIdAt(pair, 36));
    }

    @Test
    @DisplayName("2K95_A – pair (0,28): authSeqId are the PDB numbers 93 and 121, not serials 1 and 29")
    void test2K95_A_authSeqIdDiffersFromSerial_0_28() throws Exception {
        // Line: "1 93 G ? A 29 121 C ? A W:WC BP 0.21"
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.2K95_A.out"));
        Pair pair = findPair(s, 0, 28);
        assertNotNull(pair, "Expected pair (0,28)");
        assertEquals(93, authSeqIdAt(pair, 0));
        assertEquals(121, authSeqIdAt(pair, 28));
    }

    @Test
    @DisplayName("4PLX_B – pair (60,50): authSeqId 64 and 51 (serial 61 -> PDB 64, serial 51 -> PDB 51)")
    void test4PLX_B_authSeqIdDiffersFromSerial() throws Exception {
        // Line: "61 64 A ? B 51 51 C ? B s:sC BP 1.10"
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.4PLX_B.out"));
        Pair pair = findPair(s, 60, 50);
        assertNotNull(pair, "Expected pair (60,50)");
        assertEquals(64, authSeqIdAt(pair, 60));
        assertEquals(51, authSeqIdAt(pair, 50));
    }

    @Test
    @DisplayName("1YMO_A – regression: serial == PDB number, so authSeqId == pos + 1 for every residue")
    void test1YMO_A_authSeqIdEqualsPositionPlusOne() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.1YMO_A.out"));
        assertFalse(s.getPairs().isEmpty());
        for (Pair p : s.getPairs()) {
            assertEquals(p.getPos1() + 1, p.getResidue1().getAuthSeqId(), "residue1 of " + p);
            assertEquals(p.getPos2() + 1, p.getResidue2().getAuthSeqId(), "residue2 of " + p);
        }
    }

    // -------------------------------------------------------------------------
    // task #32: the "?" in the insertion code column is not stored (insertionCode == null)
    // -------------------------------------------------------------------------

    /** Every residue of every pair: insertionCode null, chain and number still set. */
    private void assertNoInsertionCode(String resourceName, String expectedChain) throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource(resourceName));
        assertFalse(s.getPairs().isEmpty(), resourceName);
        for (Pair p : s.getPairs()) {
            for (ResidueId r : new ResidueId[] { p.getResidue1(), p.getResidue2() }) {
                assertNotNull(r, "residue of " + p);
                assertNull(r.getInsertionCode(), "insertionCode of " + r);
                assertNotNull(r.getAuthAsymId(), "authAsymId of " + r);
                assertNotNull(r.getAuthSeqId(), "authSeqId of " + r);
                if (expectedChain != null) {
                    assertEquals(expectedChain, r.getAuthAsymId());
                }
            }
        }
    }

    @Test
    @DisplayName("4PLX_B – no pair residue has an insertionCode; authAsymId 'B' and authSeqId still set")
    void test4PLX_B_insertionCodeIsNull() throws Exception {
        // In the file the chain column is "B" on every data line and the insertion column is "?"
        assertNoInsertionCode("4PLX_B.4PLX_B.out", "B");
    }

    @Test
    @DisplayName("4PLX_C – no pair residue has an insertionCode; authAsymId 'C' and authSeqId still set")
    void test4PLX_C_insertionCodeIsNull() throws Exception {
        assertNoInsertionCode("4PLX_C.4PLX_C.out", "C");
    }

    @Test
    @DisplayName("all bpnet fixtures (1YMO_A, 2K95_A, 2M8K_A, 4PLX_A, 4PLX_B, 4PLX_C) – no residue of any pair has an insertionCode")
    void allBpnetFixtures_noInsertionCode() throws Exception {
        String[][] fixtures = {
            { "1YMO_A.1YMO_A.out", "A" },
            { "2K95_A.2K95_A.out", "A" },
            { "2M8K_A.2M8K_A.out", "A" },
            { "4PLX_A.4PLX_A.out", "A" },
            { "4PLX_B.4PLX_B.out", "B" },
            { "4PLX_C.4PLX_C.out", "C" },
        };
        for (String[] f : fixtures) {
            assertNoInsertionCode(f[0], f[1]);
        }
    }

    // -------------------------------------------------------------------------
    // Order of the pairs: the pairs reach the model in the order in which the file lists them
    // -------------------------------------------------------------------------

    @Test
    @DisplayName("4PLX_B – the first six pairs are in the order of the file")
    void test4PLX_B_firstPairsInFileOrder() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.4PLX_B.out"));
        List<Pair> pairs = s.getPairs();
        // Read by hand on 4PLX_B.4PLX_B.out. The serial numbers (1-based) of the first bonds, in order of
        // appearance: 2-54 W:WC, 4-52 W:WC, 5-51 W:WC, 6-50 W:WC and then, on the same line, 6-62 s:sT,
        // 8-64 W:HC. Positions are the serial numbers minus one; s:sT is tSS and W:HC is cWH.
        int[][] expected = { { 1, 53 }, { 3, 51 }, { 4, 50 }, { 5, 49 }, { 5, 61 }, { 7, 63 } };
        BondType[] expectedTypes = {
            BondType.LEONTIS_WESTHOF_cWW,
            BondType.LEONTIS_WESTHOF_cWW,
            BondType.LEONTIS_WESTHOF_cWW,
            BondType.LEONTIS_WESTHOF_cWW,
            BondType.LEONTIS_WESTHOF_tSS,
            BondType.LEONTIS_WESTHOF_cWH,
        };
        assertTrue(pairs.size() >= expected.length);
        for (int i = 0; i < expected.length; i++) {
            assertEquals(expected[i][0], pairs.get(i).getPos1(), "pos1 of pair " + i);
            assertEquals(expected[i][1], pairs.get(i).getPos2(), "pos2 of pair " + i);
            assertEquals(expectedTypes[i], pairs.get(i).getType(), "type of pair " + i);
        }
    }

    /**
     * Independent oracle: reads the file line by line, without the parser. Each data line has the five columns of
     * the residue (serial number, number in the PDB, name, insertion code, chain) followed by groups of eight
     * columns for each bond (serial number of the partner, number, name, insertion code, chain, bond type,
     * BP/TP, e-value). A bond is kept the first time its key appears. The key is (smaller serial, larger serial,
     * family, nucleotide labels). The family is the orientation (C or T) and the two edges, with W, H and S written
     * as the file writes them (also +, g and z, in lower case too) and put in the order W, H, S: the text of the
     * bond is not enough, because the same pair is listed again from the other residue with the edges swapped
     * (W:HC and H:WC are both cWH). The nucleotide labels are the ones that the parser gives to a pair: for the
     * residue of the line the name if it has one character, otherwise N; for the partner the name as it is. Two
     * bonds with the same positions and family but different labels are therefore two pairs, as they are today
     * (it happens with the modified residues, such as A23, which are N on one side and A23 on the other).
     * Returns the {@code (pos1, pos2)} of the kept bonds (serial numbers minus one), in order of appearance.
     */
    private List<int[]> oraclePairs(String resourceName) throws Exception {
        String text;
        try (InputStream is = resource(resourceName)) {
            text = new String(is.readAllBytes(), StandardCharsets.UTF_8);
        }
        List<int[]> result = new ArrayList<>();
        Set<String> seen = new HashSet<>();
        for (String line : text.split("\\R")) {
            if (line.isBlank() || line.startsWith("#")) {
                continue;
            }
            String[] t = line.trim().split("\\s+");
            int serial = Integer.parseInt(t[0]);
            for (int i = 5; i + 8 <= t.length; i += 8) {
                int partner = Integer.parseInt(t[i]);
                String bond = t[i + 5];
                char first = "WHS".indexOf(oracleEdge(bond.charAt(0))) <= "WHS".indexOf(oracleEdge(bond.charAt(2)))
                    ? oracleEdge(bond.charAt(0))
                    : oracleEdge(bond.charAt(2));
                char second = first == oracleEdge(bond.charAt(0)) ? oracleEdge(bond.charAt(2)) : oracleEdge(bond.charAt(0));
                String family = Character.toUpperCase(bond.charAt(3)) + "" + first + second;
                String label1 = t[2].length() > 1 ? "N" : t[2];
                String label2 = t[i + 2];
                String labels = label1.compareTo(label2) <= 0 ? label1 + "/" + label2 : label2 + "/" + label1;
                String key = Math.min(serial, partner) + "," + Math.max(serial, partner) + "," + family + "," + labels;
                if (seen.add(key)) {
                    result.add(new int[] { serial - 1, partner - 1 });
                }
            }
        }
        return result;
    }

    private static char oracleEdge(char edge) {
        switch (Character.toUpperCase(edge)) {
            case 'W':
            case '+':
                return 'W';
            case 'H':
            case 'G':
                return 'H';
            case 'S':
            case 'Z':
                return 'S';
            default:
                return edge;
        }
    }

    @Test
    @DisplayName("all bpnet fixtures – the order of the pairs is the order of an independent reading of the file")
    void allBpnetFixtures_pairsInFileOrder() throws Exception {
        String[] fixtures = {
            "1YMO_A.1YMO_A.out",
            "2K95_A.2K95_A.out",
            "2M8K_A.2M8K_A.out",
            "4PLX_A.4PLX_A.out",
            "4PLX_B.4PLX_B.out",
            "4PLX_C.4PLX_C.out",
        };
        for (String fixture : fixtures) {
            List<int[]> oracle = oraclePairs(fixture);
            List<Pair> pairs = parser.parse(resource(fixture)).getPairs();
            assertEquals(oracle.size(), pairs.size(), "number of pairs of " + fixture);
            for (int i = 0; i < oracle.size(); i++) {
                assertEquals(oracle.get(i)[0], pairs.get(i).getPos1(), "pos1 of pair " + i + " of " + fixture);
                assertEquals(oracle.get(i)[1], pairs.get(i).getPos2(), "pos2 of pair " + i + " of " + fixture);
            }
        }
    }

    @Test
    @DisplayName("canonical BPSEQ – with two cWW on the same position the partner kept is the first one in the file (synthetic input)")
    void canonicalBpseq_firstCwwInFileOrderIsKept() throws Exception {
        // SYNTHETIC input, not a real bpnet output: no real fixture has a residue in two cWW pairs. The format is
        // the one of 4PLX_B (a line with two bonds, as line 6 of that file). Residues 1..8 are G, 9..24 are C.
        // Each G is cWW-paired, on its own line and in this order, with the C 8 + i and then with the C 16 + i.
        StringBuilder file = new StringBuilder("#HEADER   synthetic bpnet-like file: eight G, each with two cWW partners\n");
        for (int i = 1; i <= 8; i++) {
            file.append(String.format("%6d %7d   G ? A %6d %5d   C ? A    W:WC BP 0.10 %6d %5d   C ? A    W:WC BP 0.20%n", i, i, 8 + i, 8 + i, 16 + i, 16 + i));
        }
        for (int i = 9; i <= 24; i++) {
            file.append(String.format("%6d %7d   C ? A   %n", i, i));
        }
        byte[] bytes = file.toString().getBytes(StandardCharsets.UTF_8);

        assertEquals(16, parser.parse(new ByteArrayInputStream(bytes)).getPairs().size());

        String bpseq = new RnaUnifier().process(new ByteArrayInputStream(bytes), ToolType.BPNET, OutputFormat.BPSEQ);
        List<String> rows = bpseq.lines().toList();
        assertEquals(24, rows.size());
        for (int i = 1; i <= 8; i++) {
            assertEquals(i + " G " + (8 + i), rows.get(i - 1), "row of the G " + i);
            assertEquals((8 + i) + " C " + i, rows.get(8 + i - 1), "row of the first C of the G " + i);
            assertEquals((16 + i) + " C 0", rows.get(16 + i - 1), "row of the second C of the G " + i + " (its pair is discarded)");
        }
    }
}
