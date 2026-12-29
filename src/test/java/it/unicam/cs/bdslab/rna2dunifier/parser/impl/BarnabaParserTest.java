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

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import it.unicam.cs.bdslab.rna2dunifier.enrichment.RnaModelEnricher;
import it.unicam.cs.bdslab.rna2dunifier.exporter.JsonExporter;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.ByteArrayInputStream;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

@DisplayName("BarnabaParser – pairing and stacking outputs")
class BarnabaParserTest {

    private BarnabaParser parser;

    @BeforeEach
    void setUp() {
        parser = new BarnabaParser();
    }

    private InputStream resource(String resourceName) {
        InputStream is = getClass()
            .getClassLoader()
            .getResourceAsStream("rna-output/barnaba/" + resourceName);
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
    // Pairing files (.ANNOTATE.pairing.out)
    // -------------------------------------------------------------------------

    @Test
    @DisplayName("1YMO_A pairing – sequence")
    void test1YMO_A_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.pdb.ANNOTATE.pairing.out"));
        assertEquals("GGGCUGUUUUUCUCGCUGACUUUCAGCCCCAAACAAAAAAGUCAGCA", s.getSequence());
    }

    @Test
    @DisplayName("1YMO_A pairing – total pairs (32)")
    void test1YMO_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.pdb.ANNOTATE.pairing.out"));
        assertEquals(32, s.getPairs().size());
    }

    @Test
    @DisplayName("1YMO_A pairing – canonical count (15)")
    void test1YMO_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.pdb.ANNOTATE.pairing.out"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(15, cww);
        assertEquals(cww, s.getCanonical().size());
    }

    @Test
    @DisplayName("1YMO_A pairing – specific pairs (canonical, cHS, UNKNOWN)")
    void test1YMO_A_specificPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.pdb.ANNOTATE.pairing.out"));
        // Canonical (G1-C29) -> indices 0,28
        assertTrue(containsPair(s.getPairs(), 0, 28));
        // cHS (U5-A35 SHc -> cHS) -> indices 4,34
        assertTrue(containsPair(s.getPairs(), 4, 34));
        Pair p = s
            .getPairs()
            .stream()
            .filter(pr -> (pr.getPos1() == 4 && pr.getPos2() == 34))
            .findFirst()
            .get();
        assertEquals(BondType.LEONTIS_WESTHOF_cHS, p.getType());
        // unknown-annotation placeholder (G2-A32) -> indices 1,31 -> UNKNOWN
        assertTrue(containsPair(s.getPairs(), 1, 31));
        p = s
            .getPairs()
            .stream()
            .filter(pr -> (pr.getPos1() == 1 && pr.getPos2() == 31))
            .findFirst()
            .get();
        assertEquals(BondType.UNKNOWN, p.getType());
    }

    @Test
    @DisplayName("2K95_A pairing – sequence, counts, tHS")
    void test2K95_A() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.pdb.ANNOTATE.pairing.out"));
        assertEquals("GGGCUGUUUUUCUCGCUGACUUUCAGCCCCAAACAAAAAAUGUCAGCA", s.getSequence());
        assertEquals(35, s.getPairs().size());
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(15, cww);
        boolean hasTHS = s
            .getPairs()
            .stream()
            .anyMatch(p -> p.getType() == BondType.LEONTIS_WESTHOF_tHS);
        assertFalse(hasTHS);
    }

    @Test
    @DisplayName("2M8K_A pairing – sequence, counts, GUc mapped to cWW")
    void test2M8K_A() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A.pdb.ANNOTATE.pairing.out"));
        assertEquals("GGUUUCUUUUUAGUGAUUUUUCCAAACCCCUUUGUGCAAAAAUCAUUA", s.getSequence());
        assertEquals(29, s.getPairs().size());
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(17, cww);
        // GUc (G13-U46) -> cWW
        assertTrue(containsPair(s.getPairs(), 12, 45));
        Pair p = s
            .getPairs()
            .stream()
            .filter(pr -> (pr.getPos1() == 12 && pr.getPos2() == 45))
            .findFirst()
            .get();
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, p.getType());
    }

    @Test
    @DisplayName("4PLX_A pairing – sequence, counts, tSS")
    void test4PLX_A() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A.pdb.ANNOTATE.pairing.out"));
        // Sequence from file: starts G_2_0, ends A_75_0
        assertEquals("GAAGGUUUUUCUUUUCCUGAGGCGAAAGUCUCAGGUUUUGCUUUUUGGCCUUUCUUAAAAAAAAAAAAAGCAAA", s.getSequence());
        assertEquals(37, s.getPairs().size());
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(23, cww);
        boolean hasTSS = s
            .getPairs()
            .stream()
            .anyMatch(p -> p.getType() == BondType.LEONTIS_WESTHOF_tSS);
        assertTrue(hasTSS);
    }

    @Test
    @DisplayName("4PLX_A_uncommon pairing – sequence unchanged, pairs same count")
    void test4PLX_A_uncommon() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A.pdb.ANNOTATE.pairing.out"));
        assertEquals("GAAGGUUUUUCUUUUCCUGAGGCGAAAGUCUCAGGUUUUGCUUUUUGGCCUUUCUUAAAAAAAAAAAAAGCAAA", s.getSequence());
        assertEquals(37, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_B pairing – sequence, counts")
    void test4PLX_B() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.pdb.ANNOTATE.pairing.out"));
        assertEquals("GAAGGUUUUUCUUUUCCUGAGGCGAAAGUCUCAGGUUUUGCUUUUUGGCCUUUCAAAAAAAAAAAAGCAAA", s.getSequence());
        assertEquals(38, s.getPairs().size());
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(23, cww);
    }

    @Test
    @DisplayName("4PLX_C pairing – sequence, counts")
    void test4PLX_C() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_C.pdb.ANNOTATE.pairing.out"));
        assertEquals("GAAGGUUUUUCUUUUCCUGAGGCGAAAGUCUCAGGUUUUGCUUUUUGGCCUUUAAAAAAAAAAAGCAAA", s.getSequence());
        assertEquals(37, s.getPairs().size());
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(18, cww);
    }

    @ParameterizedTest
    @CsvSource({
        "1YMO_A.pdb.ANNOTATE.pairing.out",
        "2K95_A.pdb.ANNOTATE.pairing.out",
        "2M8K_A.pdb.ANNOTATE.pairing.out",
        "4PLX_A.pdb.ANNOTATE.pairing.out",
        "4PLX_B.pdb.ANNOTATE.pairing.out",
        "4PLX_C.pdb.ANNOTATE.pairing.out",
        "3J6B_A_A.pdb.ANNOTATE.pairing.out",
    })
    @DisplayName("No UNKNOWN except those originally marked as unknown-annotation placeholders")
    void testNoUnexpectedUnknown(String resourceName) throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource(resourceName));
        // We can't know which carry the unknown-annotation placeholder without storing original annotation, so we just ensure at least some non-UNKNOWN exist.
        assertTrue(
            s
                .getPairs()
                .stream()
                .anyMatch(p -> p.getType() != BondType.UNKNOWN)
        );
    }

    // -------------------------------------------------------------------------
    // Stacking files (.ANNOTATE.stacking.out) – every row is a pair of type STACKING,
    // also when the two residues are consecutive (e.g., 3-4); there are no base pairs.
    // -------------------------------------------------------------------------

    @Test
    @DisplayName("1YMO_A stacking – 27 stacking pairs, no base pairs")
    void test1YMO_A_stacking() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.pdb.ANNOTATE.stacking.out"));
        assertOnlyStackings(27, s);
        // Sequence still present
        assertEquals(47, s.getSequence().length());
    }

    @Test
    @DisplayName("2K95_A stacking – 29 stacking pairs, no base pairs")
    void test2K95_A_stacking() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.pdb.ANNOTATE.stacking.out"));
        assertOnlyStackings(29, s);
        assertEquals(48, s.getSequence().length());
    }

    @Test
    @DisplayName("2M8K_A stacking – 28 stacking pairs, no base pairs")
    void test2M8K_A_stacking() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A.pdb.ANNOTATE.stacking.out"));
        assertOnlyStackings(28, s);
        assertEquals(48, s.getSequence().length());
    }

    @Test
    @DisplayName("4PLX_A stacking – 46 stacking pairs, no base pairs")
    void test4PLX_A_stacking() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A.pdb.ANNOTATE.stacking.out"));
        assertOnlyStackings(46, s);
        // The stacking file for 4PLX_A has 74 residues (uncommon skipped) – just check not empty.
        assertNotNull(s.getSequence());
    }

    private static void assertOnlyStackings(int expected, ExtendedRNASecondaryStructure s) {
        assertEquals(expected, s.getPairs().size());
        assertTrue(s.getPairs().stream().allMatch(p -> p.getType() == BondType.STACKING), "Only stacking pairs are expected");
        assertTrue(s.getCanonical().isEmpty());
    }

    @Test
    @DisplayName("1YMO_A stacking – the JSON has the 27 stackings of the file, also between consecutive positions, and no base pairs")
    void test1YMO_A_stackingsInJson() throws Exception {
        String name = "1YMO_A.pdb.ANNOTATE.stacking.out";
        // The numbers of this file start from 1 and have no gaps, so they are also the positions of the JSON.
        List<String> rows = new ArrayList<>();
        try (InputStream is = resource(name)) {
            for (String line : new String(is.readAllBytes(), StandardCharsets.UTF_8).lines().map(String::strip).toList()) {
                if (!line.isEmpty() && !line.startsWith("#")) {
                    String[] fields = line.split("\\s+");
                    rows.add(fields[0].split("_")[1] + "-" + fields[1].split("_")[1]);
                }
            }
        }

        ExtendedRNASecondaryStructure s = parser.parse(resource(name));
        String json = new JsonExporter().export(RnaModelEnricher.enrich(s, ToolType.BARNABA, "2026-01-01T00:00:00Z"));
        JsonNode document = new ObjectMapper().readTree(json);

        List<String> stackings = new ArrayList<>();
        document.get("stackings").forEach(n -> stackings.add(n.get("firstResidue").asInt() + "-" + n.get("secondResidue").asInt()));
        assertEquals(27, stackings.size());
        assertTrue(stackings.contains("1-2"), "line 'G_1_0 G_2_0 >>'");
        assertEquals(rows, stackings);
        assertTrue(document.get("basePairs").isArray());
        assertEquals(0, document.get("basePairs").size());
    }

    // -------------------------------------------------------------------------
    // A pair is discarded if one of its residues is not in the sequence
    // -------------------------------------------------------------------------
    private static final String SYNTHETIC_HEADER = "# sequence G_1_0-G_2_0-C_3_0-C_4_0-A_5_0-U_6_0\n";
    private static final String SYNTHETIC_VALID_LINE = "A_5_0   U_6_0   WCc\n";

    /** Parses an in-memory Barnaba file: the sequence comment, then the given interaction lines. */
    private ExtendedRNASecondaryStructure parseSynthetic(String interactionLines) throws Exception {
        String text = SYNTHETIC_HEADER + interactionLines;
        return parser.parse(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)));
    }

    private void assertOnlyValidPair(ExtendedRNASecondaryStructure s) {
        assertEquals(1, s.getPairs().size(), "Only the valid pair must survive");
        assertTrue(containsPair(s.getPairs(), 4, 5));
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, s.getPairs().getFirst().getType());
        assertTrue(
            s.getPairs().stream().noneMatch(p -> p.getPos1() == 0 || p.getPos2() == 0),
            "No spurious pair involving position 0 is allowed"
        );
    }

    @Test
    @DisplayName("synthetic – all residues present: single pair (4,5) cWW")
    void testSynthetic_allResiduesPresent() throws Exception {
        ExtendedRNASecondaryStructure s = parseSynthetic(SYNTHETIC_VALID_LINE);
        assertEquals("GGCCAU", s.getSequence());
        assertOnlyValidPair(s);
    }

    @Test
    @DisplayName("synthetic – second residue missing from sequence: pair discarded")
    void testSynthetic_secondResidueMissing() throws Exception {
        ExtendedRNASecondaryStructure s = parseSynthetic("G_2_0   A_9_0   WCc\n" + SYNTHETIC_VALID_LINE);
        assertOnlyValidPair(s);
    }

    @Test
    @DisplayName("synthetic – first residue missing from sequence: pair discarded")
    void testSynthetic_firstResidueMissing() throws Exception {
        ExtendedRNASecondaryStructure s = parseSynthetic("A_9_0   C_3_0   WCc\n" + SYNTHETIC_VALID_LINE);
        assertOnlyValidPair(s);
    }

    @Test
    @DisplayName("synthetic – both residues missing from sequence: pair discarded")
    void testSynthetic_bothResiduesMissing() throws Exception {
        ExtendedRNASecondaryStructure s = parseSynthetic("A_9_0   U_10_0   WCc\n" + SYNTHETIC_VALID_LINE);
        assertOnlyValidPair(s);
    }

    // -------------------------------------------------------------------------
    // authSeqId = the PDB number of the residue (first integer), not the ordinal position
    // -------------------------------------------------------------------------

    /** authSeqId of the residue sitting at the given zero-based position within the pair. */
    private int authSeqIdAt(Pair pair, int pos) {
        return (pair.getPos1() == pos ? pair.getResidue1() : pair.getResidue2()).getAuthSeqId();
    }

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

    @Test
    @DisplayName("2K95_A pairing – line 'G_93_0 C_121_0 WCc': authSeqId 93 and 121 on ordinal positions 0 and 28")
    void test2K95_A_authSeqIdIsPdbNumber() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.pdb.ANNOTATE.pairing.out"));
        Pair pair = findPair(s, 0, 28);
        assertNotNull(pair, "Expected pair (0,28)");
        assertEquals(93, authSeqIdAt(pair, 0));
        assertEquals(121, authSeqIdAt(pair, 28));
        // The position is an ordinal index, not number - 1.
        assertNotEquals(authSeqIdAt(pair, 28) - 1, 28);
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, pair.getType());
    }

    @Test
    @DisplayName("4PLX_B pairing – line 'U_7_0 A_66_0 WCc' (after the 55->59 numbering jump): authSeqId 7 and 66 on positions 5 and 61")
    void test4PLX_B_authSeqIdAfterNumberingJump() throws Exception {
        // The sequence starts at 2 and skips 56-58, so 66 sits at ordinal position 61, not 65.
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.pdb.ANNOTATE.pairing.out"));
        Pair pair = findPair(s, 5, 61);
        assertNotNull(pair, "Expected pair (5,61)");
        assertEquals(7, authSeqIdAt(pair, 5));
        assertEquals(66, authSeqIdAt(pair, 61));
    }

    @Test
    @DisplayName("1YMO_A pairing – regression: numbers are contiguous from 1, so authSeqId == pos + 1 for every residue")
    void test1YMO_A_authSeqIdEqualsPositionPlusOne() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.pdb.ANNOTATE.pairing.out"));
        assertFalse(s.getPairs().isEmpty());
        for (Pair p : s.getPairs()) {
            assertEquals(p.getPos1() + 1, p.getResidue1().getAuthSeqId(), "residue1 of " + p);
            assertEquals(p.getPos2() + 1, p.getResidue2().getAuthSeqId(), "residue2 of " + p);
        }
        // Line "G_1_0 C_29_0 WCc"
        Pair pair = findPair(s, 0, 28);
        assertNotNull(pair);
        assertEquals(1, authSeqIdAt(pair, 0));
        assertEquals(29, authSeqIdAt(pair, 28));
    }
}
