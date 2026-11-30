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

import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import java.io.InputStream;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

@DisplayName("McAnnotateParser – mc-annotate output")
class McAnnotateParserTest {

    private McAnnotateParser parser;

    @BeforeEach
    void setUp() {
        parser = new McAnnotateParser();
    }

    private InputStream resource(String resourceName) {
        InputStream is = getClass()
            .getClassLoader()
            .getResourceAsStream("rna-output/mc-annotate/txt/" + resourceName);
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

    private Pair getPair(List<Pair> pairs, int pos1, int pos2) {
        return pairs
            .stream()
            .filter(p -> (p.getPos1() == pos1 && p.getPos2() == pos2) || (p.getPos1() == pos2 && p.getPos2() == pos1))
            .findFirst()
            .orElse(null);
    }

    // =========================================================================
    // 1YMO_A.txt
    // =========================================================================
    @Test
    @DisplayName("1YMO_A – sequence length 47")
    void test1YMO_A_sequenceLength() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.txt"));
        assertEquals(47, s.getSequence().length());
        assertEquals('G', s.getSequence().charAt(0));
        assertEquals('A', s.getSequence().charAt(46));
    }

    @Test
    @DisplayName("1YMO_A – total base pairs (55, including adjacent stackings)")
    void test1YMO_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.txt"));
        assertEquals(55, s.getPairs().size());
    }

    @Test
    @DisplayName("1YMO_A – canonical (cWW) count (16)")
    void test1YMO_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.txt"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(16, cww);
        assertEquals(cww, s.getCanonical().size());
    }

    @Test
    @DisplayName("1YMO_A – specific pairs and bond types")
    void test1YMO_A_specificPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.txt"));
        // A1-A29 -> indices 0,28 -> cWW
        assertTrue(containsPair(s.getPairs(), 0, 28));
        Pair p = getPair(s.getPairs(), 0, 28);
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, p.getType());

        // A6-A36 -> indices 5,35 -> "G-A Ss/Ww pairing parallel trans X" -> tWS
        assertTrue(containsPair(s.getPairs(), 5, 35));
        p = getPair(s.getPairs(), 5, 35);
        assertEquals(BondType.LEONTIS_WESTHOF_tWS, p.getType());

        // A7-A37 -> indices 6,36 -> "U-A Ww/Hh pairing parallel cis XXIII" -> cWH
        assertTrue(containsPair(s.getPairs(), 6, 36));
        p = getPair(s.getPairs(), 6, 36);
        assertEquals(BondType.LEONTIS_WESTHOF_cWH, p.getType());
    }

    // =========================================================================
    // 2K95_A.txt
    // =========================================================================
    @Test
    @DisplayName("2K95_A – sequence length 48")
    void test2K95_A_sequenceLength() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.txt"));
        assertEquals(48, s.getSequence().length());
    }

    @Test
    @DisplayName("2K95_A – total base pairs (56, including adjacent stackings)")
    void test2K95_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.txt"));
        assertEquals(56, s.getPairs().size());
    }

    @Test
    @DisplayName("2K95_A – canonical count (15)")
    void test2K95_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.txt"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(15, cww);
    }

    @Test
    @DisplayName("2K95_A – tWS pair exists (A98-A172)")
    void test2K95_A_tWS() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A.txt"));
        boolean hasTWS = s
            .getPairs()
            .stream()
            .anyMatch(p -> p.getType() == BondType.LEONTIS_WESTHOF_tWS);
        assertTrue(hasTWS);
    }

    // =========================================================================
    // 2M8K_A.txt
    // =========================================================================
    @Test
    @DisplayName("2M8K_A – sequence length 48")
    void test2M8K_A_sequenceLength() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A.txt"));
        assertEquals(48, s.getSequence().length());
    }

    @Test
    @DisplayName("2M8K_A – total base pairs (59, including adjacent stackings)")
    void test2M8K_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A.txt"));
        assertEquals(59, s.getPairs().size());
    }

    @Test
    @DisplayName("2M8K_A – canonical count (17)")
    void test2M8K_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A.txt"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(17, cww);
    }

    // =========================================================================
    // 4PLX_A.txt (with uncommon residues GTP and A23)
    // =========================================================================
    @Test
    @DisplayName("4PLX_A – sequence length 76, uncommon residues mapped")
    void test4PLX_A_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A.txt"));
        assertEquals(76, s.getSequence().length());
        assertEquals('N', s.getSequence().charAt(0)); // GTP → N
        assertEquals('N', s.getSequence().charAt(75)); // A23 → N
    }

    @Test
    @DisplayName("4PLX_A – total base pairs (96, including adjacent stackings)")
    void test4PLX_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A.txt"));
        assertEquals(96, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_A – canonical count (23)")
    void test4PLX_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A.txt"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(23, cww);
    }

    // =========================================================================
    // 4PLX_B.txt
    // =========================================================================
    @Test
    @DisplayName("4PLX_B – sequence length 73")
    void test4PLX_B_sequenceLength() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.txt"));
        assertEquals(73, s.getSequence().length());
    }

    @Test
    @DisplayName("4PLX_B – total base pairs (88, including adjacent stackings)")
    void test4PLX_B_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.txt"));
        assertEquals(88, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_B – canonical count (22)")
    void test4PLX_B_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B.txt"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(22, cww);
    }

    // =========================================================================
    // 4PLX_C.txt
    // =========================================================================
    @Test
    @DisplayName("4PLX_C – sequence length 71")
    void test4PLX_C_sequenceLength() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_C.txt"));
        assertEquals(71, s.getSequence().length());
    }

    @Test
    @DisplayName("4PLX_C – total base pairs (81, including adjacent stackings)")
    void test4PLX_C_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_C.txt"));
        assertEquals(81, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_C – canonical count (20)")
    void test4PLX_C_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_C.txt"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(20, cww);
    }

    // =========================================================================
    // Adjacent stackings (WP5 task #2 bug fix: enterAdjacentLine was missing)
    // =========================================================================
    @Test
    @DisplayName("1YMO_A – 'Adjacent stackings' section now produces STACKING pairs")
    void test1YMO_A_adjacentStackingsProduceStackingPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.txt"));
        // "A2-A3 : adjacent_5p upward pairing" -> indices 1,2
        Pair adjacentStack = getPair(s.getPairs(), 1, 2);
        assertNotNull(adjacentStack, "Expected a pair for the adjacent stacking A2-A3");
        boolean hasStackingForPair12 = s
            .getPairs()
            .stream()
            .anyMatch(p -> ((p.getPos1() == 1 && p.getPos2() == 2) || (p.getPos1() == 2 && p.getPos2() == 1)) && p.getType() == BondType.STACKING);
        assertTrue(hasStackingForPair12, "A2-A3 should have a STACKING interaction from the Adjacent stackings section");
    }

    @Test
    @DisplayName("1YMO_A – A2-A3 also carries a separate (non-stacking) Base-pairs annotation")
    void test1YMO_A_adjacentPairAlsoHasBasePairAnnotation() throws Exception {
        // mc-annotate reports A2-A3 twice: once as a stacking (Adjacent stackings) and once
        // with its own edge annotation in Base-pairs ("G-G O2'/C8 ... adjacent_5p upward pairing",
        // which has no cis/trans token and therefore normalizes to BondType.UNKNOWN). Both are
        // legitimate, distinct interactions for the same two residues.
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.txt"));
        long distinctTypesForPair12 = s
            .getPairs()
            .stream()
            .filter(p -> (p.getPos1() == 1 && p.getPos2() == 2) || (p.getPos1() == 2 && p.getPos2() == 1))
            .map(Pair::getType)
            .distinct()
            .count();
        assertEquals(2, distinctTypesForPair12, "A2-A3 should carry two distinct interaction types (STACKING and UNKNOWN)");
    }

    // =========================================================================
    // Global consistency checks
    // =========================================================================
    @Test
    @DisplayName("All files – no duplicate (position, type) pairs")
    void testNoDuplicatePairs() throws Exception {
        // Keyed on (pos1, pos2, type) rather than just (pos1, pos2): mc-annotate can legitimately
        // report two different interactions for the same residue pair — e.g. a stacking annotation
        // in "Adjacent stackings" and a separate (possibly non-canonical/UNKNOWN) annotation for the
        // same two residues in "Base-pairs" (see 1YMO_A.txt, A2-A3). That is not a duplicate.
        String[] files = { "1YMO_A.txt", "2K95_A.txt", "2M8K_A.txt", "4PLX_A.txt", "4PLX_B.txt", "4PLX_C.txt" };
        for (String file : files) {
            ExtendedRNASecondaryStructure s = parser.parse(resource(file));
            Set<String> keys = new HashSet<>();
            for (Pair p : s.getPairs()) {
                String key = Math.min(p.getPos1(), p.getPos2()) + "_" + Math.max(p.getPos1(), p.getPos2()) + "_" + p.getType();
                assertFalse(keys.contains(key), "Duplicate pair in " + file + ": " + key);
                keys.add(key);
            }
        }
    }

    // =========================================================================
    // WP5 task #3: chain identifier and tool-reported residue number
    // =========================================================================
    @Test
    @DisplayName("1YMO_A – A1-A29 carries chain 'A' and authSeqId 1/29 on its ResidueId")
    void test1YMO_A_residueIdPopulated() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.txt"));
        Pair pair = getPair(s.getPairs(), 0, 28);
        assertNotNull(pair, "Expected pair (0,28)");
        assertNotNull(pair.getResidue1());
        assertNotNull(pair.getResidue2());
        assertEquals("A", pair.getResidue1().getAuthAsymId());
        assertEquals("A", pair.getResidue2().getAuthAsymId());
        // getResidue1()/getResidue2() reflect PAIR_ID order (e.g. "A1-A29"), not pos1/pos2 order.
        Set<Integer> authSeqIds = Set.of(pair.getResidue1().getAuthSeqId(), pair.getResidue2().getAuthSeqId());
        assertEquals(Set.of(1, 29), authSeqIds);
    }

    @Test
    @DisplayName("1YMO_A – A1-A29 residueName matches the raw single-letter token from the residue section")
    void test1YMO_A_rawResidueNamePopulated() throws Exception {
        // No mc-annotate sample has a modified residue (e.g. the "GTP" at position 1 in the
        // 4PLX_* files) that actually participates in a base-pair or stacking line — GTP is
        // always isolated in the residue section, never referenced by any PAIR_ID. So this only
        // confirms residueName is correctly wired for standard residues (raw == normalised here
        // since "G" has no truncation to apply); the "raw differs from normalised" case for
        // mc-annotate specifically relies on the same rawResidueNameByIndex mechanism already
        // exercised with real modified-residue data for RNAview/FR3D/x3dna.
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.txt"));
        Pair pair = getPair(s.getPairs(), 0, 28);
        assertNotNull(pair, "Expected pair (0,28)");
        assertEquals(pair.getNucleotide1(), pair.getResidue1().getResidueName());
        assertEquals(pair.getNucleotide2(), pair.getResidue2().getResidueName());
    }
}
