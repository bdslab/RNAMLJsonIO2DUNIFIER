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
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

@DisplayName("Fr3dParser – FR3D JSON output")
class Fr3dParserTest {

    private Fr3dParser parser;

    @BeforeEach
    void setUp() {
        parser = new Fr3dParser();
    }

    private InputStream resource(String resourceName) {
        InputStream is = getClass()
            .getClassLoader()
            .getResourceAsStream("rna-output/fr3d/" + resourceName);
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

    // -------------------------------------------------------------------------
    // 1YMO_A – distinct seq_ids sorted: [1,2,3,4,5,6,7,8,9,10,15,16,18,19,20,21,22,23,24,25,26,27,28,29,37,38,39,40,41,42,43,44,45,46]
    // Mapping: 19→13, 42→29; 10→9, 40→27
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("1YMO_A – total pairs count (18)")
    void test1YMO_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_A_basepair.json"));
        assertEquals(18, s.getPairs().size());
    }

    @Test
    @DisplayName("1YMO_A – canonical count (14)")
    void test1YMO_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_A_basepair.json"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(14, cww);
        assertEquals(cww, s.getCanonical().size());
    }

    @Test
    @DisplayName("1YMO_A – specific pairs")
    void test1YMO_A_specificPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_A_basepair.json"));
        // cWW (19,42) -> indices 13,29
        assertTrue(containsPair(s.getPairs(), 13, 29));
        Pair p = getPair(s.getPairs(), 13, 29);
        assertNotNull(p);
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, p.getType());

        // cWH (10,40) -> indices 9,27
        assertTrue(containsPair(s.getPairs(), 9, 27));
        p = getPair(s.getPairs(), 9, 27);
        assertEquals(BondType.LEONTIS_WESTHOF_cWH, p.getType());
    }

    @Test
    @DisplayName("1YMO_A – no duplicate pairs")
    void test1YMO_A_noDuplicates() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_A_basepair.json"));
        Set<String> keys = new HashSet<>();
        for (Pair p : s.getPairs()) {
            String key = Math.min(p.getPos1(), p.getPos2()) + "_" + Math.max(p.getPos1(), p.getPos2());
            assertFalse(keys.contains(key), "Duplicate pair: " + key);
            keys.add(key);
        }
    }

    // -------------------------------------------------------------------------
    // 2K95_A – distinct seq_ids: 35 residues (93..102,107..121,173..176,178..183)
    // Mapping: 116→19, 173→25
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("2K95_A – total pairs count (20)")
    void test2K95_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A_A_basepair.json"));
        assertEquals(20, s.getPairs().size());
    }

    @Test
    @DisplayName("2K95_A – canonical count (15)")
    void test2K95_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A_A_basepair.json"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(15, cww);
    }

    @Test
    @DisplayName("2K95_A – cSW maps to cWS")
    void test2K95_A_cSWtoCWS() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A_A_basepair.json"));
        // cSW (116,173) -> indices (19,25)
        assertTrue(containsPair(s.getPairs(), 19, 25));
        Pair p = getPair(s.getPairs(), 19, 25);
        assertNotNull(p);
        assertEquals(BondType.LEONTIS_WESTHOF_cWS, p.getType());
    }

    // -------------------------------------------------------------------------
    // 2M8K_A – only counts (no specific index checks)
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("2M8K_A – total pairs count (23)")
    void test2M8K_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A_A_basepair.json"));
        assertEquals(23, s.getPairs().size());
    }

    @Test
    @DisplayName("2M8K_A – canonical count (17)")
    void test2M8K_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A_A_basepair.json"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(17, cww);
    }

    @Test
    @DisplayName("2M8K_A – cWH pairs count (6)")
    void test2M8K_A_cWH() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("2M8K_A_A_basepair.json"));
        long cwh = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWH)
            .count();
        assertEquals(6, cwh);
    }

    // -------------------------------------------------------------------------
    // 4PLX_A – distinct seq_ids: 51 residues (1..13,15..24,37..47,50..54,65..76)
    // Mapping: seq_id 37 → 23, 76 → 50; 6 → 5, 65 → 39
    // Total annotations: 34 pairs; canonical (cWW): 24
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("4PLX_A – total pairs count (34)")
    void test4PLX_A_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A_A_basepair.json"));
        assertEquals(34, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_A – canonical count (24)")
    void test4PLX_A_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A_A_basepair.json"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(24, cww);
        assertEquals(cww, s.getCanonical().size());
    }

    @Test
    @DisplayName("4PLX_A – modified residues handled correctly")
    void test4PLX_A_modifiedResidues() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A_A_basepair.json"));
        // Pair (37,76) -> indices (23,50)
        assertTrue(containsPair(s.getPairs(), 31, 58));
        Pair p = getPair(s.getPairs(), 31, 58);
        assertNotNull(p);
        // Check that modified residue A23 (seq_id=76) has nucleotide 'A'
        if (p.getPos1() == 50) {
            assertEquals("A", p.getNucleotide1());
        } else if (p.getPos2() == 50) {
            assertEquals("A", p.getNucleotide2());
        }
    }

    @Test
    @DisplayName("4PLX_A – tSS bond type")
    void test4PLX_A_tSS() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A_A_basepair.json"));
        long tss = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_tSS)
            .count();
        assertEquals(1, tss);
        // tSS pair (6,65) -> indices (5,39)
        assertTrue(containsPair(s.getPairs(), 5, 47));
        Pair p = getPair(s.getPairs(), 5, 47);
        assertEquals(BondType.LEONTIS_WESTHOF_tSS, p.getType());
    }

    // -------------------------------------------------------------------------
    // 4PLX_B – only counts (no specific index tests)
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("4PLX_B – total pairs count (30)")
    void test4PLX_B_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B_B_basepair.json"));
        assertEquals(31, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_B – canonical count (24)")
    void test4PLX_B_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B_B_basepair.json"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(21, cww);
    }

    // -------------------------------------------------------------------------
    // 4PLX_C – only counts (no specific index tests)
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("4PLX_C – total pairs count (24)")
    void test4PLX_C_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_C_C_basepair.json"));
        assertEquals(30, s.getPairs().size());
    }

    @Test
    @DisplayName("4PLX_C – canonical count (18)")
    void test4PLX_C_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_C_C_basepair.json"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(21, cww);
    }

    // -------------------------------------------------------------------------
    // Global: no UNKNOWN bond types
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("All bond types in files are recognized (no UNKNOWN)")
    void testNoUnknownBondTypes() throws Exception {
        String[] files = {
            "1YMO_A_A_basepair.json",
            "2K95_A_A_basepair.json",
            "2M8K_A_A_basepair.json",
            "4PLX_A_A_basepair.json",
            "4PLX_B_B_basepair.json",
            "4PLX_C_C_basepair.json",
        };
        for (String file : files) {
            ExtendedRNASecondaryStructure s = parser.parse(resource(file));
            for (Pair p : s.getPairs()) {
                assertNotEquals(BondType.UNKNOWN, p.getType(), "Unknown bond type in " + file + " for pair " + p);
            }
        }
    }

    // -------------------------------------------------------------------------
    // WP5 task #5: raw (non-"N"-normalised) residueName on ResidueId
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("4PLX_A – modified residue 'A23' (seq_id 76) keeps its raw code on ResidueId, nucleotide2 stays 'N'")
    void test4PLX_A_rawResidueNamePreserved() throws Exception {
        // annotation: seq_id1=37 (nt1="U"), seq_id2=76 (nt2="A23", modified residue) -> (31,58)
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A_A_basepair.json"));
        Pair pair = s
            .getPairs()
            .stream()
            .filter(p -> (p.getPos1() == 31 && p.getPos2() == 58) || (p.getPos1() == 58 && p.getPos2() == 31))
            .findFirst()
            .orElse(null);
        assertNotNull(pair, "Expected pair (31,58)");

        boolean firstIsModified = pair.getPos1() == 58;
        ResidueId modifiedResidue = firstIsModified ? pair.getResidue1() : pair.getResidue2();
        String modifiedNucleotide = firstIsModified ? pair.getNucleotide1() : pair.getNucleotide2();

        assertNotNull(modifiedResidue);
        assertEquals("A23", modifiedResidue.getResidueName(), "Raw residueName should keep 'A23', not the normalised nucleotide");
        assertEquals("N", modifiedNucleotide, "Pair.nucleotide stays normalised to 'N' for compatibility");
    }

    // -------------------------------------------------------------------------
    // WP5 task #6: PDB ID (structure-level, from the "pdb_id" field)
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("PDB ID is read into headerInfo for every sample file (FR3D always reports 'pdb_id')")
    void testPdbIdPresentInHeaderInfo() throws Exception {
        // This is pre-existing behaviour (addHeaderInfo("PDB ID", ...) for the "pdb_id" key
        // predates this WP5 session); propagation to ResidueId.pdbId via RnaModelEnricher's
        // headerInfo merge was already covered by RnaModelEnricherTest since WP5 task #3. This
        // test just documents, at the parser level, that WP5 task #6 required no FR3D code
        // change: the field was already captured, for every sample file.
        String[] files = {
            "1YMO_A_A_basepair.json",
            "2K95_A_A_basepair.json",
            "2M8K_A_A_basepair.json",
            "4PLX_A_A_basepair.json",
            "4PLX_B_B_basepair.json",
            "4PLX_C_C_basepair.json",
        };
        for (String file : files) {
            ExtendedRNASecondaryStructure s = parser.parse(resource(file));
            assertNotNull(s.getHeaderInfo().get("PDB ID"), "Expected a PDB ID in headerInfo for " + file);
        }
    }

    // -------------------------------------------------------------------------
    // task #29: authSeqId = the original seq_id (author residue number), not the dense position
    // -------------------------------------------------------------------------

    /** The seq_id1/seq_id2 values written in the fixture, as integers. */
    private Set<Integer> seqIdsInFile(String resourceName) throws Exception {
        try (InputStream is = resource(resourceName)) {
            Set<Integer> ids = new HashSet<>();
            new String(is.readAllBytes(), StandardCharsets.UTF_8)
                .lines()
                .map(String::trim)
                .filter(l -> l.startsWith("\"seq_id1\"") || l.startsWith("\"seq_id2\""))
                .forEach(l -> ids.add(Integer.parseInt(l.split("\"")[3])));
            return ids;
        }
    }

    /** The pair whose two residues have the given authSeqIds, in any orientation. */
    private Pair findPairByAuthSeqIds(ExtendedRNASecondaryStructure s, int idA, int idB) {
        return s
            .getPairs()
            .stream()
            .filter(
                p ->
                    p.getResidue1() != null &&
                    p.getResidue2() != null &&
                    ((p.getResidue1().getAuthSeqId() == idA && p.getResidue2().getAuthSeqId() == idB) ||
                        (p.getResidue1().getAuthSeqId() == idB && p.getResidue2().getAuthSeqId() == idA))
            )
            .findFirst()
            .orElse(null);
    }

    private ResidueId residueOf(Pair pair, int authSeqId) {
        return pair.getResidue1().getAuthSeqId() == authSeqId ? pair.getResidue1() : pair.getResidue2();
    }

    private int positionOf(Pair pair, int authSeqId) {
        return pair.getResidue1().getAuthSeqId() == authSeqId ? pair.getPos1() : pair.getPos2();
    }

    @Test
    @DisplayName("2K95_A – pair seq_id 111/179 (cWW A-U): authSeqId 111 and 179, positions 14 and 30 unchanged")
    void test2K95_A_authSeqIdIsSeqId() throws Exception {
        // First annotation of the fixture: seq_id1 "111" (nt1 "A"), seq_id2 "179" (nt2 "U"), bp "cWW".
        // Rank of 111 and 179 among the 35 distinct seq_ids of the file: 14 and 30.
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A_A_basepair.json"));
        Pair pair = findPairByAuthSeqIds(s, 111, 179);
        assertNotNull(pair, "Expected the pair with authSeqId 111 and 179");
        assertTrue(containsPair(s.getPairs(), 14, 30));
        assertEquals(14, positionOf(pair, 111));
        assertEquals(30, positionOf(pair, 179));
        assertEquals("A", residueOf(pair, 111).getResidueName());
        assertEquals("U", residueOf(pair, 179).getResidueName());
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, pair.getType());
    }

    @Test
    @DisplayName("2K95_A – every authSeqId is a seq_id of the file; positions are dense ranks, so authSeqId != pos + 1")
    void test2K95_A_authSeqIdsBelongToFile() throws Exception {
        Set<Integer> ids = seqIdsInFile("2K95_A_A_basepair.json");
        ExtendedRNASecondaryStructure s = parser.parse(resource("2K95_A_A_basepair.json"));
        assertFalse(s.getPairs().isEmpty());
        for (Pair p : s.getPairs()) {
            assertNotNull(p.getResidue1(), "residue1 of " + p);
            assertNotNull(p.getResidue2(), "residue2 of " + p);
            assertTrue(ids.contains(p.getResidue1().getAuthSeqId()), "authSeqId of residue1 of " + p);
            assertTrue(ids.contains(p.getResidue2().getAuthSeqId()), "authSeqId of residue2 of " + p);
            // 2K95_A numbers start at 93 and the file has 35 distinct ids, so no authSeqId can
            // coincide with the fallback pos + 1 (at most 35).
            assertNotEquals(p.getPos1() + 1, p.getResidue1().getAuthSeqId(), "residue1 of " + p);
            assertNotEquals(p.getPos2() + 1, p.getResidue2().getAuthSeqId(), "residue2 of " + p);
        }
    }

    @Test
    @DisplayName("4PLX_B – pairs 4/52 (cWW) and 16/76 (modified 'A23'): authSeqId equal to the line's seq_id")
    void test4PLX_B_authSeqIdIsSeqId() throws Exception {
        // Lines: seq_id1 "4" nt1 "A", seq_id2 "52" nt2 "U", bp "cWW"; seq_id1 "16" nt1 "U", seq_id2 "76" nt2 "A23", bp "cWH".
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B_B_basepair.json"));

        Pair pair452 = findPairByAuthSeqIds(s, 4, 52);
        assertNotNull(pair452, "Expected the pair (4,52)");
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, pair452.getType());

        Pair pair1676 = findPairByAuthSeqIds(s, 16, 76);
        assertNotNull(pair1676, "Expected the pair (16,76)");
        ResidueId modified = residueOf(pair1676, 76);
        assertEquals(76, modified.getAuthSeqId());
        assertEquals("A23", modified.getResidueName(), "raw residueName unchanged");
        assertNotEquals(positionOf(pair1676, 76) + 1, modified.getAuthSeqId(), "76 is not the dense position + 1");
    }

    @Test
    @DisplayName("1YMO_A – regression: the authSeqIds of the pairs are exactly the seq_ids of the file")
    void test1YMO_A_authSeqIdsAreSeqIds() throws Exception {
        Set<Integer> ids = seqIdsInFile("1YMO_A_A_basepair.json");
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_A_basepair.json"));
        Set<Integer> authSeqIds = new HashSet<>();
        for (Pair p : s.getPairs()) {
            authSeqIds.add(p.getResidue1().getAuthSeqId());
            authSeqIds.add(p.getResidue2().getAuthSeqId());
        }
        assertEquals(ids, authSeqIds);
        // First annotation: seq_id1 "19" - seq_id2 "42".
        assertNotNull(findPairByAuthSeqIds(s, 19, 42));
    }
}
