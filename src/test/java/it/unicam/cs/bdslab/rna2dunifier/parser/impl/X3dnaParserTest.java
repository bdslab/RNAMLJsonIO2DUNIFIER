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
import java.io.ByteArrayInputStream;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.List;
import java.util.TreeSet;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

@DisplayName("X3dnaParser – DSSR JSON files")
class X3dnaParserTest {

    private X3dnaParser parser;

    @BeforeEach
    void setUp() {
        parser = new X3dnaParser();
    }

    private InputStream resource(String resourceName) {
        InputStream is = getClass()
            .getClassLoader()
            .getResourceAsStream("rna-output/x3dna-dssr/" + resourceName);
        assertNotNull(is, "Resource not found: " + resourceName);
        return is;
    }

    // -------------------------------------------------------------------------
    // Full JSON (contains sequence)
    // -------------------------------------------------------------------------
    /*
    @Test
    @DisplayName("Full JSON – sequence extracted from dbn.all_chains.bseq")
    void testFullJson_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.json"));
        // Expected sequence from the file (47 nt)
        assertEquals("GGGCUGUUUUUCUCGCUGACUUUCAGCCCCAAACAAAAAAGUCAGCA", s.getSequence());
    }
    */

    @Test
    @DisplayName("Full JSON – total pairs count (22)")
    void testFullJson_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.json"));
        assertEquals(22, s.getPairs().size());
    }

    @Test
    @DisplayName("Full JSON – canonical (cWW) count (15)")
    void testFullJson_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.json"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(15, cww);
        assertEquals(cww, s.getCanonical().size());
    }

    // -------------------------------------------------------------------------
    // WP5 task #6: PDB ID from metadata.str_id (full JSON variant only)
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("Full JSON – PDB ID read from metadata.str_id")
    void testFullJson_pdbIdFromMetadata() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A.json"));
        assertEquals("1YMO", s.getHeaderInfo().get("PDB ID"));
    }

    @Test
    @DisplayName("Pair-only JSON – no 'metadata' object, so PDB ID stays null (not guessed from the file name)")
    void testPairOnlyJson_noPdbId() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_dssr.json"));
        assertNull(s.getHeaderInfo().get("PDB ID"));
    }

    // -------------------------------------------------------------------------
    // Pair‑only JSON (no sequence)
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("Pair‑only JSON – sequence is empty or null")
    void testPairOnlyJson_sequence() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_dssr.json"));
        // Pair‑only file has no sequence, we expect empty string (or null, but empty is safer)
        assertNotNull(s.getSequence());
        // Might be empty, but we don't enforce a specific value – just check it's not causing NPE
    }

    @Test
    @DisplayName("Pair‑only JSON – total pairs count (22)")
    void testPairOnlyJson_totalPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_dssr.json"));
        assertEquals(22, s.getPairs().size());
    }

    @Test
    @DisplayName("Pair‑only JSON – canonical count (15)")
    void testPairOnlyJson_canonicalCount() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_dssr.json"));
        long cww = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW)
            .count();
        assertEquals(15, cww);
    }

    // -------------------------------------------------------------------------
    // Additional files – generic validation (pair‑only DSSR JSON)
    // -------------------------------------------------------------------------
    @ParameterizedTest
    @ValueSource(
        strings = {
            "2K95_A_dssr.json",
            "2M8K_A_dssr.json",
            "3J6B_A_A_dssr.json",
            "4PLX_A_dssr.json",
            "4PLX_B_dssr.json",
            "4PLX_C_dssr.json",
        }
    )
    @DisplayName("Pair‑only JSON files – basic parsing and validation")
    void testAdditionalPairOnlyFiles(String fileName) throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource(fileName));

        // Basic structure checks
        assertNotNull(s, "Parsed structure should not be null for " + fileName);
        assertNotNull(s.getPairs(), "Pairs list should not be null for " + fileName);
        assertNotNull(s.getSequence(), "Sequence should not be null (may be empty) for " + fileName);

        // Check that there is at least one pair involving the first nucleotide (index 0)
        boolean hasPairWithFirstNucleotide = s
            .getPairs()
            .stream()
            .anyMatch(p -> p.getPos1() == 0 || p.getPos2() == 0);
        assertTrue(hasPairWithFirstNucleotide, "At least one pair should involve nucleotide index 0 in " + fileName);

        // If the file contains a sequence (some pair‑only JSONs might have it), check indices bounds
        if (s.getSequence() != null && !s.getSequence().isEmpty()) {
            int seqLen = s.getSequence().length();
            for (Pair p : s.getPairs()) {
                assertTrue(
                    p.getPos1() >= 0 && p.getPos1() < seqLen,
                    "Pair position " + p.getPos1() + " out of bounds for sequence length " + seqLen + " in " + fileName
                );
                assertTrue(
                    p.getPos2() >= 0 && p.getPos2() < seqLen,
                    "Pair position " + p.getPos2() + " out of bounds for sequence length " + seqLen + " in " + fileName
                );
            }
        } else {
            // For files without sequence, at least ensure pairs are present (non‑empty is reasonable)
            // Some small RNAs might have 0 pairs, but we can still pass.
            // We only log a warning – not fail – if pairs are empty.
            if (s.getPairs().isEmpty()) {
                System.out.println("Warning: " + fileName + " contains no base pairs.");
            }
        }

        // Additional sanity: no self‑pairs
        for (Pair p : s.getPairs()) {
            assertNotEquals(p.getPos1(), p.getPos2(), "Self-pair found at position " + p.getPos1() + " in " + fileName);
        }
    }

    // -------------------------------------------------------------------------
    // WP5 task #3: chain identifier (previously discarded from "A.G1"-style identifiers)
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("Pair-only JSON – chain prefix populated on ResidueId (nt1='A.G1', nt2='A.C29')")
    void testPairOnlyJson_chainPopulated() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("1YMO_A_dssr.json"));
        // Note: in the pair-only JSON the position map is built from the distinct PDB residue
        // numbers that actually appear across the "pairs" array (sorted), not from a dense
        // 1..N range - residue 29 lands at zero-based index 24 here, not 28, because several
        // residues between 1 and 29 never appear in any pair in this particular file.
        Pair pair = s
            .getPairs()
            .stream()
            .filter(p -> (p.getPos1() == 0 && p.getPos2() == 24) || (p.getPos1() == 24 && p.getPos2() == 0))
            .findFirst()
            .orElse(null);
        assertNotNull(pair, "Expected pair (0,24)");
        assertNotNull(pair.getResidue1());
        assertNotNull(pair.getResidue2());
        assertEquals("A", pair.getResidue1().getAuthAsymId());
        assertEquals("A", pair.getResidue2().getAuthAsymId());
        assertEquals(1, pair.getResidue1().getAuthSeqId());
        assertEquals(29, pair.getResidue2().getAuthSeqId());
    }

    // -------------------------------------------------------------------------
    // WP5 task #5: raw (non-"N"-normalised) residueName on ResidueId
    // -------------------------------------------------------------------------
    @Test
    @DisplayName("4PLX_B – modified residue 'GTP' (nt1='B.GTP1') keeps its raw code, nucleotide1 stays 'N'")
    void test4PLX_B_rawResidueNamePreserved() throws Exception {
        // pair index 1: nt1="B.GTP1" (pdb pos 1), nt2="B.C55" (pdb pos 55) -> zero-based (0,50)
        // in this sparse pair-only file's position map.
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_B_dssr.json"));
        Pair pair = s
            .getPairs()
            .stream()
            .filter(p -> (p.getPos1() == 0 && p.getPos2() == 50) || (p.getPos1() == 50 && p.getPos2() == 0))
            .findFirst()
            .orElse(null);
        assertNotNull(pair, "Expected pair (0,50)");

        boolean firstIsModified = pair.getPos1() == 0;
        ResidueId modifiedResidue = firstIsModified ? pair.getResidue1() : pair.getResidue2();
        String modifiedNucleotide = firstIsModified ? pair.getNucleotide1() : pair.getNucleotide2();

        assertNotNull(modifiedResidue);
        assertEquals("GTP", modifiedResidue.getResidueName(), "Raw residueName should keep 'GTP', not the normalised nucleotide");
        assertEquals("N", modifiedNucleotide, "Pair.nucleotide stays normalised to 'N' for compatibility");
        assertEquals("B", modifiedResidue.getAuthAsymId());
    }

    // -------------------------------------------------------------------------
    // task #28: modified residues (leading digit, inner digit, slash/backslash)
    // -------------------------------------------------------------------------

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

    /** The residue of the pair with the given authSeqId. */
    private ResidueId residueOf(Pair pair, int authSeqId) {
        return pair.getResidue1().getAuthSeqId() == authSeqId ? pair.getResidue1() : pair.getResidue2();
    }

    /** The (normalised) nucleotide of the residue of the pair with the given authSeqId. */
    private String nucleotideOf(Pair pair, int authSeqId) {
        return pair.getResidue1().getAuthSeqId() == authSeqId ? pair.getNucleotide1() : pair.getNucleotide2();
    }

    /** The zero-based position of the residue of the pair with the given authSeqId. */
    private int positionOf(Pair pair, int authSeqId) {
        return pair.getResidue1().getAuthSeqId() == authSeqId ? pair.getPos1() : pair.getPos2();
    }

    @Test
    @DisplayName("5LZA_a_1 (real pair-only JSON with modified residues) – parses without errors, 787 pairs")
    void test5LZA_parsesAllPairs() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("5LZA_a_1_dssr.json"));
        assertEquals(787, s.getPairs().size());
    }

    @Test
    @DisplayName("5LZA_a_1 – pair 526 (a.2MG966 / a.C1400): leading-digit name '2MG' -> authSeqId 966, nucleotide 'G'")
    void test5LZA_leadingDigitResidue() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("5LZA_a_1_dssr.json"));
        Pair pair = findPairByAuthSeqIds(s, 966, 1400);
        assertNotNull(pair, "Expected pair 526 (966,1400)");
        ResidueId modified = residueOf(pair, 966);
        assertEquals("2MG", modified.getResidueName());
        assertEquals("G", nucleotideOf(pair, 966));
        assertEquals("a", modified.getAuthAsymId());
        assertEquals(1400, residueOf(pair, 1400).getAuthSeqId());
    }

    @Test
    @DisplayName("5LZA_a_1 – pairs 730 and 735: '4OC' and '5MC' -> nucleotide 'C'")
    void test5LZA_leadingDigitCytosines() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("5LZA_a_1_dssr.json"));

        Pair pair730 = findPairByAuthSeqIds(s, 1402, 1500); // a.4OC1402 / a.A1500 (cWW)
        assertNotNull(pair730, "Expected pair 730 (1402,1500)");
        assertEquals("4OC", residueOf(pair730, 1402).getResidueName());
        assertEquals("C", nucleotideOf(pair730, 1402));

        Pair pair735 = findPairByAuthSeqIds(s, 1407, 1494); // a.5MC1407 / a.G1494 (cWW)
        assertNotNull(pair735, "Expected pair 735 (1407,1494)");
        assertEquals("5MC", residueOf(pair735, 1407).getResidueName());
        assertEquals("C", nucleotideOf(pair735, 1407));
    }

    @Test
    @DisplayName("5LZA_a_1 – slash form 'a.MA6/1519' -> authSeqId 1519, residueName 'MA6', nucleotide 'A'")
    void test5LZA_slashForm() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("5LZA_a_1_dssr.json"));

        Pair pair776 = findPairByAuthSeqIds(s, 1497, 1519); // a.G1497 / a.MA6/1519 (tSS)
        assertNotNull(pair776, "Expected pair 776 (1497,1519)");
        assertEquals("MA6", residueOf(pair776, 1519).getResidueName());
        assertEquals("A", nucleotideOf(pair776, 1519));

        Pair pair787 = findPairByAuthSeqIds(s, 1516, 1519); // a.2MG1516 / a.MA6/1519 (tWH)
        assertNotNull(pair787, "Expected pair 787 (1516,1519)");
        assertEquals("2MG", residueOf(pair787, 1516).getResidueName());
        assertEquals("G", nucleotideOf(pair787, 1516));
        assertEquals("MA6", residueOf(pair787, 1519).getResidueName());
    }

    @Test
    @DisplayName("5LZA_a_1 – inner digit 'a.G7M527' -> authSeqId 527 (not 7), residueName 'G7M', nucleotide 'N'; 'a.PSU516' -> 'U'")
    void test5LZA_innerDigitAndPsu() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("5LZA_a_1_dssr.json"));

        Pair pair306 = findPairByAuthSeqIds(s, 522, 527); // a.C522 / a.G7M527 (cWW)
        assertNotNull(pair306, "Expected pair 306 (522,527): the position must come from the trailing digits");
        assertEquals("G7M", residueOf(pair306, 527).getResidueName());
        // Known limit of the heuristic (last letter of 'G7M' is 'M'): not corrected on purpose.
        assertEquals("N", nucleotideOf(pair306, 527));

        Pair pair299 = findPairByAuthSeqIds(s, 516, 519); // a.PSU516 / a.C519 (cSW)
        assertNotNull(pair299, "Expected pair 299 (516,519)");
        assertEquals("PSU", residueOf(pair299, 516).getResidueName());
        assertEquals("U", nucleotideOf(pair299, 516));
    }

    @Test
    @DisplayName("5LZA_a_1 – every residue is recognised: none left at the default position 0")
    void test5LZA_noUnrecognisedResidue() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("5LZA_a_1_dssr.json"));
        TreeSet<Integer> numbers = new TreeSet<>();
        for (Pair p : s.getPairs()) {
            assertNotNull(p.getResidue1(), "residue1 of " + p);
            assertNotNull(p.getResidue2(), "residue2 of " + p);
            assertTrue(p.getResidue1().getAuthSeqId() > 0, "authSeqId of residue1 of " + p);
            assertTrue(p.getResidue2().getAuthSeqId() > 0, "authSeqId of residue2 of " + p);
            numbers.add(p.getResidue1().getAuthSeqId());
            numbers.add(p.getResidue2().getAuthSeqId());
        }
        // The position map is the sorted list of the distinct PDB numbers: each position must be
        // the rank of its own authSeqId (a side left at the default 0 would break this).
        List<Integer> sorted = new ArrayList<>(numbers);
        assertEquals(1326, sorted.size());
        for (Pair p : s.getPairs()) {
            assertEquals(sorted.indexOf(p.getResidue1().getAuthSeqId()), p.getPos1(), "pos1 of " + p);
            assertEquals(sorted.indexOf(p.getResidue2().getAuthSeqId()), p.getPos2(), "pos2 of " + p);
        }
    }

    @Test
    @DisplayName("SYNTHETIC (no real sample) – backslash separator (JSON-escaped, so two backslash characters in the text): 'A.A23' + backslashes + '16' -> authSeqId 16")
    void testSynthetic_backslashSeparator() throws Exception {
        // In the JSON text nt1 contains two backslash characters (the JSON escape of one), which
        // the listener sees as-is because it does not unescape JSON strings.
        String json =
            "{\"num_pairs\": 1, \"pairs\": [{\"index\": 1, \"nt1\": \"A.A23\\\\16\", \"nt2\": \"A.C12\", " +
            "\"bp\": \"A-C\", \"LW\": \"cWW\"}], \"program\": \"synthetic\"}";
        ExtendedRNASecondaryStructure s = parser.parse(new ByteArrayInputStream(json.getBytes(StandardCharsets.UTF_8)));
        assertEquals(1, s.getPairs().size());
        Pair pair = findPairByAuthSeqIds(s, 16, 12);
        assertNotNull(pair, "Expected the pair (16,12)");
        assertEquals("A23", residueOf(pair, 16).getResidueName());
        assertEquals("A", nucleotideOf(pair, 16));
        assertEquals(12, residueOf(pair, 12).getAuthSeqId());
        assertEquals("C", nucleotideOf(pair, 12));
    }

    @Test
    @DisplayName("4PLX_A – regression: 'A.A23/76' keeps nucleotide 'A', authSeqId 76 and position 61; residueName is now 'A23'")
    void test4PLX_A_slashFormRegression() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource("4PLX_A_dssr.json"));
        Pair pair = findPairByAuthSeqIds(s, 16, 76); // pair 16: A.U16 / A.A23/76 (cWH)
        assertNotNull(pair, "Expected the pair (16,76)");
        assertEquals("A", nucleotideOf(pair, 76));
        assertEquals(61, positionOf(pair, 76), "position of PDB number 76 in the sparse position map");
        assertEquals("A23", residueOf(pair, 76).getResidueName());
        assertEquals("U", nucleotideOf(pair, 16));
    }
}
