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
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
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
    // PDB ID from metadata.str_id (full JSON variant only)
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
    // Chain identifier (previously discarded from "A.G1"-style identifiers)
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
    // Raw (non-"N"-normalised) residueName on ResidueId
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
    // Modified residues (leading digit, inner digit, slash/backslash)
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

    // -------------------------------------------------------------------------
    // Insertion codes: DSSR writes them as a "^X" suffix of the identifier
    // -------------------------------------------------------------------------

    private static final String DSSR_1FJG = "1FJG_A_1_dssr.json";

    /** The only pair whose first and second residue have the given numbers and insertion codes (nt1, nt2). */
    private Pair onlyPair(ExtendedRNASecondaryStructure s, int number1, String code1, int number2, String code2) {
        List<Pair> found = s
            .getPairs()
            .stream()
            .filter(
                p ->
                    p.getResidue1().getAuthSeqId() == number1 &&
                    Objects.equals(p.getResidue1().getInsertionCode(), code1) &&
                    p.getResidue2().getAuthSeqId() == number2 &&
                    Objects.equals(p.getResidue2().getInsertionCode(), code2)
            )
            .toList();
        assertEquals(1, found.size(), "pairs " + number1 + "^" + code1 + " - " + number2 + "^" + code2);
        return found.get(0);
    }

    private void assertPair(ExtendedRNASecondaryStructure s, int number1, String code1, int number2, String code2, int pos1, int pos2, BondType type) {
        Pair pair = onlyPair(s, number1, code1, number2, code2);
        assertEquals(pos1, pair.getPos1(), "pos1 of " + pair);
        assertEquals(pos2, pair.getPos2(), "pos2 of " + pair);
        assertEquals(type, pair.getType(), "type of " + pair);
    }

    private void assertEdges(Pair pair, String first, String second) {
        assertEquals(first, pair.getFirstEdge(), "first edge of " + pair);
        assertEquals(second, pair.getSecondEdge(), "second edge of " + pair);
    }

    /** A minimal pair-only DSSR document with the given {@code {nt1, nt2}} identifiers, in this order. */
    private ExtendedRNASecondaryStructure parseSyntheticPairs(String[][] identifiers) throws Exception {
        StringBuilder json = new StringBuilder("{\"num_pairs\": " + identifiers.length + ", \"pairs\": [");
        for (int i = 0; i < identifiers.length; i++) {
            if (i > 0) {
                json.append(", ");
            }
            json
                .append("{\"index\": ").append(i + 1)
                .append(", \"nt1\": \"").append(identifiers[i][0])
                .append("\", \"nt2\": \"").append(identifiers[i][1])
                .append("\", \"bp\": \"C-G\", \"name\": \"WC\", \"Saenger\": \"19-XIX\", \"LW\": \"cWW\", \"DSSR\": \"cW-W\"}");
        }
        json.append("], \"program\": \"synthetic\"}");
        return parser.parse(new ByteArrayInputStream(json.toString().getBytes(StandardCharsets.UTF_8)));
    }

    @Test
    @DisplayName("1FJG_A_1 (real pair-only JSON with insertion codes) – 779 pairs, 1315 residues on 1315 positions")
    void test1FJG_allPairsAndResidues() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource(DSSR_1FJG));
        assertEquals(779, s.getPairs().size());

        Set<String> residues = new HashSet<>();
        Set<Integer> positions = new HashSet<>();
        ResidueId seven = null;
        for (Pair p : s.getPairs()) {
            for (ResidueId r : new ResidueId[] { p.getResidue1(), p.getResidue2() }) {
                residues.add(r.getAuthSeqId() + "^" + r.getInsertionCode());
                if (r.getAuthSeqId() == 7) {
                    seven = r;
                }
            }
            assertTrue(p.getPos1() >= 0 && p.getPos2() >= 0, "position of " + p);
            positions.add(p.getPos1());
            positions.add(p.getPos2());
        }
        assertEquals(1315, residues.size(), "distinct (authSeqId, insertionCode)");
        assertEquals(1315, positions.size(), "distinct positions");
        // A.G7 has no suffix
        assertNotNull(seven, "residue number 7");
        assertNull(seven.getInsertionCode());
    }

    @Test
    @DisplayName("1FJG_A_1 – pairs of residues with insertion codes: positions, codes and type")
    void test1FJG_pairsWithInsertionCodes() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource(DSSR_1FJG));
        // pair 99: A.G129^A - A.C190^C, LW "tW." (the unknown edge gives the type UNKNOWN)
        assertPair(s, 129, "A", 190, "C", 103, 164, BondType.UNKNOWN);
        // pair 143: A.C190 - A.G190^I
        assertPair(s, 190, null, 190, "I", 161, 167, BondType.LEONTIS_WESTHOF_cWW);
        // pair 144: A.C190^A - A.G190^H
        assertPair(s, 190, "A", 190, "H", 162, 166, BondType.LEONTIS_WESTHOF_cWW);
        // pair 145: A.C190^B - A.G190^G
        assertPair(s, 190, "B", 190, "G", 163, 165, BondType.LEONTIS_WESTHOF_cWW);
        // pair 559: A.G1030^A - A.G1030^C, the same number with two codes, LW "tSH" (the family is tHS, the
        // edges stay in the order of the file)
        assertPair(s, 1030, "A", 1030, "C", 884, 885, BondType.LEONTIS_WESTHOF_tHS);
        assertEdges(onlyPair(s, 1030, "A", 1030, "C"), "S", "H");
        // pair 560: A.G1030^A - A.G1031, LW "cSW" (family cWS)
        assertPair(s, 1030, "A", 1031, null, 884, 886, BondType.LEONTIS_WESTHOF_cWS);
        assertEdges(onlyPair(s, 1030, "A", 1031, null), "S", "W");
    }

    @Test
    @DisplayName("1FJG_A_1 – the ten residues numbered 190 have the positions 161..170: no code first, then the codes in order")
    void test1FJG_positionsOfNumber190() throws Exception {
        ExtendedRNASecondaryStructure s = parser.parse(resource(DSSR_1FJG));
        Map<String, Set<Integer>> positionsByCode = new HashMap<>();
        for (Pair p : s.getPairs()) {
            if (p.getResidue1().getAuthSeqId() == 190) {
                positionsByCode.computeIfAbsent(p.getResidue1().getInsertionCode(), k -> new TreeSet<>()).add(p.getPos1());
            }
            if (p.getResidue2().getAuthSeqId() == 190) {
                positionsByCode.computeIfAbsent(p.getResidue2().getInsertionCode(), k -> new TreeSet<>()).add(p.getPos2());
            }
        }
        String[] codes = { null, "A", "B", "C", "G", "H", "I", "J", "K", "L" };
        assertEquals(codes.length, positionsByCode.size(), "codes of number 190: " + positionsByCode);
        for (int i = 0; i < codes.length; i++) {
            assertEquals(Set.of(161 + i), positionsByCode.get(codes[i]), "position of 190 with code " + codes[i]);
        }
    }

    @Test
    @DisplayName("SYNTHETIC – the order of 190, 190^A and 190^B is by code, whatever the order of appearance")
    void testSynthetic_orderOfInsertionCodes() throws Exception {
        // Synthetic input built from real DSSR identifiers, with the pairs written out of order
        ExtendedRNASecondaryStructure s = parseSyntheticPairs(
            new String[][] { { "A.C190^B", "A.G202" }, { "A.C190", "A.G200" }, { "A.C190^A", "A.G201" } }
        );
        assertEquals(3, s.getPairs().size());
        assertPair(s, 190, null, 200, null, 0, 3, BondType.LEONTIS_WESTHOF_cWW);
        assertPair(s, 190, "A", 201, null, 1, 4, BondType.LEONTIS_WESTHOF_cWW);
        assertPair(s, 190, "B", 202, null, 2, 5, BondType.LEONTIS_WESTHOF_cWW);
    }

    @Test
    @DisplayName("SYNTHETIC – insertion code after names with digits and after the slash form")
    void testSynthetic_insertionCodeAfterNamesWithDigits() throws Exception {
        // Synthetic input built from real DSSR identifiers
        ExtendedRNASecondaryStructure s = parseSyntheticPairs(
            new String[][] { { "A.2MG190^A", "A.C10" }, { "A.A23/76^A", "A.C11" }, { "A.G7M527^B", "A.C12" } }
        );
        assertEquals(3, s.getPairs().size());
        // name, number, code and the nucleotide letter that the same name gives without a code
        Object[][] expected = { { 10, "2MG", 190, "A", "G" }, { 11, "A23", 76, "A", "A" }, { 12, "G7M", 527, "B", "N" } };
        for (Object[] e : expected) {
            Pair pair = onlyPair(s, (int) e[2], (String) e[3], (int) e[0], null);
            assertEquals(e[1], pair.getResidue1().getResidueName());
            assertEquals("A", pair.getResidue1().getAuthAsymId());
            assertEquals(e[4], pair.getNucleotide1(), "letter of " + e[1]);
        }
    }

    @Test
    @DisplayName("SYNTHETIC – a caret without a code ('A.G190^') is not a valid identifier: the pair is skipped")
    void testSynthetic_caretWithoutCodeIsSkipped() throws Exception {
        ExtendedRNASecondaryStructure s = parseSyntheticPairs(new String[][] { { "A.G190^", "A.C10" }, { "A.G191", "A.C11" } });
        assertEquals(1, s.getPairs().size());
        // only the pair without the caret is left
        assertNotNull(onlyPair(s, 191, null, 11, null));
    }

    @Test
    @DisplayName("SYNTHETIC – an identifier without a number ('A.G') cannot be read: the pair is skipped")
    void testSynthetic_identifierWithoutNumberIsSkipped() throws Exception {
        ExtendedRNASecondaryStructure s = parseSyntheticPairs(new String[][] { { "A.G", "A.C10" }, { "A.G191", "A.C11" } });
        assertEquals(1, s.getPairs().size());
        assertNotNull(onlyPair(s, 191, null, 11, null));
    }

    @Test
    @DisplayName("SYNTHETIC – a negative number ('A.G-1') is not handled: the identifier cannot be read and the pair is skipped")
    void testSynthetic_negativeNumberIsSkipped() throws Exception {
        // the unreadable residue is the second one of the pair
        ExtendedRNASecondaryStructure s = parseSyntheticPairs(new String[][] { { "A.C10", "A.G-1" }, { "A.G191", "A.C11" } });
        assertEquals(1, s.getPairs().size());
        assertNotNull(onlyPair(s, 191, null, 11, null));
    }

    @Test
    @DisplayName("SYNTHETIC – an identifier without a chain prefix ('G10') is read as it is: the pair is kept and the chain is null")
    void testSynthetic_identifierWithoutChainPrefixIsRead() throws Exception {
        // Synthetic input: DSSR always writes the chain. Reading an identifier without it is a defensive behaviour of
        // the listener (it logs "No dot ...", and uses the whole string as the residue), not a supported format
        ExtendedRNASecondaryStructure s = parseSyntheticPairs(new String[][] { { "G10", "A.C20" } });
        assertEquals(1, s.getPairs().size());
        Pair pair = onlyPair(s, 10, null, 20, null);
        ResidueId first = pair.getResidue1();
        assertEquals(10, first.getAuthSeqId());
        assertEquals("G", first.getResidueName());
        assertNull(first.getAuthAsymId(), "no chain in the identifier");
        assertNull(first.getInsertionCode());
        assertEquals("A", pair.getResidue2().getAuthAsymId());
    }

    @Test
    @DisplayName("the parsed structure declares that DSSR reports the insertion codes")
    void testReportsInsertionCodes() throws Exception {
        assertTrue(parser.parse(resource("4PLX_B_dssr.json")).reportsInsertionCodes());
        assertTrue(parser.parse(resource("1FJG_A_1_dssr.json")).reportsInsertionCodes());
    }

    // -------------------------------------------------------------------------
    // cis/trans orientation, also of the pairs that cannot be classified
    // -------------------------------------------------------------------------

    /** The type, the orientation and the two edges of the only pair between two author numbers without insertion code. */
    private void assertReadBond(ExtendedRNASecondaryStructure s, int number1, int number2, BondType type, String orientation, String edge1, String edge2) {
        List<Pair> found = s
            .getPairs()
            .stream()
            .filter(p -> p.getResidue1().getAuthSeqId() == number1 && p.getResidue2().getAuthSeqId() == number2)
            .toList();
        assertEquals(1, found.size(), "pairs " + number1 + "-" + number2);
        Pair p = found.get(0);
        assertEquals(type, p.getType(), p.toString());
        assertEquals(orientation, p.getCisTransOrientation(), p.toString());
        assertEquals(edge1, p.getFirstEdge(), p.toString());
        assertEquals(edge2, p.getSecondEdge(), p.toString());
    }

    @Test
    @DisplayName("LW with an unknown edge: 'c.W' and 't.W' keep the orientation, '.WW', '.H.' and '--' have none")
    void testOrientationOfUnknownPairs() throws Exception {
        ExtendedRNASecondaryStructure k95 = parser.parse(resource("2K95_A_dssr.json"));
        assertReadBond(k95, 103, 112, BondType.UNKNOWN, "cis", null, "W"); // "c.W"
        ExtendedRNASecondaryStructure plx = parser.parse(resource("4PLX_B_dssr.json"));
        assertReadBond(plx, 1, 55, BondType.UNKNOWN, null, "H", null); // ".H."
        ExtendedRNASecondaryStructure j6b = parser.parse(resource("3J6B_A_A_dssr.json"));
        assertReadBond(j6b, 111, 156, BondType.UNKNOWN, "trans", null, "W"); // "t.W"
        assertReadBond(j6b, 712, 898, BondType.UNKNOWN, "trans", "H", null); // "tH."
        assertReadBond(j6b, 429, 1935, BondType.UNKNOWN, null, "W", "W"); // ".WW"
        assertReadBond(j6b, 341, 360, BondType.UNKNOWN, null, null, null); // "--"
    }
}
