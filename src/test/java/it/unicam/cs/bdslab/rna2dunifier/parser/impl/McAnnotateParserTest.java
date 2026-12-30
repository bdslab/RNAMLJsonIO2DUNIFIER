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

import ch.qos.logback.classic.Level;
import ch.qos.logback.classic.Logger;
import ch.qos.logback.classic.spi.ILoggingEvent;
import ch.qos.logback.core.read.ListAppender;
import it.unicam.cs.bdslab.mcannotate.McAnnotateGrammarLexer;
import it.unicam.cs.bdslab.mcannotate.McAnnotateGrammarParser;
import it.unicam.cs.bdslab.rna2dunifier.listeners.mcAnnotate.McAnnotateCustomListener;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import java.io.ByteArrayInputStream;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.concurrent.atomic.AtomicInteger;
import org.antlr.v4.runtime.BaseErrorListener;
import org.antlr.v4.runtime.CharStreams;
import org.antlr.v4.runtime.CommonTokenStream;
import org.antlr.v4.runtime.RecognitionException;
import org.antlr.v4.runtime.Recognizer;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.slf4j.LoggerFactory;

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
    // Adjacent stackings (regression: enterAdjacentLine was missing)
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
    // Chain identifier and tool-reported residue number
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

    // =========================================================================
    // Grammar variants found in real outputs: no syntax error
    // =========================================================================

    /** Number of lexical and syntax errors that the grammar reports on a text. */
    private int countSyntaxErrors(String text) {
        AtomicInteger errors = new AtomicInteger();
        BaseErrorListener counter = new BaseErrorListener() {
            @Override
            public void syntaxError(
                Recognizer<?, ?> recognizer,
                Object offendingSymbol,
                int line,
                int charPositionInLine,
                String msg,
                RecognitionException e
            ) {
                errors.incrementAndGet();
            }
        };
        McAnnotateGrammarLexer lexer = new McAnnotateGrammarLexer(CharStreams.fromString(text));
        lexer.removeErrorListeners();
        lexer.addErrorListener(counter);
        McAnnotateGrammarParser grammarParser = new McAnnotateGrammarParser(new CommonTokenStream(lexer));
        grammarParser.removeErrorListeners();
        grammarParser.addErrorListener(counter);
        grammarParser.mcAnnotateFile();
        return errors.get();
    }

    private Pair getStacking(List<Pair> pairs, int pos1, int pos2) {
        return pairs
            .stream()
            .filter(p -> p.getType() == BondType.STACKING && p.getPos1() == pos1 && p.getPos2() == pos2)
            .findFirst()
            .orElse(null);
    }

    @Test
    @DisplayName("PAN2 – non-adjacent stacking with 'pairing' and orientation: no syntax error, 52 residues, 62 pairs")
    void testPAN2_nonAdjacentStackingWithOrientation() throws Exception {
        String text;
        try (InputStream is = resource("PAN2.mc-annotate.txt")) {
            text = new String(is.readAllBytes(), StandardCharsets.UTF_8);
        }
        assertEquals(0, countSyntaxErrors(text), "syntax errors");

        ExtendedRNASecondaryStructure s = parser.parse(resource("PAN2.mc-annotate.txt"));
        // Counted on the file: residues A1..A17 and A21..A55; 30 adjacent stackings, 6 non-adjacent stackings
        // and 26 lines in the Base-pairs section
        assertEquals(52, s.getSequence().length());
        assertEquals(62, s.getPairs().size());

        // "A14-A17 : outward pairing antiparallel cis" and "A14-A16 : inward pairing": A14, A16, A17 are the
        // residues at positions 13, 15, 16
        Pair outward = getStacking(s.getPairs(), 13, 16);
        assertNotNull(outward, "stacking A14-A17");
        assertEquals("outward", outward.getStackingTopology());
        Pair inward = getStacking(s.getPairs(), 13, 15);
        assertNotNull(inward, "stacking A14-A16");
        assertEquals("inward", inward.getStackingTopology());
    }

    @Test
    @DisplayName("residue names starting with a digit (4SU, 5MU) are read: no syntax error, every residue line counts")
    void testResidueNamesStartingWithADigit() throws Exception {
        // SYNTHETIC input: lines copied from the real 5LZA chain v output: v8 : 4SU, v20 : H2U, v54 : 5MU,
        // v55 : PSU; the full file is not used because it also contains a residue with an insertion code (v17.A),
        // which McAnnotateInsertionCodeParserTest covers
        String text = String.join(
            "\n",
            "Residue conformations -------------------------------------------",
            "v7 : G C2p_endo anti",
            "v8 : 4SU",
            "v9 : G C2p_endo anti",
            "v20 : H2U",
            "v54 : 5MU",
            "v55 : PSU",
            "Adjacent stackings ----------------------------------------------",
            "Non-Adjacent stackings ------------------------------------------",
            "Number of stackings = 0",
            "Number of adjacent stackings = 0",
            "Number of non adjacent stackings = 0",
            "Base-pairs ------------------------------------------------------"
        ) + "\n";

        assertEquals(0, countSyntaxErrors(text), "syntax errors");

        ExtendedRNASecondaryStructure s = parser.parse(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)));
        // a one-letter name is kept, a longer name becomes N
        assertEquals(6, s.getSequence().length());
        assertEquals("GNGNNN", s.getSequence());
    }

    // =========================================================================
    // Pairs that cannot be classified: orientation and edges
    // =========================================================================

    /** The type, the orientation and the two edges of the only base pair between two author numbers. */
    private void assertReadBond(ExtendedRNASecondaryStructure s, int number1, int number2, BondType type, String orientation, String edge1, String edge2) {
        List<Pair> found = s
            .getPairs()
            .stream()
            .filter(p -> p.getType() != BondType.STACKING)
            .filter(p -> p.getResidue1().getAuthSeqId() == number1 && p.getResidue2().getAuthSeqId() == number2)
            .toList();
        assertEquals(1, found.size(), "base pairs " + number1 + "-" + number2);
        Pair p = found.get(0);
        assertEquals(type, p.getType(), p.toString());
        assertEquals(orientation, p.getCisTransOrientation(), p.toString());
        assertEquals(edge1, p.getFirstEdge(), p.toString());
        assertEquals(edge2, p.getSecondEdge(), p.toString());
    }

    @Test
    @DisplayName("a bond with an edge that is not W, H or S is UNKNOWN, but keeps its orientation")
    void testOrientationOfUnknownPairs() throws Exception {
        ExtendedRNASecondaryStructure k95 = parser.parse(resource("2K95_A.txt"));
        // "A105-A107 : U-G Ww/Bh pairing parallel cis one_hbond"
        assertReadBond(k95, 105, 107, BondType.UNKNOWN, "cis", "W", null);
        // "A97-A171 : U-A Bs/Bh O2'/Hh pairing parallel cis"
        assertReadBond(k95, 97, 171, BondType.UNKNOWN, "cis", null, null);
        // "A111-A331 : G-G Ww/Bh pairing antiparallel trans 115"
        assertReadBond(parser.parse(resource("1FJG_A_1_MC_ANNOTATE.txt")), 111, 331, BondType.UNKNOWN, "trans", "W", null);
        // "A14-A17 : outward pairing antiparallel cis", in the stackings: a stacking has no cis/trans orientation
        assertNull(getStacking(parser.parse(resource("PAN2.mc-annotate.txt")).getPairs(), 13, 16).getCisTransOrientation());
    }

    @Test
    @DisplayName("a base pair without cis/trans is UNKNOWN with no orientation, but keeps the edges of its first contact; the warning stays")
    void testEdgesOfPairsWithoutOrientation() throws Exception {
        Logger logger = (Logger) LoggerFactory.getLogger(McAnnotateCustomListener.class);
        ListAppender<ILoggingEvent> appender = new ListAppender<>();
        appender.start();
        logger.addAppender(appender);
        ExtendedRNASecondaryStructure ymo;
        try {
            ymo = parser.parse(resource("1YMO_A.txt"));
        } finally {
            logger.detachAppender(appender);
        }
        assertReadBond(ymo, 6, 7, BondType.UNKNOWN, null, null, "H"); // "O2'/Hh adjacent_5p pairing"
        assertReadBond(ymo, 13, 43, BondType.UNKNOWN, null, null, "W"); // "O2P/Ww O2P/Bh pairing"
        assertReadBond(ymo, 2, 3, BondType.UNKNOWN, null, null, null); // "O2'/C8 adjacent_5p upward pairing"
        assertReadBond(ymo, 12, 17, BondType.UNKNOWN, null, null, null); // "Bh/O2P pairing"

        ExtendedRNASecondaryStructure fjg = parser.parse(resource("1FJG_A_1_MC_ANNOTATE.txt"));
        assertReadBond(fjg, 9, 558, BondType.UNKNOWN, null, "H", null); // "Hh/O2' pairing"
        assertReadBond(fjg, 16, 1080, BondType.UNKNOWN, null, "S", null); // "Ss/O2' pairing"

        // One warning for each of the 8 lines of 1YMO_A without cis/trans
        List<String> warnings = appender.list
            .stream()
            .filter(e -> e.getLevel() == Level.WARN)
            .map(ILoggingEvent::getFormattedMessage)
            .filter(m -> m.startsWith("Missing orientation"))
            .toList();
        assertEquals(8, warnings.size(), warnings.toString());
        assertTrue(warnings.contains("Missing orientation for bond 'O2'/Hh' -> UNKNOWN"), warnings.toString());
    }
}
