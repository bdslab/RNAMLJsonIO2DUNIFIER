/*
 * Copyright 2026 Leonardo Castignani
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
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader;
import it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer;
import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.text.ParseException;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.EnumMap;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.stream.IntStream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.slf4j.LoggerFactory;

/**
 * Tests for the text format of FR3D ({@code *_basepair.txt}), read by {@link Fr3dParser}.
 *
 * <p>The three {@code .txt} fixtures are real outputs of FR3D: tab separated, one interaction per line
 * ({@code unit id, family, unit id, crossing}), each interaction written twice, once in each direction. The expected
 * numbers of pairs, residues and families were counted on the files with a script independent of the parser. The
 * inputs of the tests marked SYNTHETIC are built here, from unit ids in the style of the real ones.
 */
@DisplayName("Fr3dParser – FR3D text output")
class Fr3dTextParserTest {

    private static final String LISTENER_LOGGER = "it.unicam.cs.bdslab.rna2dunifier.listeners.fr3d.Fr3dTextListener";

    private static final String F_4PLX_B = "4plx_B_1_basepair.txt";
    private static final String F_5LZA_V = "5LZA_v_1-lower_basepair.txt";
    private static final String F_1FJG_A = "1FJG_A_1_basepair.txt";

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static InputStream resource(String path) {
        InputStream is = Fr3dTextParserTest.class.getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private static ExtendedRNASecondaryStructure parseFixture(String name) throws IOException, ParseException {
        try (InputStream is = resource("rna-output/fr3d/" + name)) {
            return new Fr3dParser().parse(is);
        }
    }

    private static ExtendedRNASecondaryStructure parseText(String text) throws IOException, ParseException {
        return new Fr3dParser().parse(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)));
    }

    private static long lines(String name) throws IOException {
        try (InputStream is = resource("rna-output/fr3d/" + name)) {
            return new String(is.readAllBytes(), StandardCharsets.UTF_8).lines().filter(l -> !l.isBlank()).count();
        }
    }

    private static ChainReference reference(String path, String authChain) throws IOException {
        URL url = Fr3dTextParserTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return ChainReferenceReader.read(new File(url.toURI()), authChain);
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    /** One line of the text format; the last column (crossing) is not read by the parser. */
    private static String row(String left, String family, String right) {
        return left + "\t" + family + "\t" + right + "\t0\n";
    }

    private static String key(ResidueId id) {
        return id.getInsertionCode() == null ? String.valueOf(id.getAuthSeqId()) : id.getAuthSeqId() + "^" + id.getInsertionCode();
    }

    /** The position of every residue used by the pairs; fails if a residue has two positions or two residues share one. */
    private static Map<String, Integer> positionsByResidue(ExtendedRNASecondaryStructure s) {
        Map<String, Integer> positions = new HashMap<>();
        for (Pair p : s.getPairs()) {
            for (Object[] side : new Object[][] { { p.getResidue1(), p.getPos1() }, { p.getResidue2(), p.getPos2() } }) {
                String residue = key((ResidueId) side[0]);
                Integer previous = positions.put(residue, (Integer) side[1]);
                assertTrue(previous == null || previous.equals(side[1]), "two positions for residue " + residue);
            }
        }
        assertEquals(positions.size(), new HashSet<>(positions.values()).size(), "two residues on one position");
        return positions;
    }

    private static void assertDensePositions(Map<String, Integer> positions) {
        assertEquals(
            IntStream.range(0, positions.size()).boxed().toList(),
            positions.values().stream().sorted().toList()
        );
    }

    private static Map<BondType, Integer> families(ExtendedRNASecondaryStructure s) {
        Map<BondType, Integer> count = new EnumMap<>(BondType.class);
        s.getPairs().forEach(p -> count.merge(p.getType(), 1, Integer::sum));
        return count;
    }

    private static void assertPair(Pair p, int pos1, int pos2, BondType type, String first, String second) {
        assertEquals(pos1, p.getPos1());
        assertEquals(pos2, p.getPos2());
        assertEquals(type, p.getType());
        assertEquals(first, key(p.getResidue1()));
        assertEquals(second, key(p.getResidue2()));
    }

    private static List<String> warnings(String text, List<ExtendedRNASecondaryStructure> result)
        throws IOException, ParseException {
        Logger logger = (Logger) LoggerFactory.getLogger(LISTENER_LOGGER);
        ListAppender<ILoggingEvent> appender = new ListAppender<>();
        appender.start();
        logger.addAppender(appender);
        try {
            result.add(parseText(text));
        } finally {
            logger.detachAppender(appender);
        }
        return appender.list
            .stream()
            .filter(e -> e.getLevel() == Level.WARN)
            .map(ILoggingEvent::getFormattedMessage)
            .toList();
    }

    // ------------------------------------------------------------------ //
    //  Real outputs                                                       //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("4PLX chain B: 62 lines give 31 pairs on 52 residues, each with its own position")
    void realOutput4plxB() throws Exception {
        assertEquals(62, lines(F_4PLX_B));
        ExtendedRNASecondaryStructure s = parseFixture(F_4PLX_B);

        assertEquals(31, s.getPairs().size());
        Map<String, Integer> positions = positionsByResidue(s);
        assertEquals(52, positions.size());
        assertDensePositions(positions);
        assertEquals(
            Map.of(BondType.LEONTIS_WESTHOF_cWW, 21, BondType.LEONTIS_WESTHOF_cWH, 9, BondType.LEONTIS_WESTHOF_tSS, 1),
            families(s)
        );
        assertEquals(21, s.getCanonical().size());
        for (Pair p : s.getPairs()) {
            for (ResidueId id : List.of(p.getResidue1(), p.getResidue2())) {
                assertEquals("B", id.getAuthAsymId());
                assertEquals(1, id.getModelId());
                assertNull(id.getInsertionCode());
            }
            assertTrue(p.getResidue1().getAuthSeqId() < p.getResidue2().getAuthSeqId(), p.toString());
            assertTrue(p.getPos1() < p.getPos2(), p.toString());
        }
        assertTrue(s.reportsInsertionCodes());
        assertEquals("", s.getSequence());
        assertTrue(s.getHeaderInfo().isEmpty());

        Pair modified = s
            .getPairs()
            .stream()
            .filter(p -> p.getResidue2().getAuthSeqId() == 76)
            .findFirst()
            .orElseThrow();
        assertEquals("A23", modified.getResidue2().getResidueName());
        assertEquals("N", modified.getNucleotide2());
    }

    @Test
    @DisplayName("4PLX chain B: text and JSON give the same pairs once aligned to the reference")
    void textAndJsonAgreeOnTheReference() throws Exception {
        ChainReference reference = reference("mmcif/4PLX.cif", "B");
        List<String> text = aligned(parseFixture(F_4PLX_B), reference);
        List<String> json = aligned(parseFixture("4PLX_B_B_basepair.json"), reference);

        assertEquals(31, json.size());
        assertEquals(31, text.size());
        assertIterableEquals(json, text);
        assertTrue(text.stream().anyMatch(line -> line.contains("A23")), "the modified residue is in a pair");
    }

    private static List<String> aligned(ExtendedRNASecondaryStructure s, ChainReference reference) {
        return ReferenceReindexer.reindex(s, ToolType.FR3D, reference)
            .getPairs()
            .stream()
            .sorted(Comparator.comparingInt(Pair::getPos1).thenComparingInt(Pair::getPos2))
            .map(p ->
                String.join(
                    " ",
                    String.valueOf(p.getPos1()),
                    String.valueOf(p.getPos2()),
                    p.getType().name(),
                    p.getFirstEdge(),
                    p.getSecondEdge(),
                    p.getNucleotide1(),
                    p.getNucleotide2(),
                    key(p.getResidue1()),
                    p.getResidue1().getResidueName(),
                    key(p.getResidue2()),
                    p.getResidue2().getResidueName()
                )
            )
            .toList();
    }

    @Test
    @DisplayName("5LZA chain v: 52 lines give 26 pairs on 51 residues, modified residue names are kept")
    void realOutput5lzaV() throws Exception {
        assertEquals(52, lines(F_5LZA_V));
        ExtendedRNASecondaryStructure s = parseFixture(F_5LZA_V);

        assertEquals(26, s.getPairs().size());
        Map<String, Integer> positions = positionsByResidue(s);
        assertEquals(51, positions.size());
        assertDensePositions(positions);
        assertEquals(
            Map.of(
                BondType.LEONTIS_WESTHOF_cWW, 22,
                BondType.LEONTIS_WESTHOF_tSS, 1,
                BondType.LEONTIS_WESTHOF_cHS, 1,
                BondType.LEONTIS_WESTHOF_tWW, 1,
                BondType.LEONTIS_WESTHOF_tWH, 1
            ),
            families(s)
        );
        Map<String, String> modified = new HashMap<>();
        for (Pair p : s.getPairs()) {
            assertNull(p.getResidue1().getInsertionCode());
            assertNull(p.getResidue2().getInsertionCode());
            if (p.getResidue1().getResidueName().length() > 1) {
                assertEquals("N", p.getNucleotide1());
                modified.put(p.getResidue1().getResidueName(), key(p.getResidue1()));
            }
            if (p.getResidue2().getResidueName().length() > 1) {
                assertEquals("N", p.getNucleotide2());
                modified.put(p.getResidue2().getResidueName(), key(p.getResidue2()));
            }
        }
        assertEquals(Map.of("4SU", "8", "5MU", "54"), modified);
    }

    @Test
    @DisplayName("1FJG chain A: 1298 lines give 649 pairs on 1175 residues, residues with insertion code included")
    void realOutput1fjgA() throws Exception {
        assertEquals(1298, lines(F_1FJG_A));
        ExtendedRNASecondaryStructure s = parseFixture(F_1FJG_A);

        assertEquals(649, s.getPairs().size());
        Map<String, Integer> positions = positionsByResidue(s);
        assertEquals(1175, positions.size());
        assertDensePositions(positions);
        assertEquals(
            List.of("190^A", "190^B", "190^G", "190^H", "190^J", "190^K", "190^L"),
            positions.keySet().stream().filter(k -> k.contains("^")).sorted().toList()
        );

        Map<BondType, Integer> expected = new EnumMap<>(BondType.class);
        expected.put(BondType.LEONTIS_WESTHOF_cWW, 454);
        expected.put(BondType.LEONTIS_WESTHOF_cSS, 30);
        expected.put(BondType.LEONTIS_WESTHOF_tSS, 26);
        expected.put(BondType.LEONTIS_WESTHOF_tHS, 39);
        expected.put(BondType.LEONTIS_WESTHOF_tWH, 35);
        expected.put(BondType.LEONTIS_WESTHOF_tWW, 11);
        expected.put(BondType.LEONTIS_WESTHOF_cWS, 14);
        expected.put(BondType.LEONTIS_WESTHOF_cWH, 12);
        expected.put(BondType.LEONTIS_WESTHOF_cHS, 12);
        expected.put(BondType.LEONTIS_WESTHOF_tWS, 11);
        expected.put(BondType.LEONTIS_WESTHOF_tHH, 4);
        expected.put(BondType.LEONTIS_WESTHOF_cHH, 1);
        assertEquals(expected, families(s));

        Map<String, String> withCode = new LinkedHashMap<>();
        for (Pair p : s.getPairs()) {
            if (p.getResidue1().getInsertionCode() != null || p.getResidue2().getInsertionCode() != null) {
                assertEquals(BondType.LEONTIS_WESTHOF_cWW, p.getType());
                withCode.put(key(p.getResidue1()) + " " + key(p.getResidue2()), p.getPos1() + " " + p.getPos2());
            }
        }
        assertEquals(
            Map.of(
                "187 190^L", "142 151",
                "188 190^K", "143 150",
                "189 190^J", "144 149",
                "190^A 190^H", "145 148",
                "190^B 190^G", "146 147"
            ),
            withCode
        );
    }

    // ------------------------------------------------------------------ //
    //  Normalisation and deduplication (SYNTHETIC inputs)                 //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("SYNTHETIC: an interaction written only in the reverse direction is turned round, edges included")
    void reverseDirectionIsNormalised() throws Exception {
        String u8 = "UNKNOWN|1|B|U|8";
        String a67 = "UNKNOWN|1|B|A|67";

        ExtendedRNASecondaryStructure reversed = parseText(row(a67, "cHW", u8));
        assertEquals(1, reversed.getPairs().size());
        Pair p = reversed.getPairs().get(0);
        assertPair(p, 0, 1, BondType.LEONTIS_WESTHOF_cWH, "8", "67");
        assertEquals("W", p.getFirstEdge());
        assertEquals("H", p.getSecondEdge());
        assertEquals("U", p.getNucleotide1());
        assertEquals("A", p.getNucleotide2());

        // both directions give one pair
        assertEquals(1, parseText(row(u8, "cWH", a67) + row(a67, "cHW", u8)).getPairs().size());
        assertEquals(1, parseText(row(a67, "cHW", u8) + row(u8, "cWH", a67)).getPairs().size());

        // the edges follow the residues also when the canonical family has them in the other order
        Pair sugar = parseText(row(a67, "cWS", u8)).getPairs().get(0);
        assertEquals(BondType.LEONTIS_WESTHOF_cWS, sugar.getType());
        assertEquals("S", sugar.getFirstEdge());
        assertEquals("W", sugar.getSecondEdge());
        Pair trans = parseText(row(a67, "tSH", u8)).getPairs().get(0);
        assertEquals(BondType.LEONTIS_WESTHOF_tHS, trans.getType());
        assertEquals("H", trans.getFirstEdge());
        assertEquals("S", trans.getSecondEdge());
    }

    @Test
    @DisplayName("SYNTHETIC: residues are ordered by number, then no code first, then the codes; numbers can be negative")
    void residuesAreOrderedByNumberAndCode() throws Exception {
        ExtendedRNASecondaryStructure s = parseText(
            row("UNKNOWN|1|A|C|190|||A", "cWW", "UNKNOWN|1|A|G|190") +
            row("UNKNOWN|1|A|C|190|||b", "cWW", "UNKNOWN|1|A|G|190|||B") +
            row("UNKNOWN|1|A|C|2", "cWW", "UNKNOWN|1|A|G|-1")
        );

        // positions: -1 -> 0, 2 -> 1, 190 -> 2, 190^A -> 3, 190^B -> 4, 190^b -> 5
        assertEquals(3, s.getPairs().size());
        assertPair(s.getPairs().get(0), 2, 3, BondType.LEONTIS_WESTHOF_cWW, "190", "190^A");
        // String.compareTo: upper case before lower case
        assertPair(s.getPairs().get(1), 4, 5, BondType.LEONTIS_WESTHOF_cWW, "190^B", "190^b");
        assertPair(s.getPairs().get(2), 0, 1, BondType.LEONTIS_WESTHOF_cWW, "-1", "2");
    }

    @Test
    @DisplayName("SYNTHETIC: families outside the 12 of Leontis-Westhof are discarded, one warning per family")
    void otherFamiliesAreDiscarded() throws Exception {
        String text =
            row("UNKNOWN|1|B|G|5", "cWW", "UNKNOWN|1|B|C|51") +
            row("UNKNOWN|1|B|A|1", "ncWW", "UNKNOWN|1|B|U|2") +
            row("UNKNOWN|1|B|U|2", "ncWW", "UNKNOWN|1|B|A|1") +
            row("UNKNOWN|1|B|G|5", "cWB", "UNKNOWN|1|B|C|20") +
            row("UNKNOWN|1|B|C|30", "cBW", "UNKNOWN|1|B|C|51") +
            row("UNKNOWN|1|B|G|6", "cWW", "UNKNOWN|1|B|C|50");

        List<ExtendedRNASecondaryStructure> result = new ArrayList<>();
        List<String> warnings = warnings(text, result);
        ExtendedRNASecondaryStructure s = result.get(0);

        assertEquals(2, s.getPairs().size());
        // only the residues of the pairs that are kept have a position
        assertPair(s.getPairs().get(0), 0, 3, BondType.LEONTIS_WESTHOF_cWW, "5", "51");
        assertPair(s.getPairs().get(1), 1, 2, BondType.LEONTIS_WESTHOF_cWW, "6", "50");

        for (String[] expected : new String[][] { { "'ncWW'", "2 line" }, { "'cWB'", "1 line" }, { "'cBW'", "1 line" } }) {
            List<String> forFamily = warnings.stream().filter(w -> w.contains(expected[0])).toList();
            assertEquals(1, forFamily.size(), expected[0] + " in " + warnings);
            assertTrue(forFamily.get(0).contains(expected[1]), forFamily.get(0));
        }
    }

    @Test
    @DisplayName("SYNTHETIC: two different families for the same pair: the first occurrence is kept, with a warning")
    void conflictingFamiliesKeepTheFirst() throws Exception {
        String u8 = "UNKNOWN|1|B|U|8";
        String a67 = "UNKNOWN|1|B|A|67";

        List<ExtendedRNASecondaryStructure> result = new ArrayList<>();
        List<String> warnings = warnings(
            row(u8, "cWH", a67) + row(a67, "tHW", u8) + row(u8, "tWH", a67) + row(a67, "cHW", u8),
            result
        );
        assertEquals(1, result.get(0).getPairs().size());
        assertEquals(BondType.LEONTIS_WESTHOF_cWH, result.get(0).getPairs().get(0).getType());
        assertEquals(1, warnings.stream().filter(w -> w.contains("cWH") && w.contains("tWH")).count(), warnings.toString());

        ExtendedRNASecondaryStructure other = parseText(row(a67, "tHW", u8) + row(u8, "cWH", a67));
        assertEquals(1, other.getPairs().size());
        assertEquals(BondType.LEONTIS_WESTHOF_tWH, other.getPairs().get(0).getType());
    }

    // ------------------------------------------------------------------ //
    //  Syntax (SYNTHETIC inputs)                                          //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("SYNTHETIC: a line that the grammar does not recognise throws, with line and column")
    void malformedLinesThrow() {
        String good = row("UNKNOWN|1|B|G|5", "cWW", "UNKNOWN|1|B|C|51");
        Map<String, Integer> malformed = new LinkedHashMap<>();
        malformed.put(good + "UNKNOWN|1|B|G|6 cWW UNKNOWN|1|B|C|50 0\n" + good, 2);
        malformed.put(good + good + "UNKNOWN|1|B\tcWW\tUNKNOWN|1|B|C|50\t0\n", 3);
        malformed.put("UNKNOWN|1|B|G|six\tcWW\tUNKNOWN|1|B|C|50\t0\n" + good, 1);
        malformed.put(good + "UNKNOWN|1|B|G|6\tcWW\tUNKNOWN|1|B|C|50\n", 2);
        malformed.put(good + "this is not a line of FR3D\n", 2);
        malformed.put(good + good.replace("\n", "\r"), 2);

        malformed.forEach((text, line) -> {
            ParseException e = assertThrows(ParseException.class, () -> parseText(text), text);
            assertTrue(e.getMessage().matches("(?s)line " + line + ":\\d+ .+"), e.getMessage());
        });
    }

    @Test
    @DisplayName("SYNTHETIC: CRLF line ends, empty lines and a missing final newline are read")
    void lineEndsAreTolerated() throws Exception {
        String lf =
            row("UNKNOWN|1|B|G|5", "cWW", "UNKNOWN|1|B|C|51") + row("UNKNOWN|1|B|G|6", "cWW", "UNKNOWN|1|B|C|50");
        String crlf = lf.replace("\n", "\r\n").replaceFirst("\r\n", "\r\n\r\n").stripTrailing();
        assertFalse(crlf.endsWith("\n"));

        ExtendedRNASecondaryStructure s = parseText(crlf);
        assertEquals(2, s.getPairs().size());
        assertEquals(parseText(lf).getPairs(), s.getPairs());
        assertEquals("51", key(s.getPairs().get(0).getResidue2()));
    }

    // ------------------------------------------------------------------ //
    //  One chain and one model (SYNTHETIC inputs)                         //
    // ------------------------------------------------------------------ //

    private static ParseException assertRejected(String text, int line) {
        ParseException e = assertThrows(ParseException.class, () -> parseText(text), text);
        assertTrue(e.getMessage().matches("line " + line + ":\\d+ .+"), e.getMessage());
        return e;
    }

    @Test
    @DisplayName("SYNTHETIC: a file with two chains is rejected, also with the same pair in both")
    void twoChainsAreRejected() {
        String a = row("UNKNOWN|1|A|G|10", "cWW", "UNKNOWN|1|A|C|20");
        String b = row("UNKNOWN|1|B|G|10", "cWW", "UNKNOWN|1|B|C|20");

        ParseException same = assertRejected(a + b, 2);
        assertEquals(
            "line 2:0 a text file must have a single chain and a single model; found models: 1; chains: A, B",
            same.getMessage()
        );
        assertEquals(0, same.getErrorOffset());

        assertRejected(a + row("UNKNOWN|1|B|G|30", "cWW", "UNKNOWN|1|B|C|40"), 2);

        // the line is the first one with a second chain; the list has every chain of the file
        ParseException three = assertRejected(a + "\n" + a + b + row("UNKNOWN|1|C|G|10", "cWW", "UNKNOWN|1|C|C|20"), 4);
        assertTrue(three.getMessage().endsWith("found models: 1; chains: A, B, C"), three.getMessage());
    }

    @Test
    @DisplayName("SYNTHETIC: a file with two models is rejected, also with the same pair in both")
    void twoModelsAreRejected() {
        ParseException e = assertRejected(
            row("UNKNOWN|1|A|G|10", "cWW", "UNKNOWN|1|A|C|20") + row("UNKNOWN|2|A|G|10", "cWW", "UNKNOWN|2|A|C|20"),
            2
        );
        assertTrue(e.getMessage().endsWith("found models: 1, 2; chains: A"), e.getMessage());
    }

    @Test
    @DisplayName("SYNTHETIC: a line that joins two chains is rejected, at the column of the second unit id")
    void lineAcrossTwoChainsIsRejected() {
        String across = row("UNKNOWN|1|A|G|10", "cWW", "UNKNOWN|1|B|C|10");

        ParseException alone = assertRejected(across, 1);
        // "UNKNOWN|1|A|G|10", TAB, "cWW", TAB: the second unit id starts at column 21
        assertTrue(alone.getMessage().startsWith("line 1:21 "), alone.getMessage());
        assertEquals(21, alone.getErrorOffset());
        assertTrue(alone.getMessage().endsWith("found models: 1; chains: A, B"), alone.getMessage());

        assertRejected(row("UNKNOWN|1|A|G|5", "cWW", "UNKNOWN|1|A|C|51") + across, 2);
    }

    @Test
    @DisplayName("SYNTHETIC: a second chain or model only in a line of a discarded family rejects the file too")
    void discardedLinesAreCheckedToo() {
        String a = row("UNKNOWN|1|A|G|5", "cWW", "UNKNOWN|1|A|C|51");

        ParseException chain = assertRejected(a + row("UNKNOWN|1|B|A|1", "ncWW", "UNKNOWN|1|B|U|2"), 2);
        assertTrue(chain.getMessage().endsWith("found models: 1; chains: A, B"), chain.getMessage());

        ParseException model = assertRejected(a + a + row("UNKNOWN|2|A|A|1", "cBW", "UNKNOWN|2|A|U|2"), 3);
        assertTrue(model.getMessage().endsWith("found models: 1, 2; chains: A"), model.getMessage());
    }

    @Test
    @DisplayName("SYNTHETIC: an empty chain field is a chain of its own")
    void emptyChainIsAValue() throws Exception {
        String a = row("UNKNOWN|1|A|G|5", "cWW", "UNKNOWN|1|A|C|51");
        String none = row("UNKNOWN|1||G|6", "cWW", "UNKNOWN|1||C|50");

        ParseException e = assertRejected(a + none, 2);
        assertTrue(e.getMessage().endsWith("found models: 1; chains: A, (empty)"), e.getMessage());

        ExtendedRNASecondaryStructure s = parseText(none);
        assertEquals(1, s.getPairs().size());
        assertNull(s.getPairs().get(0).getResidue1().getAuthAsymId());
    }

    @Test
    @DisplayName("SYNTHETIC: several lines of one chain and one model are read, discarded families included")
    void oneChainAndOneModelAreAccepted() throws Exception {
        ExtendedRNASecondaryStructure s = parseText(
            row("UNKNOWN|2|B|G|5", "cWW", "UNKNOWN|2|B|C|51") +
            row("UNKNOWN|2|B|A|1", "ncWW", "UNKNOWN|2|B|U|2") +
            row("UNKNOWN|2|B|G|6", "cWW", "UNKNOWN|2|B|C|50")
        );

        assertEquals(2, s.getPairs().size());
        for (Pair p : s.getPairs()) {
            for (ResidueId id : List.of(p.getResidue1(), p.getResidue2())) {
                assertEquals("B", id.getAuthAsymId());
                assertEquals(2, id.getModelId());
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  End to end with a reference                                        //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("SYNTHETIC lines on the real reference 5LZA chain v: residues 17 and 17^A go to their own positions")
    void insertionCodeOnTheReference() throws Exception {
        // _pdbx_poly_seq_scheme of chain v: seq_id 2 = G 2, 17 = C 17, 18 = U 17 ins A, 73 = A 72
        String g2 = "UNKNOWN|1|v|G|2";
        String c17 = "UNKNOWN|1|v|C|17";
        String u17a = "UNKNOWN|1|v|U|17|||A";
        String a72 = "UNKNOWN|1|v|A|72";
        ExtendedRNASecondaryStructure parsed = parseText(
            row(c17, "cWW", g2) + row(g2, "cWW", c17) + row(u17a, "cWW", a72) + row(a72, "cWW", u17a)
        );

        List<Pair> pairs = ReferenceReindexer
            .reindex(parsed, ToolType.FR3D, reference("mmcif/5LZA_chain_v_C1prime.cif", "v"))
            .getPairs();

        assertEquals(2, pairs.size());
        assertPair(pairs.get(0), 1, 16, BondType.LEONTIS_WESTHOF_cWW, "2", "17");
        assertPair(pairs.get(1), 17, 72, BondType.LEONTIS_WESTHOF_cWW, "17^A", "72");
        assertEquals("C", pairs.get(0).getResidue2().getResidueName());
        assertEquals("U", pairs.get(1).getResidue1().getResidueName());
        assertEquals("A", pairs.get(1).getResidue1().getInsertionCode());
    }

    // ------------------------------------------------------------------ //
    //  The JSON format is still chosen from the content                   //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("JSON preceded by blank lines or by a byte order mark is read as before; an empty input, or one of only blanks, is rejected")
    void jsonPathIsUnchanged() throws Exception {
        String json;
        try (InputStream is = resource("rna-output/fr3d/4PLX_B_B_basepair.json")) {
            json = new String(is.readAllBytes(), StandardCharsets.UTF_8);
        }
        for (String text : List.of(json, "\r\n  \n" + json, "\uFEFF" + json)) {
            ExtendedRNASecondaryStructure s = parseText(text);
            assertEquals(31, s.getPairs().size());
            assertEquals("B", s.getHeaderInfo().get("Chain ID"));
            assertFalse(s.reportsInsertionCodes());
        }
        for (String blank : List.of("", " \r\n\t\n")) {
            ParseException e = assertThrows(ParseException.class, () -> parseText(blank));
            assertTrue(e.getMessage().startsWith("line 1:0 "), e.getMessage());
            assertEquals(0, e.getErrorOffset());
        }
    }
}
