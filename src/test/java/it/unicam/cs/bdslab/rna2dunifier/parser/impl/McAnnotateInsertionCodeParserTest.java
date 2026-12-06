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

import it.unicam.cs.bdslab.mcannotate.McAnnotateGrammarLexer;
import it.unicam.cs.bdslab.mcannotate.McAnnotateGrammarParser;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.text.ParseException;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.concurrent.atomic.AtomicInteger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import org.antlr.v4.runtime.BaseErrorListener;
import org.antlr.v4.runtime.CharStreams;
import org.antlr.v4.runtime.CommonTokenStream;
import org.antlr.v4.runtime.RecognitionException;
import org.antlr.v4.runtime.Recognizer;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * mc-annotate outputs with residues that carry an insertion code ({@code A190.A}) or a number that is not positive.
 *
 * <p>The parsed structure shows a residue only through the pairs that name it. On the real files the tests assert
 * what is observable that way; the residues that no real line names are checked with synthetic lines.
 */
@DisplayName("McAnnotateParser – insertion codes, chains and numbers")
class McAnnotateInsertionCodeParserTest {

    private static final String F_1FJG = "1FJG_A_1_MC_ANNOTATE.txt";
    private static final String F_5LZA = "5LZA_v_1-lower.txt";

    private static final String SEQUENCE_5LZA =
        "CGCGGGGNGGAGCAGCCUGGNAGCUCGUCGGGCUCAUAACCCGAAGAUCGUCGGNNCAAAUCCGGCCCCCGCAACCA";

    private static String read(String name) throws IOException {
        try (
            InputStream is = McAnnotateInsertionCodeParserTest.class
                .getClassLoader()
                .getResourceAsStream("rna-output/mc-annotate/txt/" + name)
        ) {
            assertNotNull(is, "Resource not found: " + name);
            return new String(is.readAllBytes(), StandardCharsets.UTF_8);
        }
    }

    private static ExtendedRNASecondaryStructure parse(String text) throws IOException, ParseException {
        return new McAnnotateParser().parse(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)));
    }

    private static McAnnotateGrammarParser grammarParser(String text, AtomicInteger errors) {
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
        return grammarParser;
    }

    /** Asserts that the grammar reads the text without errors, with the given number of lines in each section. */
    private static void assertSections(String text, int residues, int adjacent, int nonAdjacent, int basePairs) {
        AtomicInteger errors = new AtomicInteger();
        McAnnotateGrammarParser.McAnnotateFileContext file = grammarParser(text, errors).mcAnnotateFile();
        assertEquals(0, errors.get(), "syntax errors");
        assertEquals(residues, file.residueSection().residueLine().size(), "residue lines");
        assertEquals(adjacent, file.adjacentSection().adjacentLine().size(), "adjacent stackings");
        assertEquals(nonAdjacent, file.nonAdjacentSection().nonAdjacentLine().size(), "non-adjacent stackings");
        assertEquals(basePairs, file.basePairsSection().basePairLine().size(), "base pairs");
    }

    private static void assertNoSyntaxError(String text) {
        AtomicInteger errors = new AtomicInteger();
        grammarParser(text, errors).mcAnnotateFile();
        assertEquals(0, errors.get(), "syntax errors");
    }

    /** A residue as mc-annotate writes it: chain, number and, after a dot, the insertion code. */
    private static String written(ResidueId r) {
        return r.getAuthAsymId() + r.getAuthSeqId() + (r.getInsertionCode() == null ? "" : "." + r.getInsertionCode());
    }

    /** Position and residue of every residue that the pairs name; a residue must always be at the same position. */
    private static Map<String, Integer> positions(ExtendedRNASecondaryStructure s) {
        Map<String, Integer> positions = new HashMap<>();
        for (Pair p : s.getPairs()) {
            for (var side : List.of(Map.entry(p.getResidue1(), p.getPos1()), Map.entry(p.getResidue2(), p.getPos2()))) {
                Integer before = positions.put(written(side.getKey()), side.getValue());
                assertTrue(before == null || before.equals(side.getValue()), written(side.getKey()) + " at two positions");
            }
        }
        return positions;
    }

    private static Pair pair(ExtendedRNASecondaryStructure s, String first, String second, boolean stacking) {
        List<Pair> found = s
            .getPairs()
            .stream()
            .filter(p -> written(p.getResidue1()).equals(first) && written(p.getResidue2()).equals(second))
            .filter(p -> (p.getType() == BondType.STACKING) == stacking)
            .toList();
        assertEquals(1, found.size(), first + "-" + second);
        return found.getFirst();
    }

    private static void assertResidue(ResidueId r, String chain, int number, String insertionCode) {
        assertEquals(chain, r.getAuthAsymId());
        assertEquals(number, r.getAuthSeqId());
        assertEquals(insertionCode, r.getInsertionCode());
    }

    private static void assertPositions(Pair p, int pos1, int pos2) {
        assertEquals(pos1, p.getPos1());
        assertEquals(pos2, p.getPos2());
    }

    private static long cisWatsonCrick(ExtendedRNASecondaryStructure s) {
        return s.getPairs().stream().filter(p -> p.getType() == BondType.LEONTIS_WESTHOF_cWW).count();
    }

    /** The one-letter sequence of the residue section, read with plain string splitting. */
    private static String sequenceOf(String text) {
        StringBuilder sequence = new StringBuilder();
        text
            .lines()
            .takeWhile(line -> !line.startsWith("Adjacent stackings"))
            .skip(1)
            .map(line -> line.split("\\s+")[2])
            .forEach(name -> sequence.append(name.length() == 1 ? name : "N"));
        return sequence.toString();
    }

    // ------------------------------------------------------------------ //
    //  Real files                                                        //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("1FJG – no syntax error, every residue and every interaction line is read")
    void real1fjgIsReadInFull() throws Exception {
        String text = read(F_1FJG);
        assertSections(text, 1507, 892, 274, 975);

        ExtendedRNASecondaryStructure s = parse(text);

        assertEquals(1507, s.getSequence().length());
        assertEquals(sequenceOf(text), s.getSequence());
        assertEquals(2141, s.getPairs().size());
        assertEquals(892 + 274, s.getPairs().stream().filter(p -> p.getType() == BondType.STACKING).count());
        assertEquals(471, cisWatsonCrick(s));
    }

    @Test
    @DisplayName("1FJG – the residues with an insertion code that the pairs name: code, position and letter")
    void real1fjgInsertionCodes() throws Exception {
        ExtendedRNASecondaryStructure s = parse(read(F_1FJG));
        Map<String, Integer> positions = positions(s);

        // 17 of the 19 residues with a code: no line of the file names A190.E and A1030.D
        Map<String, String> expected = new LinkedHashMap<>();
        for (String residue : (
            "A129.A:118:G A190.A:180:C A190.B:181:C A190.C:182:C A190.D:183:U A190.F:185:G A190.G:186:G " +
            "A190.H:187:G A190.I:188:G A190.J:189:U A190.K:190:G A190.L:191:U A1003.A:976:G A1030.A:1004:G " +
            "A1030.B:1005:C A1030.C:1006:G A1361.A:1338:C"
        ).split(" ")) {
            String[] fields = residue.split(":", 2);
            expected.put(fields[0], fields[1]);
        }
        Map<String, String> found = new HashMap<>();
        positions.forEach((residue, position) -> {
            if (residue.contains(".")) {
                found.put(residue, position + ":" + s.getSequence().charAt(position));
            }
        });
        assertEquals(expected, found);

        assertEquals(0, positions.get("A5"));
        assertEquals(176, positions.get("A187"));
        assertEquals(179, positions.get("A190"));
        assertEquals(180, positions.get("A190.A"));
        assertEquals(191, positions.get("A190.L"));
    }

    @Test
    @DisplayName("1FJG – pairs that involve residues with an insertion code")
    void real1fjgPairsWithInsertionCodes() throws Exception {
        ExtendedRNASecondaryStructure s = parse(read(F_1FJG));

        // "A187-A190.L : C-U Wh/Wh pairing antiparallel cis one_hbond"
        Pair first = pair(s, "A187", "A190.L", false);
        assertResidue(first.getResidue1(), "A", 187, null);
        assertResidue(first.getResidue2(), "A", 190, "L");
        assertPositions(first, 176, 191);
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, first.getType());
        assertNull(first.getSaengerClassification());

        // "A190.A-A190.H : C-G Ww/Ww pairing antiparallel cis XIX"
        Pair second = pair(s, "A190.A", "A190.H", false);
        assertPositions(second, 180, 187);
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, second.getType());
        assertEquals("XIX", second.getSaengerClassification());

        // "A190-A190.A : adjacent_5p upward"
        Pair stacking = pair(s, "A190", "A190.A", true);
        assertPositions(stacking, 179, 180);
        assertEquals("upward", stacking.getStackingTopology());
    }

    @Test
    @DisplayName("1FJG – A190 and the residues A190.A … A190.L are distinct residues")
    void real1fjgResiduesWithTheSameNumber() throws Exception {
        Map<String, Integer> positions = positions(parse(read(F_1FJG)));

        List<String> family = positions.keySet().stream().filter(r -> r.equals("A190") || r.startsWith("A190.")).toList();
        // 12 of the 13: no line names A190.E
        assertEquals(12, family.size(), family.toString());
        assertEquals(12, family.stream().map(positions::get).distinct().count());
    }

    @Test
    @DisplayName("5LZA chain v – no syntax error, every residue and every interaction line is read")
    void real5lzaIsReadInFull() throws Exception {
        String text = read(F_5LZA);
        assertSections(text, 77, 40, 14, 31);

        ExtendedRNASecondaryStructure s = parse(text);

        // positions 7, 20, 54, 55: 4SU, H2U, 5MU, PSU; positions 16 and 17: v17 (C) and v17.A (U)
        assertEquals(SEQUENCE_5LZA, s.getSequence());
        for (int position : new int[] { 7, 20, 54, 55 }) {
            assertEquals('N', s.getSequence().charAt(position), "position " + position);
        }
        assertEquals('C', s.getSequence().charAt(16));
        assertEquals('U', s.getSequence().charAt(17));
        assertEquals(85, s.getPairs().size());
        assertEquals(40 + 14, s.getPairs().stream().filter(p -> p.getType() == BondType.STACKING).count());
        assertEquals(22, cisWatsonCrick(s));
    }

    @ParameterizedTest(name = "{0}")
    @ValueSource(strings = { F_1FJG, F_5LZA, "PAN2.mc-annotate.txt" })
    @DisplayName("the structure declares that the insertion codes are reported")
    void insertionCodesAreReported(String name) throws Exception {
        assertTrue(parse(read(name)).reportsInsertionCodes());
    }

    private static final Pattern ROW = Pattern.compile("^([A-Za-z])(\\d+)-([A-Za-z])(\\d+) : (.*)$");

    @ParameterizedTest(name = "{0}")
    @ValueSource(
        strings = {
            "1YMO_A.txt", "2K95_A.txt", "2M8K_A.txt", "4PLX_A.txt", "4PLX_B.txt", "4PLX_C.txt", "PAN2.mc-annotate.txt",
        }
    )
    @DisplayName("files without insertion codes – the same pairs as the lines of the file, line by line")
    void filesWithoutInsertionCodes(String name) throws Exception {
        String text = read(name);

        ExtendedRNASecondaryStructure s = parse(text);

        assertEquals(sequenceOf(text), s.getSequence());
        assertEquals(rowsOf(text), s.getPairs().stream().map(McAnnotateInsertionCodeParserTest::describe).toList());
        assertTrue(s.reportsInsertionCodes());
    }

    /** Reads the interaction lines with plain string splitting, in the form of {@link #describe(Pair)}. */
    private static List<String> rowsOf(String text) {
        Map<String, Integer> positions = new HashMap<>();
        List<String> names = new ArrayList<>();
        List<String> rows = new ArrayList<>();
        String section = "";
        for (String line : text.lines().map(String::strip).filter(l -> !l.isEmpty()).toList()) {
            if (line.contains("---") || line.startsWith("Number of")) {
                section = line;
            } else if (section.startsWith("Residue conformations")) {
                String[] fields = line.split("\\s+");
                positions.put(fields[0], names.size());
                names.add(fields[2]);
            } else {
                Matcher m = ROW.matcher(line);
                assertTrue(m.matches(), line);
                int pos1 = positions.get(m.group(1) + m.group(2));
                int pos2 = positions.get(m.group(3) + m.group(4));
                boolean stacking = !section.startsWith("Base-pairs");
                List<String> words = List.of(m.group(5).split("\\s+"));
                String saenger = stacking ? null : words.stream().filter(w -> w.matches("[XVI]+")).findFirst().orElse(null);
                String topology = stacking
                    ? words.stream().filter(w -> w.matches("upward|downward|inward|outward")).findFirst().orElse(null)
                    : null;
                rows.add(
                    String.join(
                        " ",
                        String.valueOf(pos1),
                        String.valueOf(pos2),
                        String.valueOf(stacking),
                        m.group(1),
                        m.group(2),
                        "null",
                        names.get(pos1),
                        m.group(3),
                        m.group(4),
                        "null",
                        names.get(pos2),
                        String.valueOf(saenger),
                        String.valueOf(topology)
                    )
                );
            }
        }
        return rows;
    }

    private static String describe(Pair p) {
        ResidueId first = p.getResidue1();
        ResidueId second = p.getResidue2();
        return String.join(
            " ",
            String.valueOf(p.getPos1()),
            String.valueOf(p.getPos2()),
            String.valueOf(p.getType() == BondType.STACKING),
            first.getAuthAsymId(),
            String.valueOf(first.getAuthSeqId()),
            String.valueOf(first.getInsertionCode()),
            first.getResidueName(),
            second.getAuthAsymId(),
            String.valueOf(second.getAuthSeqId()),
            String.valueOf(second.getInsertionCode()),
            second.getResidueName(),
            String.valueOf(p.getSaengerClassification()),
            String.valueOf(p.getStackingTopology())
        );
    }

    // ------------------------------------------------------------------ //
    //  Synthetic inputs                                                  //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("synthetic lines added to 1FJG – the residues that no real line names: A190.E, A1030.D, A1534")
    void syntheticLinesForUnpairedResidues1fjg() throws Exception {
        // SYNTHETIC: the real file followed, in memory, by two invented base-pair lines. Both have the form of the
        // real line "A190.A-A190.H : C-G Ww/Ww pairing antiparallel cis XIX" of the same file.
        String text =
            read(F_1FJG) +
            "A190.E-A190.H : U-G Ww/Ww pairing antiparallel cis XIX\n" +
            "A1030.D-A1534 : A-A Ww/Ww pairing antiparallel cis XIX\n";
        assertNoSyntaxError(text);

        ExtendedRNASecondaryStructure s = parse(text);

        assertEquals(2143, s.getPairs().size());
        Pair first = pair(s, "A190.E", "A190.H", false);
        assertResidue(first.getResidue1(), "A", 190, "E");
        assertPositions(first, 184, 187);
        assertEquals("U", first.getResidue1().getResidueName());
        Pair second = pair(s, "A1030.D", "A1534", false);
        assertResidue(second.getResidue1(), "A", 1030, "D");
        assertResidue(second.getResidue2(), "A", 1534, null);
        assertPositions(second, 1007, 1506);
        // with these lines all 19 residues with a code and all 13 residues of number 190 are named
        Map<String, Integer> positions = positions(s);
        assertEquals(19, positions.keySet().stream().filter(r -> r.contains(".")).count());
        assertEquals(13, positions.keySet().stream().filter(r -> r.equals("A190") || r.startsWith("A190.")).count());
    }

    @Test
    @DisplayName("synthetic lines added to 5LZA chain v – v17, v17.A and the residues 4SU, H2U, 5MU, PSU")
    void syntheticLinesForUnpairedResidues5lza() throws Exception {
        // SYNTHETIC: the real file followed, in memory, by three invented base-pair lines. All have the form of the
        // real line "v2-v71 : G-C Ww/Ww pairing antiparallel cis XIX" of the same file. No real line names a modified
        // residue, so the letters of the second field are invented too (the listener does not read them).
        String text =
            read(F_5LZA) +
            "v17-v17.A : C-U Ww/Ww pairing antiparallel cis XIX\n" +
            "v8-v20 : U-U Ww/Ww pairing antiparallel cis XIX\n" +
            "v54-v55 : U-U Ww/Ww pairing antiparallel cis XIX\n";
        assertNoSyntaxError(text);

        ExtendedRNASecondaryStructure s = parse(text);

        assertEquals(88, s.getPairs().size());
        Pair codes = pair(s, "v17", "v17.A", false);
        assertResidue(codes.getResidue1(), "v", 17, null);
        assertResidue(codes.getResidue2(), "v", 17, "A");
        assertPositions(codes, 16, 17);
        assertEquals("C", codes.getResidue1().getResidueName());
        assertEquals("U", codes.getResidue2().getResidueName());

        Pair first = pair(s, "v8", "v20", false);
        assertPositions(first, 7, 20);
        assertEquals("4SU", first.getResidue1().getResidueName());
        assertEquals("H2U", first.getResidue2().getResidueName());
        Pair second = pair(s, "v54", "v55", false);
        assertPositions(second, 54, 55);
        assertEquals("5MU", second.getResidue1().getResidueName());
        assertEquals("PSU", second.getResidue2().getResidueName());
        for (Pair p : List.of(first, second)) {
            assertEquals("N", p.getNucleotide1());
            assertEquals("N", p.getNucleotide2());
        }
    }

    /** A file with all the sections of mc-annotate. */
    private static String file(List<String> residues, List<String> adjacent, List<String> nonAdjacent, List<String> basePairs) {
        List<String> lines = new ArrayList<>();
        lines.add("Residue conformations -------------------------------------------");
        lines.addAll(residues);
        lines.add("Adjacent stackings ----------------------------------------------");
        lines.addAll(adjacent);
        lines.add("Non-Adjacent stackings ------------------------------------------");
        lines.addAll(nonAdjacent);
        lines.add("Number of stackings = " + (adjacent.size() + nonAdjacent.size()));
        lines.add("Number of adjacent stackings = " + adjacent.size());
        lines.add("Number of non adjacent stackings = " + nonAdjacent.size());
        lines.add("Base-pairs ------------------------------------------------------");
        lines.addAll(basePairs);
        return String.join("\n", lines) + "\n";
    }

    @Test
    @DisplayName("synthetic input – the same number in two chains gives two residues")
    void syntheticSameNumberInTwoChains() throws Exception {
        // SYNTHETIC: the real files have one chain. A10 and A11 and the lines "A10-A11 : adjacent_5p upward" and
        // "A10-A24 : A-U Ww/Ww pairing antiparallel cis XX" are real lines of 1FJG; B10 is a copy of A10.
        String text = file(
            List.of("A10 : A C3p_endo anti", "A11 : G C3p_endo anti", "B10 : A C3p_endo anti"),
            List.of("A10-A11 : adjacent_5p upward"),
            List.of(),
            List.of(
                "A10-B10 : A-A Ww/Ww pairing antiparallel cis XX",
                "B10-A11 : A-G Ww/Ww pairing antiparallel cis XX"
            )
        );
        assertNoSyntaxError(text);

        ExtendedRNASecondaryStructure s = parse(text);

        assertEquals("AGA", s.getSequence());
        assertEquals(3, s.getPairs().size());
        assertPositions(pair(s, "A10", "A11", true), 0, 1);
        Pair acrossChains = pair(s, "A10", "B10", false);
        assertPositions(acrossChains, 0, 2);
        assertResidue(acrossChains.getResidue1(), "A", 10, null);
        assertResidue(acrossChains.getResidue2(), "B", 10, null);
        assertPositions(pair(s, "B10", "A11", false), 2, 1);
    }

    @Test
    @DisplayName("synthetic input – the number 0 and a negative number are residues like the others")
    void syntheticZeroAndNegativeNumbers() throws Exception {
        // SYNTHETIC: no real sample has such numbers. Derived from the real lines "A5 : U C4p_exo anti",
        // "A9-A10 : adjacent_5p upward" and "A9-A25 : G-C Ww/Ww pairing antiparallel cis XIX" of 1FJG.
        String text = file(
            List.of("A-3 : G C3p_endo anti", "A0 : A C3p_endo anti", "A5 : U C4p_exo anti"),
            List.of("A-3-A0 : adjacent_5p upward"),
            List.of("A0-A5 : outward"),
            List.of("A-3-A5 : G-U Ww/Ww pairing antiparallel cis XIX")
        );
        assertNoSyntaxError(text);

        ExtendedRNASecondaryStructure s = parse(text);

        assertEquals("GAU", s.getSequence());
        assertEquals(3, s.getPairs().size());
        Pair stacking = pair(s, "A-3", "A0", true);
        assertResidue(stacking.getResidue1(), "A", -3, null);
        assertResidue(stacking.getResidue2(), "A", 0, null);
        assertPositions(stacking, 0, 1);
        assertPositions(pair(s, "A0", "A5", true), 1, 2);
    }

    @Test
    @DisplayName("synthetic input – a pair identifier with negative numbers is taken apart")
    void syntheticPairIdentifiersWithNegativeNumbers() throws Exception {
        // SYNTHETIC: no real sample has negative numbers. Derived from the real line
        // "A9-A25 : G-C Ww/Ww pairing antiparallel cis XIX" of 1FJG and from "A190.A : C C3p_endo anti".
        String text = file(
            List.of("A-4 : C C3p_endo anti", "A-3 : G C3p_endo anti", "A-3.A : C C3p_endo anti", "A5 : U C4p_exo anti"),
            List.of(),
            List.of(),
            List.of(
                "A-3-A5 : G-U Ww/Ww pairing antiparallel cis XIX",
                "A5-A-4 : U-C Ww/Ww pairing antiparallel cis XIX",
                "A-4-A-3.A : C-C Ww/Ww pairing antiparallel cis XIX"
            )
        );
        assertNoSyntaxError(text);

        ExtendedRNASecondaryStructure s = parse(text);

        assertEquals(3, s.getPairs().size());
        Pair first = pair(s, "A-3", "A5", false);
        assertResidue(first.getResidue1(), "A", -3, null);
        assertResidue(first.getResidue2(), "A", 5, null);
        assertPositions(first, 1, 3);
        assertPositions(pair(s, "A5", "A-4", false), 3, 0);
        Pair both = pair(s, "A-4", "A-3.A", false);
        assertResidue(both.getResidue2(), "A", -3, "A");
        assertPositions(both, 0, 2);
    }
}
