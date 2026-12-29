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
import java.util.Arrays;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.stream.Collectors;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;

/**
 * Barnaba outputs on compacted PDB files: the {@code # residue-map} lines, residue names of more than one character
 * and negative residue numbers.
 */
@DisplayName("BarnabaParser – compacted files, long residue names, negative numbers")
class BarnabaCompactParserTest {

    private static final String PAIRS_4PLX_A =
        "2-54 3-53 4-52 5-51 6-50 17-36 18-35 19-34 20-33 21-32 22-31 23-30 24-29 38-75 39-74 40-73 41-72 42-71 " +
        "43-70 44-69 45-68 46-67 47-66";

    private static final String PAIRS_4PLX_B =
        "2-54 3-53 4-52 5-51 6-50 7-66 17-36 18-35 19-34 20-33 21-32 22-31 23-30 24-29 38-75 39-74 40-73 41-72 " +
        "42-71 43-70 44-69 45-68 46-67";

    private static final String PAIRS_4PLX_C =
        "3-53 5-51 17-36 18-35 19-34 20-33 22-31 23-30 24-29 38-75 39-74 40-73 41-72 42-71 43-70 44-69 45-68 46-67";

    private static final String PAIRS_5LZA =
        "2-71 3-70 4-69 5-68 6-67 7-66 10-25 11-24 12-23 13-22 19-56 26-44 27-43 28-42 29-41 30-40 31-39 32-38 " +
        "49-65 50-64 51-63 52-62 53-61";

    private static final String STACKINGS_4PLX_A =
        "2-3 3-4 4-5 5-6 6-7 7-8 8-9 10-11 13-14 14-15 15-16 16-17 17-18 18-19 20-34 21-22 23-24 25-29 26-27 " +
        "27-28 29-30 34-35 36-37 39-75 41-42 41-73 42-43 43-44 45-46 46-47 48-49 50-66 51-52 52-53 53-54 " +
        "55-56 56-57 58-59 59-60 61-62 62-63 63-64 64-65 66-67 71-72 73-74";

    private static final String STACKINGS_4PLX_B =
        "2-3 4-5 6-7 7-8 8-9 13-14 14-15 15-16 16-17 17-18 18-19 20-34 21-22 23-24 23-31 25-29 26-27 27-28 " +
        "29-30 31-32 36-37 37-38 39-75 41-42 41-73 42-43 43-44 44-45 45-46 50-66 51-52 52-53 53-54 61-62 " +
        "63-64 64-65 71-72";

    private static final String STACKINGS_4PLX_C =
        "2-3 3-4 4-5 6-7 7-8 8-9 9-10 10-11 13-14 14-15 15-16 16-17 17-18 18-19 20-34 21-22 23-24 26-27 " +
        "27-28 29-30 31-32 34-35 36-37 37-38 39-75 40-74 41-42 41-73 42-43 43-44 44-45 45-46 46-47 50-66 " +
        "52-53 53-54 62-63 63-64 64-65 71-72";

    private static final String STACKINGS_5LZA =
        "2-3 2-72 4-70 5-6 9-45 9-46 11-12 12-13 14-22 15-59 18-57 18-58 19-57 21-46 21-48 22-23 23-24 24-25 " +
        "26-27 29-42 31-32 32-33 35-36 37-38 38-39 42-43 43-44 44-45 49-50 52-63 53-54 53-62 54-55 58-61 " +
        "59-60 64-65 67-68 68-69 70-71 72-73 75-76";

    private static ExtendedRNASecondaryStructure parseResource(String name) throws IOException, ParseException {
        try (InputStream is = open(name)) {
            return new BarnabaParser().parse(is);
        }
    }

    private static InputStream open(String name) {
        InputStream is = BarnabaCompactParserTest.class.getClassLoader().getResourceAsStream("rna-output/barnaba/" + name);
        assertNotNull(is, "Resource not found: " + name);
        return is;
    }

    private static ExtendedRNASecondaryStructure parseCompact(String molecule, String kind)
        throws IOException, ParseException {
        return parseResource("extrarnas-compact/" + molecule + ".compact.pdb.ANNOTATE." + kind + ".out");
    }

    private static ExtendedRNASecondaryStructure parseText(String text) throws IOException, ParseException {
        return new BarnabaParser().parse(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)));
    }

    /** The pairs as unordered couples of author numbers, written {@code lower-higher}. */
    private static Set<String> authorPairs(List<Pair> pairs) {
        return pairs
            .stream()
            .map(p -> {
                int first = p.getResidue1().getAuthSeqId();
                int second = p.getResidue2().getAuthSeqId();
                return Math.min(first, second) + "-" + Math.max(first, second);
            })
            .collect(Collectors.toSet());
    }

    private static Set<String> expected(String pairs) {
        return Set.of(pairs.split(" "));
    }

    private static List<Pair> cisWatsonCrick(ExtendedRNASecondaryStructure s) {
        return s.getPairs().stream().filter(p -> p.getType() == BondType.fromString("cWW")).toList();
    }

    private static void assertNoInsertionCode(ExtendedRNASecondaryStructure s) {
        for (Pair p : s.getPairs()) {
            assertNull(p.getResidue1().getInsertionCode(), p.toString());
            assertNull(p.getResidue2().getInsertionCode(), p.toString());
        }
    }

    private static void assertResidue(ResidueId residue, int number, String insertionCode, String name) {
        assertEquals(number, residue.getAuthSeqId());
        assertEquals(insertionCode, residue.getInsertionCode());
        assertEquals(name, residue.getResidueName());
    }

    // ------------------------------------------------------------------ //
    //  Real compacted files                                              //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}: {1} pairs, {2} cWW")
    @CsvSource({ "4PLX_B_1, 38, 23, B", "4PLX_C_1, 37, 18, C", "4PLX_A_1, 37, 23, A" })
    @DisplayName("compacted pairing files of 4PLX – cWW pairs in author numbers")
    void compactPairing4plx(String molecule, int pairs, int canonical, String chain) throws Exception {
        ExtendedRNASecondaryStructure s = parseCompact(molecule, "pairing");

        assertTrue(s.reportsInsertionCodes());
        assertEquals(pairs, s.getPairs().size());
        assertEquals(canonical, cisWatsonCrick(s).size());
        String list = switch (chain) {
            case "A" -> PAIRS_4PLX_A;
            case "B" -> PAIRS_4PLX_B;
            default -> PAIRS_4PLX_C;
        };
        assertEquals(expected(list), authorPairs(cisWatsonCrick(s)));
        assertNoInsertionCode(s);
    }

    @Test
    @DisplayName("compacted pairing file of 5LZA – cWW pairs in author numbers")
    void compactPairing5lza() throws Exception {
        ExtendedRNASecondaryStructure s = parseCompact("5LZA_v_1-lower", "pairing");

        assertTrue(s.reportsInsertionCodes());
        assertEquals(37, s.getPairs().size());
        assertEquals(23, cisWatsonCrick(s).size());
        assertEquals(expected(PAIRS_5LZA), authorPairs(cisWatsonCrick(s)));
        assertNoInsertionCode(s);
    }

    @Test
    @DisplayName("compacted pairing file of 5LZA – a residue name of more than one character takes one position")
    void compactLongNames5lza() throws Exception {
        ExtendedRNASecondaryStructure s = parseCompact("5LZA_v_1-lower", "pairing");

        String sequence = s.getSequence();
        assertEquals(77, sequence.length());
        assertEquals("CGCGGGGNGGAGCAGCCUGGNAGCUCGUCGGGCUCAUAACCCGAAGAUCGUCGGNNCAAAUCCGGCCCCCGCAACCA", sequence);
        for (int position : new int[] { 7, 20, 54, 55 }) {
            assertEquals('N', sequence.charAt(position), "position " + position);
        }
        assertTrue(s.getPairs().stream().allMatch(p -> p.getPos1() <= 76 && p.getPos2() <= 76));

        // row "4SU_8_0 A_14_0 WHt"
        Pair pair = s
            .getPairs()
            .stream()
            .filter(p -> p.getPos1() == 7 && p.getPos2() == 13)
            .findFirst()
            .orElseThrow(() -> new AssertionError("No pair between positions 7 and 13"));
        assertEquals("N", pair.getNucleotide1());
        assertEquals("A", pair.getNucleotide2());
        assertEquals(BondType.fromString("tWH"), pair.getType());
        assertResidue(pair.getResidue1(), 8, null, "4SU");
        assertResidue(pair.getResidue2(), 14, null, "A");
    }

    @ParameterizedTest(name = "{0}: {1} stacking pairs")
    @CsvSource({
        "4PLX_A_1, 46, " + STACKINGS_4PLX_A,
        "4PLX_B_1, 37, " + STACKINGS_4PLX_B,
        "4PLX_C_1, 40, " + STACKINGS_4PLX_C,
        "5LZA_v_1-lower, 41, " + STACKINGS_5LZA,
    })
    @DisplayName("compacted stacking files – all the stacking pairs, also between consecutive residues, in author numbers")
    void compactStacking(String molecule, int pairs, String authorNumbers) throws Exception {
        ExtendedRNASecondaryStructure s = parseCompact(molecule, "stacking");

        assertTrue(s.reportsInsertionCodes());
        assertEquals(pairs, s.getPairs().size());
        assertEquals(expected(authorNumbers), authorPairs(s.getPairs()));
        assertTrue(s.getPairs().stream().allMatch(p -> p.getType() == BondType.STACKING));
        assertNoInsertionCode(s);
    }

    // ------------------------------------------------------------------ //
    //  Real files without a residue map                                  //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}: {1} pairs")
    @CsvSource({
        "1YMO_A.pdb.ANNOTATE.pairing, 32",
        "1YMO_A.pdb.ANNOTATE.stacking, 27",
        "2K95_A.pdb.ANNOTATE.pairing, 35",
        "2K95_A.pdb.ANNOTATE.stacking, 29",
        "2M8K_A.pdb.ANNOTATE.pairing, 29",
        "2M8K_A.pdb.ANNOTATE.stacking, 28",
        "3J6B_A_A.pdb.ANNOTATE.pairing, 1494",
        "3J6B_A_A.pdb.ANNOTATE.stacking, 1560",
        "4PLX_A.pdb.ANNOTATE.pairing, 37",
        "4PLX_A.pdb.ANNOTATE.stacking, 46",
        "4PLX_B.pdb.ANNOTATE.pairing, 38",
        "4PLX_B.pdb.ANNOTATE.stacking, 37",
        "4PLX_C.pdb.ANNOTATE.pairing, 37",
        "4PLX_C.pdb.ANNOTATE.stacking, 40",
    })
    @DisplayName("files without a residue map – every row is a pair, in the order of the file, and the numbers read are the author numbers")
    void filesWithoutMap(String name, int pairs) throws Exception {
        ExtendedRNASecondaryStructure s = parseResource(name + ".out");
        String text;
        try (InputStream is = open(name + ".out")) {
            text = new String(is.readAllBytes(), StandardCharsets.UTF_8);
        }

        assertFalse(s.reportsInsertionCodes());
        assertEquals(pairs, s.getPairs().size());
        assertEquals(rowsOf(text), s.getPairs().stream().map(BarnabaCompactParserTest::describe).toList());
        assertNoInsertionCode(s);
    }

    /** Reads the rows with plain string splitting, in the order of the file and in the form of {@link #describe(Pair)}. */
    private static List<String> rowsOf(String text) {
        Map<String, Integer> positions = new HashMap<>();
        List<String> rows = new ArrayList<>();
        for (String line : text.lines().map(String::strip).filter(l -> !l.isEmpty()).toList()) {
            if (line.startsWith("# sequence ")) {
                for (String element : line.substring("# sequence ".length()).split("-")) {
                    positions.put(element.split("_")[1], positions.size());
                }
            } else if (!line.startsWith("#")) {
                String[] fields = line.split("\\s+");
                String[] first = fields[0].split("_");
                String[] second = fields[1].split("_");
                Integer pos1 = positions.get(first[1]);
                Integer pos2 = positions.get(second[1]);
                if (pos1 == null || pos2 == null) {
                    continue;
                }
                rows.add(String.join(" ", pos1.toString(), pos2.toString(), first[0], second[0], first[1], second[1], first[0], second[0]));
            }
        }
        return rows;
    }

    /** Positions, nucleotides, author numbers and residue names of a pair. */
    private static String describe(Pair p) {
        return Arrays.stream(
            new Object[] {
                p.getPos1(),
                p.getPos2(),
                p.getNucleotide1(),
                p.getNucleotide2(),
                p.getResidue1().getAuthSeqId(),
                p.getResidue2().getAuthSeqId(),
                p.getResidue1().getResidueName(),
                p.getResidue2().getResidueName(),
            }
        )
            .map(String::valueOf)
            .collect(Collectors.joining(" "));
    }

    // ------------------------------------------------------------------ //
    //  Synthetic inputs                                                  //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("synthetic input – insertion code of the residue map")
    void syntheticInsertionCode() throws Exception {
        // Synthetic: no real interaction involves the residue with an insertion code. The map line of index 18 is the
        // real line "# residue-map 18 17 A" of 5LZA_v; a line without a code ends with blanks, as in the real files.
        // Index 20 is in the map but not in the sequence: its pair is discarded.
        ExtendedRNASecondaryStructure s = parseText(
            "# residue-map 17 16  \n" +
            "# residue-map 18 17 A\n" +
            "# residue-map 19 18  \n" +
            "# residue-map 20 19  \n" +
            "# sequence G_17_0-C_18_0-A_19_0\n" +
            "G_17_0 C_18_0 WCc\n" +
            "G_17_0 C_20_0 WCc\n"
        );

        assertTrue(s.reportsInsertionCodes());
        assertEquals("GCA", s.getSequence());
        assertEquals(1, s.getPairs().size());
        Pair pair = s.getPairs().getFirst();
        assertEquals(0, pair.getPos1());
        assertEquals(1, pair.getPos2());
        assertResidue(pair.getResidue1(), 16, null, "G");
        assertResidue(pair.getResidue2(), 17, "A", "C");
    }

    @Test
    @DisplayName("synthetic input – negative numbers in the residue map")
    void syntheticNegativeNumbersInMap() throws Exception {
        // Synthetic: no real sample has negative numbers. Derived from the real line "# residue-map 19 18  ".
        ExtendedRNASecondaryStructure s = parseText(
            "# residue-map 1 -3  \n" +
            "# residue-map 2 -2  \n" +
            "# residue-map 3 -1  \n" +
            "# sequence A_1_0-C_2_0-G_3_0\n" +
            "A_1_0 G_3_0 WWc\n"
        );

        assertTrue(s.reportsInsertionCodes());
        assertEquals(1, s.getPairs().size());
        assertResidue(s.getPairs().getFirst().getResidue1(), -3, null, "A");
        assertResidue(s.getPairs().getFirst().getResidue2(), -1, null, "G");
    }

    @Test
    @DisplayName("synthetic input – negative numbers in a file without a residue map")
    void syntheticNegativeNumbersWithoutMap() throws Exception {
        // Synthetic: no real sample has negative numbers. Derived from the shape of the real line
        // "# sequence G_1_0-G_2_0-G_3_0-..." and of the row "G_1_0 C_29_0 WCc" of 1YMO_A.
        ExtendedRNASecondaryStructure s = parseText("# sequence A_-3_0-C_-2_0-G_-1_0\nA_-3_0 G_-1_0 WWc\n");

        assertFalse(s.reportsInsertionCodes());
        assertEquals("ACG", s.getSequence());
        assertEquals(1, s.getPairs().size());
        Pair pair = s.getPairs().getFirst();
        assertEquals(0, pair.getPos1());
        assertEquals(2, pair.getPos2());
        assertResidue(pair.getResidue1(), -3, null, "A");
        assertResidue(pair.getResidue2(), -1, null, "G");
    }

    private static void assertRejected(String text, int line, String description) {
        ParseException e = assertThrows(ParseException.class, () -> parseText(text));
        assertTrue(e.getMessage().startsWith("line " + line + ":"), e.getMessage());
        assertTrue(e.getMessage().contains(description), e.getMessage());
    }

    @ParameterizedTest(name = "\"{0}\"")
    @CsvSource(
        delimiter = ';',
        value = {
            "# residue-map",
            "# residue-map 2",
            "# residue-map two 2",
            "# residue-map 2 two",
            "# residue-map 2 2 AB",
            "# residue-map 2 2 A B",
        }
    )
    @DisplayName("synthetic input – a malformed residue-map line is rejected")
    void syntheticMalformedMapLine(String mapLine) {
        // Synthetic: variations of the real line "# residue-map 18 17 A" of 5LZA_v.
        assertRejected(
            "# residue-map 1 1  \n" + mapLine + "\n# sequence G_1_0\n",
            2,
            "malformed residue-map line"
        );
    }

    @Test
    @DisplayName("synthetic input – an index that appears twice in the residue map is rejected")
    void syntheticDuplicateIndex() {
        // Synthetic: the real line "# residue-map 18 17 A" of 5LZA_v, followed by a second entry for index 18.
        assertRejected("# residue-map 18 17 A\n# residue-map 18 18  \n# sequence G_18_0\n", 2, "index 18 appears twice");
    }

    @Test
    @DisplayName("synthetic input – a sequence index without a residue-map entry is rejected")
    void syntheticSequenceIndexWithoutEntry() {
        // Synthetic: derived from the real lines "# residue-map 18 17 A" and "# sequence ..." of 5LZA_v.
        assertRejected("# residue-map 18 17 A\n# sequence G_18_0-C_19_0\n", 2, "index 19 has no residue-map entry");
    }

    @Test
    @DisplayName("synthetic input – an interaction index without a residue-map entry is rejected")
    void syntheticInteractionIndexWithoutEntry() {
        // Synthetic: derived from the real line "# residue-map 18 17 A" and the row "4SU_8_0 A_14_0 WHt" of 5LZA_v.
        assertRejected(
            "# residue-map 18 17 A\n# sequence G_18_0\nG_18_0 A_14_0 WHt\n",
            3,
            "index 14 has no residue-map entry"
        );
    }
}
