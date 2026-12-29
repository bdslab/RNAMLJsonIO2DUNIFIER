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

import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.ByteArrayInputStream;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.ParseException;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.Stream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.EnumSource;
import org.junit.jupiter.params.provider.MethodSource;

/**
 * Syntax errors, empty input, byte order mark and numbers out of range, for the seven parsers.
 *
 * <p>The expected values on the real files (the number of pairs of every recognised fixture, and the mutated lines)
 * were taken with the parsers as they were before the syntax errors were reported, and checked on the text of the
 * files; those of the stacking files of Barnaba were counted on the text, one pair per row. The mutated inputs are SYNTHETIC: each is the real file with one change on its first data line.
 */
@DisplayName("Parsers: syntax errors, empty input, BOM, numbers out of range")
class ParserSyntaxErrorTest {

    private static final String BOM = "\uFEFF";

    /** Every recognised fixture: tool, path under src/test/resources, number of pairs. */
    private static final String[][] FIXTURES = {
        { "BARNABA", "rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out", "32" },
        { "BARNABA", "rna-output/barnaba/1YMO_A.pdb.ANNOTATE.stacking.out", "27" },
        { "BARNABA", "rna-output/barnaba/2K95_A.pdb.ANNOTATE.pairing.out", "35" },
        { "BARNABA", "rna-output/barnaba/2K95_A.pdb.ANNOTATE.stacking.out", "29" },
        { "BARNABA", "rna-output/barnaba/2M8K_A.pdb.ANNOTATE.pairing.out", "29" },
        { "BARNABA", "rna-output/barnaba/2M8K_A.pdb.ANNOTATE.stacking.out", "28" },
        { "BARNABA", "rna-output/barnaba/3J6B_A_A.pdb.ANNOTATE.pairing.out", "1494" },
        { "BARNABA", "rna-output/barnaba/3J6B_A_A.pdb.ANNOTATE.stacking.out", "1560" },
        { "BARNABA", "rna-output/barnaba/4PLX_A.pdb.ANNOTATE.pairing.out", "37" },
        { "BARNABA", "rna-output/barnaba/4PLX_A.pdb.ANNOTATE.stacking.out", "46" },
        { "BARNABA", "rna-output/barnaba/4PLX_B.pdb.ANNOTATE.pairing.out", "38" },
        { "BARNABA", "rna-output/barnaba/4PLX_B.pdb.ANNOTATE.stacking.out", "37" },
        { "BARNABA", "rna-output/barnaba/4PLX_C.pdb.ANNOTATE.pairing.out", "37" },
        { "BARNABA", "rna-output/barnaba/4PLX_C.pdb.ANNOTATE.stacking.out", "40" },
        { "BARNABA", "rna-output/barnaba/extrarnas-compact/4PLX_A_1.compact.pdb.ANNOTATE.pairing.out", "37" },
        { "BARNABA", "rna-output/barnaba/extrarnas-compact/4PLX_A_1.compact.pdb.ANNOTATE.stacking.out", "46" },
        { "BARNABA", "rna-output/barnaba/extrarnas-compact/4PLX_B_1.compact.pdb.ANNOTATE.pairing.out", "38" },
        { "BARNABA", "rna-output/barnaba/extrarnas-compact/4PLX_B_1.compact.pdb.ANNOTATE.stacking.out", "37" },
        { "BARNABA", "rna-output/barnaba/extrarnas-compact/4PLX_C_1.compact.pdb.ANNOTATE.pairing.out", "37" },
        { "BARNABA", "rna-output/barnaba/extrarnas-compact/4PLX_C_1.compact.pdb.ANNOTATE.stacking.out", "40" },
        { "BARNABA", "rna-output/barnaba/extrarnas-compact/5LZA_v_1-lower.compact.pdb.ANNOTATE.pairing.out", "37" },
        { "BARNABA", "rna-output/barnaba/extrarnas-compact/5LZA_v_1-lower.compact.pdb.ANNOTATE.stacking.out", "41" },
        { "BPNET", "rna-output/bpnet/1YMO_A.1YMO_A.out", "21" },
        { "BPNET", "rna-output/bpnet/2K95_A.2K95_A.out", "24" },
        { "BPNET", "rna-output/bpnet/2M8K_A.2M8K_A.out", "24" },
        { "BPNET", "rna-output/bpnet/4PLX_A.4PLX_A.out", "36" },
        { "BPNET", "rna-output/bpnet/4PLX_B.4PLX_B.out", "33" },
        { "BPNET", "rna-output/bpnet/4PLX_C.4PLX_C.out", "32" },
        { "BPNET", "rna-output/bpnet/5LZA_v_1-lower.5LZA_v_1-lower.out", "26" },
        { "FR3D", "rna-output/fr3d/1FJG_A_1_basepair.txt", "649" },
        { "FR3D", "rna-output/fr3d/1YMO_A_A_basepair.json", "18" },
        { "FR3D", "rna-output/fr3d/2K95_A_A_basepair.json", "20" },
        { "FR3D", "rna-output/fr3d/2M8K_A_A_basepair.json", "23" },
        { "FR3D", "rna-output/fr3d/4PLX_A_A_basepair.json", "34" },
        { "FR3D", "rna-output/fr3d/4plx_B_1_basepair.txt", "31" },
        { "FR3D", "rna-output/fr3d/4PLX_B_B_basepair.json", "31" },
        { "FR3D", "rna-output/fr3d/4PLX_C_C_basepair.json", "30" },
        { "FR3D", "rna-output/fr3d/5LZA_v_1-lower_basepair.txt", "26" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/1FJG_A_1_MC_ANNOTATE.txt", "2141" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/1YMO_A.txt", "55" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/2K95_A.txt", "56" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/2M8K_A.txt", "59" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/4PLX_A.txt", "96" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/4PLX_B.txt", "88" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/4PLX_C.txt", "81" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/5LZA_v_1-lower.txt", "85" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/PAN2.mc-annotate.txt", "62" },
        { "RNAPOLIS", "rna-output/rnapolis/1YMO_A.3db", "24" },
        { "RNAPOLIS", "rna-output/rnapolis/2K95_A.3db", "27" },
        { "RNAPOLIS", "rna-output/rnapolis/2M8K_A.3db", "27" },
        { "RNAPOLIS", "rna-output/rnapolis/4PLX_A.3db", "37" },
        { "RNAPOLIS", "rna-output/rnapolis/4PLX_B.3db", "36" },
        { "RNAPOLIS", "rna-output/rnapolis/4PLX_C.3db", "35" },
        { "RNAVIEW", "rna-output/rnaview/1FJG_A_1.pdb.out", "1080" },
        { "RNAVIEW", "rna-output/rnaview/1YMO_A.pdb.out", "39" },
        { "RNAVIEW", "rna-output/rnaview/1YMO_A.pdb_sort.out", "21" },
        { "RNAVIEW", "rna-output/rnaview/2K95_A.pdb.out", "38" },
        { "RNAVIEW", "rna-output/rnaview/2K95_A.pdb_sort.out", "23" },
        { "RNAVIEW", "rna-output/rnaview/2M8K_A.pdb.out", "39" },
        { "RNAVIEW", "rna-output/rnaview/2M8K_A.pdb_sort.out", "23" },
        { "RNAVIEW", "rna-output/rnaview/4PLX_A.pdb.out", "44" },
        { "RNAVIEW", "rna-output/rnaview/4PLX_A.pdb_sort.out", "34" },
        { "RNAVIEW", "rna-output/rnaview/4V9D_AV_1.pdb.out", "44" },
        { "X3DNA", "rna-output/x3dna-dssr/1FJG_A_1_dssr.json", "779" },
        { "X3DNA", "rna-output/x3dna-dssr/1YMO_A.json", "22" },
        { "X3DNA", "rna-output/x3dna-dssr/1YMO_A_dssr.json", "22" },
        { "X3DNA", "rna-output/x3dna-dssr/2K95_A_dssr.json", "26" },
        { "X3DNA", "rna-output/x3dna-dssr/2M8K_A_dssr.json", "24" },
        { "X3DNA", "rna-output/x3dna-dssr/3J6B_A_A_dssr.json", "1244" },
        { "X3DNA", "rna-output/x3dna-dssr/4PLX_A_dssr.json", "37" },
        { "X3DNA", "rna-output/x3dna-dssr/4PLX_B_dssr.json", "38" },
        { "X3DNA", "rna-output/x3dna-dssr/4PLX_C_dssr.json", "37" },
        { "X3DNA", "rna-output/x3dna-dssr/5LZA_a_1_dssr.json", "787" },
        { "RNAPOLIS", "test/rnapolis/rnapolis_complete.3db", "12" },
        { "RNAPOLIS", "test/rnapolis/rnapolis_only_sequence.3db", "0" },
        { "RNAPOLIS", "test/rnapolis/rnapolis_simple_pairs.3db", "5" }
    };

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static Path resource(String relative) {
        return Path.of("src/test/resources").resolve(relative);
    }

    private static String text(String relative) throws IOException {
        return Files.readString(resource(relative), StandardCharsets.UTF_8).replace("\r\n", "\n");
    }

    private static ExtendedRNASecondaryStructure parse(ToolType tool, String text) throws IOException, ParseException {
        return ParserFactory.getParser(tool).parse(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)));
    }

    private static String residue(ResidueId r) {
        return r == null
            ? "null"
            : String.join("/", String.valueOf(r.getPdbId()), String.valueOf(r.getModelId()), String.valueOf(r.getAuthAsymId()),
                String.valueOf(r.getAuthSeqId()), String.valueOf(r.getInsertionCode()), String.valueOf(r.getResidueName()),
                String.valueOf(r.getLabelAsymId()), String.valueOf(r.getLabelSeqId()));
    }

    /** Every field of the structure, as text. */
    private static String signature(ExtendedRNASecondaryStructure s) {
        StringBuilder b = new StringBuilder();
        b.append(s.getSequence()).append('|').append(s.reportsInsertionCodes()).append('|').append(new TreeMap<>(s.getHeaderInfo())).append('\n');
        for (Pair p : s.getPairs()) {
            b.append(Stream.of(p.getPos1(), p.getPos2(), p.getType(), p.getNucleotide1(), p.getNucleotide2(), p.getFirstEdge(), p.getSecondEdge(),
                    p.getStrandOrientation(), p.getSaengerClassification(), p.getStackingTopology(), residue(p.getResidue1()), residue(p.getResidue2()))
                .map(String::valueOf)
                .collect(Collectors.joining(" "))).append('\n');
        }
        return b.append(s.getCanonical().size()).toString();
    }

    private static final Pattern FORMAT = Pattern.compile("(?s)line (\\d+):(\\d+) .+");

    /** The message is "line L:C description" and the error offset is the column C. */
    private static void assertFormat(ParseException e) {
        Matcher m = FORMAT.matcher(String.valueOf(e.getMessage()));
        assertTrue(m.matches(), e.getMessage());
        assertEquals(Integer.parseInt(m.group(2)), e.getErrorOffset(), e.getMessage());
    }

    private static Stream<Arguments> fixtures() {
        return Arrays.stream(FIXTURES).map(f -> Arguments.of(ToolType.valueOf(f[0]), f[1], Integer.parseInt(f[2])));
    }

    // ------------------------------------------------------------------ //
    //  a) Empty input                                                     //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @EnumSource(ToolType.class)
    @DisplayName("a. Input empty, of only blanks, or of only a BOM: ParseException at line 1:0, error offset 0, for each of the seven parsers")
    void emptyInputIsRejected(ToolType tool) {
        for (String input : List.of("", " ", " \r\n\t\n", "\n\n\n", BOM, BOM + " \n")) {
            ParseException e = assertThrows(ParseException.class, () -> parse(tool, input), tool + " " + input.length() + " chars");
            assertTrue(e.getMessage().startsWith("line 1:0 "), e.getMessage());
            assertEquals(0, e.getErrorOffset());
            assertFormat(e);
        }
    }

    // ------------------------------------------------------------------ //
    //  b) Byte order mark                                                 //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{1}")
    @MethodSource("fixtures")
    @DisplayName("b. Each recognised fixture preceded by a BOM gives the same structure, field by field, as without it, and nothing on the standard error")
    void byteOrderMarkIsTolerated(ToolType tool, String path, int pairs) throws Exception {
        String content = Files.readString(resource(path), StandardCharsets.UTF_8);
        ExtendedRNASecondaryStructure without = parse(tool, content);
        PrintStream original = System.err;
        ByteArrayOutputStream captured = new ByteArrayOutputStream();
        System.setErr(new PrintStream(captured, true, StandardCharsets.UTF_8));
        ExtendedRNASecondaryStructure with;
        try {
            with = parse(tool, BOM + content);
        } finally {
            System.setErr(original);
        }
        assertEquals("", captured.toString(StandardCharsets.UTF_8), "the BOM is dropped, not recovered from by ANTLR");
        assertEquals(pairs, without.getPairs().size());
        assertEquals(signature(without), signature(with));
    }

    // ------------------------------------------------------------------ //
    //  f) Non regression                                                  //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{1}")
    @MethodSource("fixtures")
    @DisplayName("f. Non regression: each recognised fixture is read without exception, with the expected number of pairs")
    void fixturesAreReadAsBefore(ToolType tool, String path, int pairs) throws Exception {
        ExtendedRNASecondaryStructure s = ParserFactory.getParser(tool).parse(Files.newInputStream(resource(path)));
        assertEquals(pairs, s.getPairs().size());
    }

    // ------------------------------------------------------------------ //
    //  c) Mutated real files (SYNTHETIC)                                  //
    // ------------------------------------------------------------------ //

    private static String mutate(String text, String lineRegex, String kind) {
        String[] lines = text.split("\n", -1);
        int i = -1;
        for (int k = 0; k < lines.length; k++) {
            if (lines[k].matches(lineRegex)) {
                i = k;
                break;
            }
        }
        assertTrue(i >= 0, "no line matches " + lineRegex);
        List<String> l = new ArrayList<>(Arrays.asList(lines));
        String x = l.get(i);
        switch (kind) {
            case "stray line" -> l.add(i, "THIS LINE DOES NOT BELONG TO THE FORMAT");
            case "truncated line" -> l.set(i, x.substring(0, Math.max(1, x.length() / 2)));
            case "@" -> {
                int at = -1;
                for (int c = x.length() / 3; c < x.length(); c++) {
                    if (Character.isDigit(x.charAt(c))) {
                        at = c;
                        break;
                    }
                }
                if (at < 0) at = x.length() / 2;
                l.set(i, x.substring(0, at) + "@" + x.substring(at + 1));
            }
            case "number beyond int" -> {
                Matcher m = Pattern.compile("\\d{2,}").matcher(x);
                assertTrue(m.find(), "no number on the line: " + x);
                l.set(i, x.substring(0, m.start()) + "99999999999" + x.substring(m.end()));
            }
            default -> throw new IllegalArgumentException(kind);
        }
        return String.join("\n", l);
    }

    private static final String[] KINDS = { "stray line", "truncated line", "@", "number beyond int" };

    /** parser, smallest real file of the tool, regex of its first data line */
    private static final String[][] SPECS = {
        { "BARNABA", "BARNABA", "rna-output/barnaba/2K95_A.pdb.ANNOTATE.pairing.out", "^[^#\\s].*" },
        { "BPNET", "BPNET", "rna-output/bpnet/2K95_A.2K95_A.out", "^\\s+\\d+\\s+\\d+\\s+\\S+\\s+\\?\\s+\\S+\\s+\\d+\\s+\\d+.*" },
        { "FR3D (JSON)", "FR3D", "rna-output/fr3d/2K95_A_A_basepair.json", ".*\"seq_id1\".*" },
        { "FR3D (text)", "FR3D", "rna-output/fr3d/4plx_B_1_basepair.txt", ".*\\|.*" },
        { "MCANNOTATE", "MCANNOTATE", "rna-output/mc-annotate/txt/2K95_A.txt", "^\\S+-\\S+ : \\S+-\\S+ .*" },
        { "RNAPOLIS", "RNAPOLIS", "rna-output/rnapolis/2K95_A.3db", "^cWW .*" },
        { "RNAVIEW", "RNAVIEW", "rna-output/rnaview/2K95_A.pdb.out", "^\\s*\\d+_\\d+,.*" },
        { "X3DNA", "X3DNA", "rna-output/x3dna-dssr/2K95_A_dssr.json", ".*\"nt1\".*" } };

    /** What the mutated input does now: it throws a ParseException ("syntax error") or it does not ("other"), with the reason. */
    private static final String SYNTAX = "syntax error";
    private static final String LISTENER = "not a syntax error: validation of the listener, unchanged";
    private static final String NA = "n/a: the line has no number";

    private static String expected(String label, String kind) {
        return switch (label + "|" + kind) {
            case "FR3D (JSON)|@" -> LISTENER + " (the key becomes unknown: the pair keeps position 0)";
            case "FR3D (JSON)|number beyond int" -> LISTENER + " (seq_id out of range: the pair is dropped with a log)";
            case "RNAPOLIS|truncated line" -> LISTENER + " (the dot-bracket is shorter than the sequence: warning)";
            case "RNAPOLIS|number beyond int" -> NA;
            case "RNAVIEW|number beyond int" -> LISTENER + " (assigned number out of range: the pair is dropped with a log)";
            case "X3DNA|@" -> LISTENER + " (residue not readable: the pair is dropped with a log)";
            case "X3DNA|number beyond int" -> LISTENER + " (position out of range: the pair is dropped with a log)";
            default -> SYNTAX;
        };
    }

    private static Stream<Arguments> mutations() {
        List<Arguments> all = new ArrayList<>();
        for (String[] spec : SPECS) {
            for (String kind : KINDS) {
                String outcome = expected(spec[0], kind);
                if (outcome != NA) {
                    all.add(Arguments.of(spec[0], ToolType.valueOf(spec[1]), spec[2], spec[3], kind, outcome));
                }
            }
        }
        return all.stream();
    }

    @ParameterizedTest(name = "{0}: {4}")
    @MethodSource("mutations")
    @DisplayName("c. SYNTHETIC, a real file with one change on its first data line: a syntax error throws ParseException with line and column; the rest does as before")
    void mutatedLines(String label, ToolType tool, String path, String lineRegex, String kind, String outcome) throws Exception {
        String mutated = mutate(text(path), lineRegex, kind);
        if (outcome.equals(SYNTAX)) {
            ParseException e = assertThrows(ParseException.class, () -> parse(tool, mutated), label + " " + kind);
            assertFormat(e);
        } else {
            assertDoesNotThrow(() -> parse(tool, mutated), label + " " + kind + ": " + outcome);
        }
    }

    // ------------------------------------------------------------------ //
    //  d) Numbers out of range                                            //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("d. SYNTHETIC, a number beyond int in Barnaba, bpnet, MC-Annotate and FR3D text: ParseException with line and column, never NumberFormatException")
    void numberBeyondInt() throws Exception {
        String mc = text("rna-output/mc-annotate/txt/2K95_A.txt");
        String[][] inputs = {
            { "BARNABA", "# sequence G_99999999999_0-C_2_0\nG_1_0 C_2_0 WCc\n" },
            { "BARNABA", "# sequence G_1_0-C_2_0\nG_1_0 C_99999999999_0 WCc\n" },
            { "BPNET", "     1       1   G ? A       2     2   C ? A    W:WC BP 0.65\n     2   99999999999   C ? A\n" },
            { "BPNET", "     1       1   G ? A  99999999999     2   C ? A    W:WC BP 0.65\n" },
            { "MCANNOTATE", mc.replaceFirst("A93 : G", "A99999999999 : G") },
            { "MCANNOTATE", mc.replaceFirst("A93-A121 : G-C", "A93-A99999999999 : G-C") },
            { "FR3D", "UNKNOWN|1|B|G|99999999999\tcWW\tUNKNOWN|1|B|C|50\t0\n" },
            { "FR3D", "UNKNOWN|99999999999|B|G|5\tcWW\tUNKNOWN|1|B|C|50\t0\n" } };
        for (String[] in : inputs) {
            ParseException e = assertThrows(ParseException.class, () -> parse(ToolType.valueOf(in[0]), in[1]), in[0] + ": " + in[1]);
            assertFormat(e);
            assertTrue(e.getMessage().contains("99999999999"), e.getMessage());
        }
    }

    @Test
    @DisplayName("d. SYNTHETIC, MC-Annotate residue identifier without a number: ParseException with line and column, as for the number out of range")
    void residueWithoutNumber() throws Exception {
        String mc = text("rna-output/mc-annotate/txt/2K95_A.txt").replaceFirst("A93 : G", "ABC : G");
        ParseException e = assertThrows(ParseException.class, () -> parse(ToolType.MCANNOTATE, mc));
        assertFormat(e);
        assertTrue(e.getMessage().startsWith("line 2:"), e.getMessage());
    }

    // ------------------------------------------------------------------ //
    //  e) Format of the message                                           //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("e. The message is 'line L:C description' and the error offset is the column, as in the existing case of FR3D text")
    void messageFormatIsTheSameAsFr3dText() throws Exception {
        // the existing case of FR3D text: a malformed line is reported at its line and column
        ParseException existing = assertThrows(ParseException.class, () -> parse(ToolType.FR3D, "UNKNOWN|1|B|G|six\tcWW\tUNKNOWN|1|B|C|50\t0\n"));
        assertFormat(existing);
        assertEquals("line 1:14", existing.getMessage().substring(0, 9));
        assertEquals(14, existing.getErrorOffset());

        for (String[] spec : SPECS) {
            String mutated = mutate(text(spec[2]), spec[3], "stray line");
            ParseException e = assertThrows(ParseException.class, () -> parse(ToolType.valueOf(spec[1]), mutated), spec[0]);
            assertFormat(e);
        }
    }

    @Test
    @DisplayName("e. SYNTHETIC, a very long offending text is cut in the message, which stays readable")
    void longOffendingTextIsCut() throws Exception {
        String mutated = mutate(text("rna-output/rnaview/2K95_A.pdb.out"), "^\\s*\\d+_\\d+,.*", "stray line");
        ParseException e = assertThrows(ParseException.class, () -> parse(ToolType.RNAVIEW, mutated));
        assertTrue(e.getMessage().length() < 400, "message of " + e.getMessage().length() + " characters");
    }

    // ------------------------------------------------------------------ //
    //  g) No double report on the console                                 //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("specs")
    @DisplayName("g. SYNTHETIC, a stray line: nothing is printed on the standard error, the exception is the only report")
    void nothingOnTheConsole(String label, ToolType tool, String path, String lineRegex) throws Exception {
        String mutated = mutate(text(path), lineRegex, "stray line");
        PrintStream original = System.err;
        ByteArrayOutputStream captured = new ByteArrayOutputStream();
        System.setErr(new PrintStream(captured, true, StandardCharsets.UTF_8));
        try {
            assertThrows(ParseException.class, () -> parse(tool, mutated));
        } finally {
            System.setErr(original);
        }
        assertEquals("", captured.toString(StandardCharsets.UTF_8));
    }

    private static Stream<Arguments> specs() {
        return Arrays.stream(SPECS).map(s -> Arguments.of(s[0], ToolType.valueOf(s[1]), s[2], s[3]));
    }
}
