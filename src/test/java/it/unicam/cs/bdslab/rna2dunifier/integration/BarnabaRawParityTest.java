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

package it.unicam.cs.bdslab.rna2dunifier.integration;

import static org.junit.jupiter.api.Assertions.*;

import ch.qos.logback.classic.Level;
import ch.qos.logback.classic.Logger;
import ch.qos.logback.classic.spi.ILoggingEvent;
import ch.qos.logback.core.read.ListAppender;
import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import it.unicam.cs.bdslab.rna2dunifier.OutputFormat;
import it.unicam.cs.bdslab.rna2dunifier.RnaUnifier;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader;
import it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer;
import java.io.BufferedInputStream;
import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.security.MessageDigest;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;
import org.slf4j.LoggerFactory;

/**
 * The output of Barnaba on a PDB file that was not renumbered: the files {@code extrarnas-raw/*.pairing.out} have no
 * {@code # residue-map} line, so the index of a residue is its author number, and the format reports no insertion code.
 * They are real outputs (Barnaba of {@code extrarnas-core:1.1.0}), copied without changes.
 *
 * <ul>
 *   <li>For 4PLX chain B and 5LZA chain {@code v}, with the same reference, the BPSEQ and the extended BPSEQ obtained from
 *       the raw output are equal, line by line, to the ones obtained from the compacted output with the residue map
 *       ({@code extrarnas-compact}) and to the ones of Extrarnas. The expected values are those files.</li>
 *   <li>For 1FJG chain {@code A}, which has residues with an insertion code, the raw output has 920 pairs and the library
 *       keeps 903: the 17 that it discards have a residue whose number exists in the reference also with an insertion
 *       code, which the format does not tell. The expected values are computed here from the text of the raw file and of the
 *       reference ({@code _pdbx_poly_seq_scheme}, read by a small reader of this class: no BioJava, no parser of the project):
 *       the author number of every residue, its insertion code and its position.</li>
 * </ul>
 *
 * <p>The last tests are about the letters: an output on a renumbered PDB file that lost its {@code # residue-map} lines is
 * read with the index in place of the author number, and only the letters can tell it.
 *
 * <p>The fixtures are read normalising CRLF to LF, because the working copy on Windows can convert them.
 */
@DisplayName("Barnaba, output on PDB files that were not renumbered")
class BarnabaRawParityTest {

    private static final String RAW = "rna-output/barnaba/extrarnas-raw/";
    private static final String COMPACT = "rna-output/barnaba/extrarnas-compact/";
    private static final String EXTRARNAS = "extrarnas-reference/";

    private static final String RAW_1FJG = RAW + "1FJG_A_1.pdb.ANNOTATE.pairing.out";
    private static final String RAW_4PLX_B = RAW + "4plx_B.pdb.ANNOTATE.pairing.out";
    private static final String RAW_5LZA_V = RAW + "5LZA_v.pdb.ANNOTATE.pairing.out";

    private static final String REF_1FJG = "mmcif/1FJG_chain_A_C1prime.cif";
    private static final String REF_4PLX = "mmcif/4PLX.cif";
    private static final String REF_5LZA_V = "mmcif/5LZA_chain_v_C1prime.cif";

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static File file(String path) {
        URL url = BarnabaRawParityTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static String text(String path) throws IOException {
        try (InputStream is = BarnabaRawParityTest.class.getClassLoader().getResourceAsStream(path)) {
            assertNotNull(is, "Resource not found: " + path);
            return new String(is.readAllBytes(), StandardCharsets.UTF_8).replace("\r\n", "\n");
        }
    }

    private static List<String> lines(String text) {
        assertTrue(text.endsWith("\n"), "the text ends with a line end");
        return Arrays.asList(text.substring(0, text.length() - 1).split("\n", -1));
    }

    private static String library(String toolOutput, String reference, String chain, OutputFormat format) throws Exception {
        return new RnaUnifier().processLocal(file(toolOutput), ToolType.BARNABA, format, file(reference), chain);
    }

    private static String sha256(String text) throws Exception {
        byte[] digest = MessageDigest.getInstance("SHA-256").digest(text.getBytes(StandardCharsets.UTF_8));
        StringBuilder sb = new StringBuilder();
        for (byte b : digest) sb.append(String.format("%02x", b));
        return sb.toString();
    }

    /** The lines of a Barnaba pairing file that are not comments: {@code RES1 RES2 ANNOTATION}. */
    private static List<String[]> pairLines(String path) throws IOException {
        List<String[]> list = new ArrayList<>();
        for (String line : text(path).split("\n")) {
            if (line.isBlank() || line.startsWith("#")) continue;
            String[] fields = line.trim().split("\\s+");
            assertEquals(3, fields.length, line);
            list.add(fields);
        }
        return list;
    }

    private static final Pattern RESIDUE = Pattern.compile("^(.+)_(-?\\d+)_(\\d+)$");

    /** The author number of a residue written {@code name_number_chainIndex}. */
    private static int numberOf(String residue) {
        Matcher m = RESIDUE.matcher(residue);
        assertTrue(m.matches(), residue);
        return Integer.parseInt(m.group(2));
    }

    // ------------------------------------------------------------------ //
    //  The oracle: _pdbx_poly_seq_scheme                                  //
    // ------------------------------------------------------------------ //

    /** A position of the reference; {@code author} is {@code null} for a residue without coordinates. */
    private record OracleRow(int seqId, Integer author, String code) {}

    private static List<OracleRow> oracle(String reference) throws IOException {
        List<String> lines = Arrays.asList(text(reference).split("\n"));
        int header = -1;
        for (int i = 0; i < lines.size(); i++) {
            if (lines.get(i).startsWith("_pdbx_poly_seq_scheme.asym_id")) {
                header = i;
                break;
            }
        }
        assertTrue(header >= 0, "_pdbx_poly_seq_scheme in " + reference);
        List<String> columns = new ArrayList<>();
        int i = header;
        while (lines.get(i).startsWith("_pdbx_poly_seq_scheme.")) {
            columns.add(lines.get(i).trim().substring("_pdbx_poly_seq_scheme.".length()));
            i++;
        }
        int seq = columns.indexOf("seq_id");
        int auth = columns.indexOf("auth_seq_num");
        int ins = columns.indexOf("pdb_ins_code");
        List<OracleRow> rows = new ArrayList<>();
        for (; !lines.get(i).startsWith("#"); i++) {
            String[] t = lines.get(i).trim().split("\\s+");
            assertEquals(columns.size(), t.length, lines.get(i));
            rows.add(
                new OracleRow(
                    Integer.parseInt(t[seq]),
                    t[auth].equals("?") ? null : Integer.valueOf(t[auth]),
                    t[ins].equals(".") || t[ins].equals("?") ? null : t[ins]
                )
            );
        }
        return rows;
    }

    /** What the library must do with a raw pair: the positions (1-based) if it is kept, {@code null} if it is discarded. */
    private static int[] expectedPositions(List<OracleRow> oracle, String[] pair) {
        int[] positions = new int[2];
        for (int side = 0; side < 2; side++) {
            int number = numberOf(pair[side]);
            Integer withoutCode = null;
            boolean alsoWithCode = false;
            for (OracleRow r : oracle) {
                if (r.author() == null || r.author() != number) continue;
                if (r.code() == null) withoutCode = r.seqId();
                else alsoWithCode = true;
            }
            // a tool that does not report the codes: a residue is found only by its number without code, and only if
            // no residue with the same number has a code
            if (withoutCode == null || alsoWithCode) return null;
            positions[side] = withoutCode;
        }
        return positions;
    }

    private static boolean numberHasACode(List<OracleRow> oracle, int number) {
        return oracle.stream().anyMatch(r -> r.author() != null && r.author() == number && r.code() != null);
    }

    // ------------------------------------------------------------------ //
    //  Raw = compacted, for 4PLX B and 5LZA v                             //
    // ------------------------------------------------------------------ //

    private static Stream<Arguments> chains() {
        return Stream.of(
            Arguments.of("4PLX B", RAW_4PLX_B, COMPACT + "4PLX_B_1.compact.pdb.ANNOTATE.pairing.out", REF_4PLX, "B", EXTRARNAS + "4PLX_B_1_BARNABA"),
            Arguments.of(
                "5LZA v",
                RAW_5LZA_V,
                COMPACT + "5LZA_v_1-lower.compact.pdb.ANNOTATE.pairing.out",
                REF_5LZA_V,
                "v",
                EXTRARNAS + "5LZA_v_1-lower_BARNABA"
            )
        );
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("chains")
    @DisplayName("BPSEQ e BPSEQ esteso dall'uscita grezza = quelli dall'uscita compattata con la mappa = quelli di Extrarnas, riga per riga")
    void rawEqualsCompacted(String name, String raw, String compact, String reference, String chain, String extrarnas) throws Exception {
        for (OutputFormat format : List.of(OutputFormat.BPSEQ, OutputFormat.BPSEQE)) {
            String fromRaw = library(raw, reference, chain, format);
            String fromCompact = library(compact, reference, chain, format);
            List<String> rawLines = lines(fromRaw);
            List<String> compactLines = lines(fromCompact);
            assertEquals(compactLines.size(), rawLines.size(), name + " " + format + ": rows");
            for (int k = 0; k < compactLines.size(); k++) {
                assertEquals(compactLines.get(k), rawLines.get(k), name + " " + format + ": row " + (k + 1));
            }
            assertEquals(fromCompact, fromRaw);
            // and the text of Extrarnas, which the library never reads
            String extension = format == OutputFormat.BPSEQ ? ".bpseq.txt" : ".bpseqe.txt";
            assertEquals(text(extrarnas + extension), fromRaw, name + " " + format + ": Extrarnas");
        }
        // the pairs: all read, all kept (no residue with a code in these chains is in a pair)
        ExtendedRNASecondaryStructure parsed;
        try (InputStream is = new BufferedInputStream(java.nio.file.Files.newInputStream(file(raw).toPath()))) {
            parsed = ParserFactory.getParser(ToolType.BARNABA).parse(is);
        }
        JsonNode json = new ObjectMapper().readTree(library(raw, reference, chain, OutputFormat.JSON));
        assertEquals(parsed.getPairs().size(), json.get("basePairs").size() + json.get("stackings").size(), name);
        assertEquals(pairLines(raw).size(), parsed.getPairs().size(), name);
    }

    // ------------------------------------------------------------------ //
    //  1FJG A: 920 read, 903 kept, 17 discarded                           //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("1FJG A grezzo: 920 coppie lette, 903 tenute, 17 scartate perche' hanno un residuo con codice d'inserzione; posizioni uguali all'oracolo")
    void fjgRawKeepsTheUnambiguousPairs() throws Exception {
        List<OracleRow> oracle = oracle(REF_1FJG);
        List<String[]> pairs = pairLines(RAW_1FJG);

        // the expected values, from the text of the raw file and of the reference
        List<int[]> expectedKept = new ArrayList<>();
        List<String[]> expectedDiscarded = new ArrayList<>();
        for (String[] pair : pairs) {
            int[] positions = expectedPositions(oracle, pair);
            if (positions == null) expectedDiscarded.add(pair);
            else expectedKept.add(positions);
        }
        assertEquals(920, pairs.size());
        assertEquals(903, expectedKept.size());
        assertEquals(17, expectedDiscarded.size());
        // every discarded pair has a residue whose number exists in the reference with an insertion code
        for (String[] pair : expectedDiscarded) {
            assertTrue(
                numberHasACode(oracle, numberOf(pair[0])) || numberHasACode(oracle, numberOf(pair[1])),
                String.join(" ", pair)
            );
        }
        // and no kept pair has one
        for (String[] pair : pairs) {
            if (expectedPositions(oracle, pair) != null) {
                assertFalse(numberHasACode(oracle, numberOf(pair[0])) || numberHasACode(oracle, numberOf(pair[1])), String.join(" ", pair));
            }
        }

        // what the parser reads
        ExtendedRNASecondaryStructure parsed;
        try (InputStream is = new BufferedInputStream(java.nio.file.Files.newInputStream(file(RAW_1FJG).toPath()))) {
            parsed = ParserFactory.getParser(ToolType.BARNABA).parse(is);
        }
        assertEquals(920, parsed.getPairs().size());
        assertFalse(parsed.reportsInsertionCodes(), "a Barnaba file without a residue map does not report the codes");

        // what the library gives, with the warnings of the realignment
        Logger logger = (Logger) LoggerFactory.getLogger(ReferenceReindexer.class);
        ListAppender<ILoggingEvent> appender = new ListAppender<>();
        appender.start();
        logger.addAppender(appender);
        String jsonText;
        String bpseq;
        try {
            jsonText = library(RAW_1FJG, REF_1FJG, "A", OutputFormat.JSON);
            bpseq = library(RAW_1FJG, REF_1FJG, "A", OutputFormat.BPSEQ);
        } finally {
            logger.detachAppender(appender);
        }
        List<String> discardedWarnings = appender.list
            .stream()
            .filter(e -> e.getLevel() == Level.WARN)
            .map(ILoggingEvent::getFormattedMessage)
            .filter(m -> m.contains("discarded:"))
            .toList();
        // two calls above: every warning is written twice
        assertEquals(34, discardedWarnings.size());
        Set<String> discardedByTheLibrary = new HashSet<>();
        Pattern warning = Pattern.compile("^BARNABA: pair \\((\\d+), (\\d+)\\) discarded: number (\\d+) is ambiguous in the reference and the tool does not report the insertion code$");
        for (String m : discardedWarnings) {
            Matcher matcher = warning.matcher(m);
            assertTrue(matcher.matches(), m);
            discardedByTheLibrary.add(matcher.group(1) + "," + matcher.group(2));
            assertTrue(numberHasACode(oracle, Integer.parseInt(matcher.group(3))), m);
        }
        Set<String> expectedDiscardedNumbers = new HashSet<>();
        for (String[] pair : expectedDiscarded) expectedDiscardedNumbers.add(numberOf(pair[0]) + "," + numberOf(pair[1]));
        assertEquals(expectedDiscardedNumbers, discardedByTheLibrary);

        // the 903 pairs that are kept, in the order of the file, at the positions of the oracle
        JsonNode json = new ObjectMapper().readTree(jsonText);
        JsonNode basePairs = json.get("basePairs");
        assertEquals(0, json.get("stackings").size());
        assertEquals(903, basePairs.size());
        for (int i = 0; i < expectedKept.size(); i++) {
            assertEquals(expectedKept.get(i)[0], basePairs.get(i).get("firstResidue").asInt(), "first residue of the pair " + (i + 1));
            assertEquals(expectedKept.get(i)[1], basePairs.get(i).get("secondResidue").asInt(), "second residue of the pair " + (i + 1));
        }

        // how many are cWW, and how many are in the canonical BPSEQ (one partner for each position)
        int cww = 0;
        for (JsonNode bp : basePairs) if (bp.get("normalizedFamily").asText().equals("cWW")) cww++;
        long cwwInTheFile = pairs
            .stream()
            .filter(p -> expectedPositions(oracle, p) != null)
            .filter(p -> p[2].equals("WCc") || p[2].equals("GUc") || p[2].equals("WWc"))
            .count();
        assertEquals(468, cww);
        assertEquals(468, cwwInTheFile);
        long pairedRows = lines(bpseq).stream().filter(l -> !l.endsWith(" 0")).count();
        assertEquals(1522, lines(bpseq).size());
        assertEquals(2 * 462, pairedRows, "462 pairs of the 468 cWW are in the canonical BPSEQ, the other 6 share a position");
    }

    // ------------------------------------------------------------------ //
    //  The three raw files                                                //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("sanita': i tre file grezzi sono Barnaba per detectTool, senza righe # residue-map, copiati senza modifiche (SHA-256)")
    void rawFilesAreBarnabaWithoutAResidueMap() throws Exception {
        String[][] expected = {
            { RAW_1FJG, "832ef21f63870c1112aa9c4935c074be4c23e04bdfaad3dc06ce1256c6aa02ae", "925", "920" },
            { RAW_4PLX_B, "d04eb23f0a7701b15d1bc607ffe733e13f2f182ea75fe40912884e87192bc2d1", "45", "38" },
            { RAW_5LZA_V, "8a3b05d719bf6b74382a9c7723f85cc56642886252ac633d7c9ad3303b2f2d92", "46", "37" },
        };
        for (String[] e : expected) {
            String text = text(e[0]);
            try (InputStream is = new BufferedInputStream(java.nio.file.Files.newInputStream(file(e[0]).toPath()))) {
                assertEquals(ToolType.BARNABA, ParserFactory.detectTool(is), e[0]);
            }
            assertFalse(text.contains("residue-map"), e[0]);
            assertTrue(text.contains("# sequence "), e[0]);
            assertEquals(e[1], sha256(text), "SHA-256 of " + e[0]);
            assertEquals(Integer.parseInt(e[2]), text.split("\n", -1).length - 1, "lines of " + e[0]);
            assertEquals(Integer.parseInt(e[3]), pairLines(e[0]).size(), "pairs of " + e[0]);
        }
    }

    // ------------------------------------------------------------------ //
    //  The letters of the tool against the ones of the reference          //
    // ------------------------------------------------------------------ //
    //
    // The expected numbers (pairs kept, residues compared, residues with a different letter and their positions) were
    // counted with a script on the text of the Barnaba files and of _pdbx_poly_seq_scheme and _entity_poly of the
    // references.

    private static final String COMPACT_4PLX_A = COMPACT + "4PLX_A_1.compact.pdb.ANNOTATE.pairing.out";
    private static final String COMPACT_4PLX_B = COMPACT + "4PLX_B_1.compact.pdb.ANNOTATE.pairing.out";
    private static final String COMPACT_4PLX_C = COMPACT + "4PLX_C_1.compact.pdb.ANNOTATE.pairing.out";
    private static final String COMPACT_5LZA_V = COMPACT + "5LZA_v_1-lower.compact.pdb.ANNOTATE.pairing.out";

    /** SYNTHETIC: the text of a real compacted output without its {@code # residue-map} lines. */
    private static String withoutMap(String path) throws IOException {
        String text = text(path);
        String cut = text.replaceAll("(?m)^# residue-map.*\\n", "");
        assertNotEquals(text, cut, "the file has a residue map: " + path);
        assertFalse(cut.contains("residue-map"));
        return cut;
    }

    private record Aligned(int pairs, List<String> warnings) {
        List<String> letterWarnings() {
            return warnings.stream().filter(w -> w.contains("letter")).toList();
        }

        long discarded() {
            return warnings.stream().filter(w -> w.contains("discarded:")).count();
        }
    }

    /** Aligns the text of a Barnaba output and collects the warnings of the realignment. */
    private static Aligned align(String barnaba, String reference, String chain) throws Exception {
        ChainReference ref = ChainReferenceReader.read(file(reference), chain);
        ExtendedRNASecondaryStructure parsed = ParserFactory
            .getParser(ToolType.BARNABA)
            .parse(new ByteArrayInputStream(barnaba.getBytes(StandardCharsets.UTF_8)));
        Logger logger = (Logger) LoggerFactory.getLogger(ReferenceReindexer.class);
        ListAppender<ILoggingEvent> appender = new ListAppender<>();
        appender.start();
        logger.addAppender(appender);
        try {
            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(parsed, ToolType.BARNABA, ref);
            return new Aligned(
                out.getPairs().size(),
                appender.list.stream().filter(e -> e.getLevel() == Level.WARN).map(ILoggingEvent::getFormattedMessage).toList()
            );
        } finally {
            logger.detachAppender(appender);
        }
    }

    @Test
    @DisplayName("SINTETICO, 5LZA v compattato senza la residue map: 31 lettere discordi su 61, IllegalArgumentException")
    void renumberedOutputWithoutMapIsRejected() throws Exception {
        String barnaba = withoutMap(COMPACT_5LZA_V);
        IllegalArgumentException e = assertThrows(IllegalArgumentException.class, () -> align(barnaba, REF_5LZA_V, "v"));
        assertTrue(e.getMessage().startsWith("BARNABA on chain v: 31 of the 61 compared residues"), e.getMessage());
        assertTrue(e.getMessage().contains("residue map"), e.getMessage());
    }

    @Test
    @DisplayName("SINTETICO, 4PLX compattato senza la residue map: B 38 tenute e un WARN con 4 su 60, C 35 tenute e un WARN con 2 su 58, A nessun WARN")
    void renumberedOutputWithFewDifferentLettersIsReported() throws Exception {
        Aligned b = align(withoutMap(COMPACT_4PLX_B), REF_4PLX, "B");
        assertEquals(38, b.pairs());
        assertEquals(1, b.warnings().size(), b.warnings().toString());
        assertTrue(b.warnings().get(0).startsWith("BARNABA on chain B: 4 of the 60 compared residues"), b.warnings().get(0));
        assertTrue(
            b.warnings().get(0)
                .endsWith("Positions: 68 (tool G, reference A), 69 (tool C, reference A), 71 (tool A, reference G), 72 (tool A, reference C)"),
            b.warnings().get(0)
        );

        Aligned c = align(withoutMap(COMPACT_4PLX_C), REF_4PLX, "C");
        assertEquals(35, c.pairs());
        assertEquals(2, c.discarded());
        assertEquals(3, c.warnings().size(), c.warnings().toString());
        assertEquals(1, c.letterWarnings().size(), c.warnings().toString());
        String warning = c.letterWarnings().get(0);
        assertTrue(warning.startsWith("BARNABA on chain C: 2 of the 58 compared residues"), warning);
        assertTrue(warning.endsWith("Positions: 66 (tool G, reference A), 67 (tool C, reference A)"), warning);

        // in chain A the index is the author number: nothing to report
        Aligned a = align(withoutMap(COMPACT_4PLX_A), REF_4PLX, "A");
        assertEquals(37, a.pairs());
        assertEquals(List.of(), a.warnings());
    }

    private static Stream<Arguments> outputsWithTheRightNumbers() {
        return Stream.of(
            Arguments.of(COMPACT_4PLX_A, REF_4PLX, "A", 37, 0),
            Arguments.of(COMPACT_4PLX_B, REF_4PLX, "B", 38, 0),
            Arguments.of(COMPACT_4PLX_C, REF_4PLX, "C", 37, 0),
            Arguments.of(COMPACT_5LZA_V, REF_5LZA_V, "v", 37, 0),
            Arguments.of(RAW_4PLX_B, REF_4PLX, "B", 38, 0),
            Arguments.of(RAW_5LZA_V, REF_5LZA_V, "v", 37, 0),
            Arguments.of(RAW_1FJG, REF_1FJG, "A", 903, 17)
        );
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("outputsWithTheRightNumbers")
    @DisplayName("i quattro file compattati con la residue map e i tre grezzi: nessun WARN sulle lettere")
    void rightNumbersGiveNoLetterWarning(String path, String reference, String chain, int pairs, int discarded) throws Exception {
        Aligned aligned = align(text(path), reference, chain);
        assertEquals(pairs, aligned.pairs());
        assertEquals(List.of(), aligned.letterWarnings());
        assertEquals(discarded, aligned.discarded());
    }
}
