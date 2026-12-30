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
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.StringReader;
import java.net.Proxy;
import java.net.ProxySelector;
import java.net.SocketAddress;
import java.net.URI;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.ParseException;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Set;
import java.util.TreeMap;
import java.util.concurrent.ConcurrentHashMap;
import java.util.concurrent.CopyOnWriteArrayList;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import java.util.stream.Stream;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;
import org.slf4j.LoggerFactory;
import org.w3c.dom.Document;
import org.w3c.dom.Element;
import org.w3c.dom.NodeList;
import org.xml.sax.InputSource;

/**
 * The whole path of {@link RnaUnifier#processLocal(File, ToolType, OutputFormat, File, String)} on real data with
 * insertion codes and residues without coordinates, in the four output formats (BPSEQ, extended BPSEQ, JSON, RNAML):
 * nine combinations of a tool output and a mmCIF reference of its chain.
 *
 * <ul>
 *   <li>5LZA, author chain {@code v} (77 positions, one insertion code: 17A at position 18): FR3D (text),
 *       MC-Annotate, bpnet and Barnaba;</li>
 *   <li>1FJG, author chain {@code A} (1,522 positions, 15 without coordinates, 19 residues with an insertion code):
 *       FR3D (text), MC-Annotate, RNAview and x3dna (DSSR);</li>
 *   <li>4V9D, author chain {@code AV} (76 positions, no code; RNAview writes the chain as {@code V}): RNAview.</li>
 * </ul>
 *
 * <p>The expected values do not come from the code under test. The oracle is a small text reader of the category
 * {@code _pdbx_poly_seq_scheme} and of {@code _entity_poly.pdbx_seq_one_letter_code_can} of the reference file (no
 * BioJava, no {@code ChainReferenceReader}): for every position {@code seq_id} it gives the author number, the
 * insertion code and the residue name. Against it the tests check, for every pair of the output, that the two residues
 * have the author number and the insertion code that the table of the reference gives at the position they were put
 * at, and that they are the same as what the tool wrote for that residue (the parser output, before the
 * realignment). For the tools that identify a residue by its position among the residues with coordinates (RNAview,
 * bpnet) the expected positions are also computed from the raw file of the tool and from the oracle, and compared with
 * the output. The number of pairs of every combination is also counted from the raw file of the tool.
 *
 * <p>RNAML has no element for the author number or for the insertion code (they are JSON only, see the exporter), so in
 * RNAML the tests check what exists there: the table 1..N, the sequence and the positions of every pair and stacking,
 * which are the ones of the JSON, already checked with the oracle.
 *
 * <p>The files read are already in the repository; no network is used (a {@link ProxySelector} records any attempt).
 */
@DisplayName("Integrazione con codici di inserzione e residui senza coordinate: 5LZA v, 1FJG A, 4V9D AV")
class InsertionCodeIntegrationTest {

    private static final String REF_5LZA_V = "mmcif/5LZA_chain_v_C1prime.cif";
    private static final String REF_1FJG_A = "mmcif/1FJG_chain_A_C1prime.cif";
    private static final String REF_4V9D_AV = "mmcif/4V9D_chain_AV_C1prime.cif";

    private static final String FR3D_5LZA = "rna-output/fr3d/5LZA_v_1-lower_basepair.txt";

    private static final List<String> CODES_1FJG_FR3D = List.of(
        "190A@186", "190B@187", "190G@192", "190H@193", "190J@195", "190K@196", "190L@197"
    );
    private static final List<String> CODES_1FJG_MC = List.of(
        "129A@124", "190A@186", "190B@187", "190C@188", "190D@189", "190F@191", "190G@192", "190H@193", "190I@194",
        "190J@195", "190K@196", "190L@197", "1003A@982", "1030A@1010", "1030B@1011", "1030C@1012", "1361A@1344"
    );
    private static final List<String> CODES_1FJG_RNAVIEW = List.of(
        "129A@124", "190A@186", "190B@187", "190C@188", "190D@189", "190E@190", "190F@191", "190G@192", "190H@193",
        "190I@194", "190J@195", "190K@196", "190L@197", "1003A@982", "1030A@1010", "1030C@1012", "1361A@1344"
    );
    private static final List<String> CODES_1FJG_DSSR = List.of(
        "129A@124", "190A@186", "190B@187", "190C@188", "190G@192", "190H@193", "190I@194", "190J@195", "190K@196",
        "190L@197", "1003A@982", "1030A@1010", "1030C@1012"
    );

    /**
     * A combination: the tool output, the reference and the chain, and the values measured on the output of the
     * library and checked with the oracle and with the raw file of the tool (see the class comment): the number of
     * positions and of positions without coordinates of the reference, the pairs that the output has (base pairs and
     * stackings), how many of them touch a residue with an insertion code and which residues with a code they touch.
     */
    private record Combination(
        String id,
        ToolType tool,
        String toolOutput,
        String reference,
        String chain,
        int positions,
        int unmodelled,
        int basePairs,
        int stackings,
        int codedPairs,
        List<String> codedResidues
    ) {
        int pairs() {
            return basePairs + stackings;
        }

        @Override
        public String toString() {
            return id;
        }
    }

    private static final List<Combination> COMBINATIONS = List.of(
        new Combination("5LZA v FR3D", ToolType.FR3D, FR3D_5LZA, REF_5LZA_V, "v", 77, 0, 26, 0, 0, List.of()),
        new Combination("5LZA v MCANNOTATE", ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/5LZA_v_1-lower.txt", REF_5LZA_V, "v", 77, 0, 31, 54, 0, List.of()),
        new Combination("5LZA v BPNET", ToolType.BPNET, "rna-output/bpnet/5LZA_v_1-lower.5LZA_v_1-lower.out", REF_5LZA_V, "v", 77, 0, 26, 0, 0, List.of()),
        new Combination(
            "5LZA v BARNABA",
            ToolType.BARNABA,
            "rna-output/barnaba/extrarnas-compact/5LZA_v_1-lower.compact.pdb.ANNOTATE.pairing.out",
            REF_5LZA_V,
            "v",
            77,
            0,
            37,
            0,
            0,
            List.of()
        ),
        new Combination("1FJG A FR3D", ToolType.FR3D, "rna-output/fr3d/1FJG_A_1_basepair.txt", REF_1FJG_A, "A", 1522, 15, 649, 0, 5, CODES_1FJG_FR3D),
        new Combination(
            "1FJG A MCANNOTATE",
            ToolType.MCANNOTATE,
            "rna-output/mc-annotate/txt/1FJG_A_1_MC_ANNOTATE.txt",
            REF_1FJG_A,
            "A",
            1522,
            15,
            975,
            1166,
            28,
            CODES_1FJG_MC
        ),
        new Combination("1FJG A RNAVIEW", ToolType.RNAVIEW, "rna-output/rnaview/1FJG_A_1.pdb.out", REF_1FJG_A, "A", 1522, 15, 994, 86, 16, CODES_1FJG_RNAVIEW),
        new Combination("1FJG A X3DNA", ToolType.X3DNA, "rna-output/x3dna-dssr/1FJG_A_1_dssr.json", REF_1FJG_A, "A", 1522, 15, 779, 0, 10, CODES_1FJG_DSSR),
        new Combination("4V9D AV RNAVIEW", ToolType.RNAVIEW, "rna-output/rnaview/4V9D_AV_1.pdb.out", REF_4V9D_AV, "AV", 76, 0, 34, 10, 0, List.of())
    );

    private static Stream<Arguments> combinations() {
        return COMBINATIONS.stream().map(Arguments::of);
    }

    // ------------------------------------------------------------------ //
    //  No network                                                         //
    // ------------------------------------------------------------------ //

    private static final List<String> NETWORK_ATTEMPTS = new CopyOnWriteArrayList<>();
    private static ProxySelector originalSelector;

    @BeforeAll
    static void recordNetworkAttempts() {
        originalSelector = ProxySelector.getDefault();
        ProxySelector.setDefault(
            new ProxySelector() {
                @Override
                public List<Proxy> select(URI uri) {
                    NETWORK_ATTEMPTS.add(String.valueOf(uri));
                    throw new IllegalStateException("Network access attempted by a test: " + uri);
                }

                @Override
                public void connectFailed(URI uri, SocketAddress sa, IOException ioe) {}
            }
        );
    }

    @AfterAll
    static void restoreSelector() {
        ProxySelector.setDefault(originalSelector);
    }

    @AfterEach
    void noNetworkWasUsed() {
        assertTrue(NETWORK_ATTEMPTS.isEmpty(), "Network access attempted: " + NETWORK_ATTEMPTS);
    }

    // ------------------------------------------------------------------ //
    //  Files                                                              //
    // ------------------------------------------------------------------ //

    private static File file(String path) {
        URL url = InsertionCodeIntegrationTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    /** The lines of a resource, with CRLF read as LF (the working copy on Windows can convert the line ends). */
    private static List<String> lines(String path) throws IOException {
        try (InputStream is = InsertionCodeIntegrationTest.class.getClassLoader().getResourceAsStream(path)) {
            assertNotNull(is, "Resource not found: " + path);
            return List.of(new String(is.readAllBytes(), StandardCharsets.UTF_8).replace("\r\n", "\n").split("\n", -1));
        }
    }

    // ------------------------------------------------------------------ //
    //  The oracle: _pdbx_poly_seq_scheme and the canonical sequence       //
    // ------------------------------------------------------------------ //

    /** A position of the reference: {@code author} and {@code code} are {@code null} for a residue without coordinates. */
    private record OracleRow(int seqId, String monId, Integer author, String code) {
        /** The number and the code of the author, like {@code 190A}, or {@code null} without coordinates. */
        String authorKey() {
            return author == null ? null : author + (code == null ? "" : code);
        }

        /** The same with the position, like {@code 190A@186}; only for the residues that have a code. */
        String codedKey() {
            return authorKey() + "@" + seqId;
        }
    }

    private static final class Oracle {

        final List<OracleRow> rows = new ArrayList<>();
        final String can;

        Oracle(String reference) throws IOException {
            List<String> text = lines(reference);
            int header = indexOfPrefix(text, "_pdbx_poly_seq_scheme.asym_id");
            List<String> columns = new ArrayList<>();
            int i = header;
            while (text.get(i).startsWith("_pdbx_poly_seq_scheme.")) {
                columns.add(text.get(i).trim().substring("_pdbx_poly_seq_scheme.".length()));
                i++;
            }
            int end = i;
            while (!text.get(end).startsWith("#")) end++;
            List<String> tokens = tokens(text, i, end);
            assertEquals(0, tokens.size() % columns.size(), "the rows of _pdbx_poly_seq_scheme have all the columns");
            int seq = columns.indexOf("seq_id");
            int mon = columns.indexOf("mon_id");
            int auth = columns.indexOf("auth_seq_num");
            int ins = columns.indexOf("pdb_ins_code");
            for (int k = 0; k < tokens.size(); k += columns.size()) {
                String author = tokens.get(k + auth);
                String code = tokens.get(k + ins);
                rows.add(
                    new OracleRow(
                        Integer.parseInt(tokens.get(k + seq)),
                        tokens.get(k + mon),
                        author.equals("?") ? null : Integer.valueOf(author),
                        code.equals(".") || code.equals("?") ? null : code
                    )
                );
            }
            for (int k = 0; k < rows.size(); k++) {
                assertEquals(k + 1, rows.get(k).seqId(), "seq_id is 1..N in order");
            }

            // the canonical sequence of the only entity of the file: the value of a column of a one-row loop
            int canHeader = indexOfPrefix(text, "_entity_poly.pdbx_seq_one_letter_code_can");
            int first = canHeader;
            while (text.get(first - 1).startsWith("_entity_poly.")) first--;
            List<String> entityColumns = new ArrayList<>();
            int j = first;
            while (text.get(j).startsWith("_entity_poly.")) {
                entityColumns.add(text.get(j).trim());
                j++;
            }
            int entityEnd = j;
            while (!text.get(entityEnd).startsWith("#")) entityEnd++;
            List<String> entityTokens = tokens(text, j, entityEnd);
            assertEquals(entityColumns.size(), entityTokens.size(), "_entity_poly has one row");
            can = entityTokens.get(entityColumns.indexOf("_entity_poly.pdbx_seq_one_letter_code_can"));
        }

        private static int indexOfPrefix(List<String> text, String prefix) {
            for (int i = 0; i < text.size(); i++) {
                if (text.get(i).startsWith(prefix)) return i;
            }
            throw new AssertionError("no line starts with " + prefix);
        }

        /** The values of the rows, separated by blanks; a text field between lines that start with ';' is one value. */
        private static List<String> tokens(List<String> text, int from, int to) {
            List<String> tokens = new ArrayList<>();
            for (int i = from; i < to; i++) {
                String line = text.get(i);
                if (line.startsWith(";")) {
                    StringBuilder field = new StringBuilder(line.substring(1));
                    i++;
                    while (!text.get(i).startsWith(";")) {
                        field.append(text.get(i));
                        i++;
                    }
                    tokens.add(field.toString());
                } else {
                    for (String token : line.trim().split("\\s+")) {
                        if (!token.isEmpty()) tokens.add(token);
                    }
                }
            }
            return tokens;
        }

        OracleRow at(int position) {
            return rows.get(position - 1);
        }

        /** The positions with coordinates, in order: the index in this list is the compacted index of the tools. */
        List<OracleRow> modelled() {
            return rows.stream().filter(r -> r.author() != null).toList();
        }

        List<String> codedResidues() {
            return rows.stream().filter(r -> r.code() != null).map(OracleRow::codedKey).toList();
        }

        List<Integer> unmodelledPositions() {
            return rows.stream().filter(r -> r.author() == null).map(OracleRow::seqId).toList();
        }
    }

    private static final Map<String, Oracle> ORACLES = new ConcurrentHashMap<>();

    private static Oracle oracle(String reference) {
        return ORACLES.computeIfAbsent(reference, r -> {
            try {
                return new Oracle(r);
            } catch (IOException e) {
                throw new IllegalStateException(e);
            }
        });
    }

    // ------------------------------------------------------------------ //
    //  What the library gives                                             //
    // ------------------------------------------------------------------ //

    /** The four outputs of a combination and the warnings of the realignment logged while they were produced. */
    private record Run(String bpseq, String bpseqe, String json, String rnaml, List<String> realignmentWarnings) {}

    private static final Map<String, Run> RUNS = new ConcurrentHashMap<>();

    private static synchronized Run run(Combination c) {
        return RUNS.computeIfAbsent(c.id(), id -> {
            Logger root = (Logger) LoggerFactory.getLogger(org.slf4j.Logger.ROOT_LOGGER_NAME);
            ListAppender<ILoggingEvent> appender = new ListAppender<>();
            appender.start();
            root.addAppender(appender);
            try {
                RnaUnifier unifier = new RnaUnifier();
                File tool = file(c.toolOutput());
                File reference = file(c.reference());
                String bpseq = unifier.processLocal(tool, c.tool(), OutputFormat.BPSEQ, reference, c.chain());
                String bpseqe = unifier.processLocal(tool, c.tool(), OutputFormat.BPSEQE, reference, c.chain());
                String json = unifier.processLocal(tool, c.tool(), OutputFormat.JSON, reference, c.chain());
                String rnaml = unifier.processLocal(tool, c.tool(), OutputFormat.RNAML, reference, c.chain());
                List<String> warnings = appender.list
                    .stream()
                    .filter(e -> e.getLevel().isGreaterOrEqual(Level.WARN) && e.getLoggerName().endsWith("ReferenceReindexer"))
                    .map(ILoggingEvent::getFormattedMessage)
                    .toList();
                return new Run(bpseq, bpseqe, json, rnaml, warnings);
            } catch (Exception e) {
                throw new AssertionError("processLocal failed for " + c.id() + ": " + e, e);
            } finally {
                root.detachAppender(appender);
            }
        });
    }

    private static final ObjectMapper MAPPER = new ObjectMapper();

    private static JsonNode json(Combination c) throws IOException {
        return MAPPER.readTree(run(c).json());
    }

    /** What the parser reads from the tool output, before the realignment onto the reference. */
    private static ExtendedRNASecondaryStructure parsed(Combination c) throws Exception {
        try (InputStream is = Files.newInputStream(file(c.toolOutput()).toPath())) {
            return ParserFactory.getParser(c.tool()).parse(is);
        }
    }

    /** The positions {@code firstResidue, secondResidue} of every element of {@code basePairs} or {@code stackings}. */
    private static List<int[]> positions(JsonNode interactions) {
        List<int[]> list = new ArrayList<>();
        for (JsonNode n : interactions) {
            list.add(new int[] { n.get("firstResidue").asInt(), n.get("secondResidue").asInt() });
        }
        return list;
    }

    private static String unordered(int a, int b) {
        return Math.min(a, b) + "-" + Math.max(a, b);
    }

    // ------------------------------------------------------------------ //
    //  The raw file of the tool                                           //
    // ------------------------------------------------------------------ //

    /** A pair read from the raw file of RNAview or bpnet: the compacted indexes (1-based) and the author numbers. */
    private record RawIndexPair(int first, int second, int firstAuthor, int secondAuthor) {}

    private static final Pattern RNAVIEW_PAIR = Pattern.compile("^\\s*(\\d+)_(\\d+),\\s+\\S+:\\s+(-?\\d+)\\s+\\S+\\s+(-?\\d+)\\s+\\S+:");

    /** The pairs of an RNAview or bpnet file, as the file states them (the compacted index of the two residues). */
    private static List<RawIndexPair> rawIndexPairs(Combination c) throws IOException {
        List<String> text = lines(c.toolOutput());
        List<RawIndexPair> pairs = new ArrayList<>();
        if (c.tool() == ToolType.RNAVIEW) {
            int begin = text.indexOf("BEGIN_base-pair");
            int end = text.indexOf("END_base-pair");
            assertTrue(begin >= 0 && end > begin, "the base-pair section of the RNAview file");
            for (String line : text.subList(begin + 1, end)) {
                Matcher m = RNAVIEW_PAIR.matcher(line);
                assertTrue(m.find(), "a pair line: " + line);
                pairs.add(new RawIndexPair(Integer.parseInt(m.group(1)), Integer.parseInt(m.group(2)), Integer.parseInt(m.group(3)), Integer.parseInt(m.group(4))));
            }
            return pairs;
        }
        // bpnet: "serial number name ? chain" for the residue, then, when it has a bond, the same five fields of the partner
        // and the bond; every pair is written by both residues
        Map<String, RawIndexPair> distinct = new LinkedHashMap<>();
        for (String line : text) {
            if (line.startsWith("#") || line.isBlank()) continue;
            String[] t = line.trim().split("\\s+");
            if (t.length < 11) continue;
            int a = Integer.parseInt(t[0]);
            int b = Integer.parseInt(t[5]);
            RawIndexPair pair = a < b
                ? new RawIndexPair(a, b, Integer.parseInt(t[1]), Integer.parseInt(t[6]))
                : new RawIndexPair(b, a, Integer.parseInt(t[6]), Integer.parseInt(t[1]));
            distinct.putIfAbsent(pair.first() + "-" + pair.second(), pair);
        }
        return new ArrayList<>(distinct.values());
    }

    /** The number of interactions (base pairs and stackings) that the raw file of the tool states. */
    private static int rawInteractionCount(Combination c) throws IOException {
        List<String> text = lines(c.toolOutput());
        switch (c.tool()) {
            case FR3D -> {
                // the text format writes every pair twice, once from each residue
                long rows = text.stream().filter(l -> !l.isBlank()).count();
                assertEquals(0, rows % 2, "FR3D writes every pair twice");
                return (int) (rows / 2);
            }
            case MCANNOTATE -> {
                int basePairs = 0;
                int stackings = -1;
                boolean inBasePairs = false;
                for (String line : text) {
                    if (line.startsWith("Number of stackings = ")) stackings = Integer.parseInt(line.substring("Number of stackings = ".length()).trim());
                    if (line.startsWith("Base-pairs")) {
                        inBasePairs = true;
                    } else if (inBasePairs && line.contains(" : ")) {
                        basePairs++;
                    }
                }
                assertTrue(stackings >= 0, "the line with the number of stackings");
                return basePairs + stackings;
            }
            case BARNABA -> {
                return (int) text.stream().filter(l -> !l.isBlank() && !l.startsWith("#")).count();
            }
            case X3DNA -> {
                try (InputStream is = Files.newInputStream(file(c.toolOutput()).toPath())) {
                    return MAPPER.readTree(is).get("pairs").size();
                }
            }
            case RNAVIEW, BPNET -> {
                return rawIndexPairs(c).size();
            }
            default -> throw new AssertionError(c.tool());
        }
    }

    // ------------------------------------------------------------------ //
    //  Output checks                                                      //
    // ------------------------------------------------------------------ //

    private static void assertValidJson(JsonNode root) {
        for (String key : new String[] { "schemaVersion", "structure", "residues", "basePairs", "stackings", "baseTriples" }) {
            assertTrue(root.has(key), "Missing top-level key: " + key);
        }
        assertFalse(root.get("residues").isEmpty());
    }

    private static Document rnaml(Combination c) throws Exception {
        DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/nonvalidating/load-external-dtd", false);
        DocumentBuilder builder = factory.newDocumentBuilder();
        builder.setEntityResolver((publicId, systemId) -> new InputSource(new StringReader("")));
        return builder.parse(new ByteArrayInputStream(run(c).rnaml().getBytes(StandardCharsets.UTF_8)));
    }

    /** The positions of the {@code <base-pair>} or {@code <base-stack>} elements of an RNAML document, as "min-max". */
    private static List<String> rnamlPositions(Document d, String element) {
        List<String> list = new ArrayList<>();
        NodeList nodes = d.getElementsByTagName(element);
        for (int i = 0; i < nodes.getLength(); i++) {
            NodeList ps = ((Element) nodes.item(i)).getElementsByTagName("position");
            assertEquals(2, ps.getLength());
            list.add(unordered(Integer.parseInt(ps.item(0).getTextContent()), Integer.parseInt(ps.item(1).getTextContent())));
        }
        return list;
    }

    private static List<String> jsonPositions(JsonNode interactions) {
        return positions(interactions).stream().map(p -> unordered(p[0], p[1])).toList();
    }

    // ------------------------------------------------------------------ //
    //  a) The four outputs                                                //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("combinations")
    @DisplayName("a. Le quattro uscite sono ben formate, senza eccezioni e senza rete")
    void fourOutputsAreWellFormed(Combination c) throws Exception {
        Run run = run(c);

        List<String> bpseq = run.bpseq().lines().toList();
        assertEquals(c.positions(), bpseq.size(), "BPSEQ rows");
        for (int i = 0; i < bpseq.size(); i++) {
            String[] cols = bpseq.get(i).split(" ");
            assertEquals(3, cols.length, bpseq.get(i));
            assertEquals(String.valueOf(i + 1), cols[0]);
            assertEquals(1, cols[1].length(), "one letter at row " + (i + 1));
            int partner = Integer.parseInt(cols[2]);
            assertTrue(partner >= 0 && partner <= c.positions(), bpseq.get(i));
        }

        List<String> bpseqe = run.bpseqe().lines().toList();
        assertEquals(c.positions() + 1, bpseqe.size(), "extended BPSEQ rows, with the header");
        assertTrue(bpseqe.get(0).startsWith("id"), bpseqe.get(0));
        for (int i = 1; i < bpseqe.size(); i++) {
            assertEquals(String.valueOf(i), bpseqe.get(i).trim().split("\\s+")[0], "row " + i);
        }

        assertValidJson(json(c));
        assertEquals("rnaml", rnaml(c).getDocumentElement().getTagName());
    }

    // ------------------------------------------------------------------ //
    //  b) Every pair against the oracle and against the tool              //
    // ------------------------------------------------------------------ //

    /** Whether a residue as the tool wrote it is the one that the oracle has at a position of the reference. */
    private static boolean sameResidue(ResidueId tool, OracleRow row, boolean toolReportsCodes) {
        if (tool == null || tool.getAuthSeqId() == null || row.author() == null) return false;
        if (!tool.getAuthSeqId().equals(row.author())) return false;
        return !toolReportsCodes || Objects.equals(tool.getInsertionCode(), row.code());
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("combinations")
    @DisplayName("b. Ogni coppia del JSON: i due residui hanno numero e codice dell'oracolo alla posizione assegnata e quelli del tool")
    void everyPairHasTheIdentityOfTheOracleAndOfTheTool(Combination c) throws Exception {
        Oracle oracle = oracle(c.reference());
        JsonNode json = json(c);
        ExtendedRNASecondaryStructure parsed = parsed(c);
        boolean codes = parsed.reportsInsertionCodes();

        // the pairs of the tool, in the order of the file, split like the enrichment does: stackings and the others
        List<Pair> toolBasePairs = parsed.getPairs().stream().filter(p -> p.getType() != BondType.STACKING).toList();
        List<Pair> toolStackings = parsed.getPairs().stream().filter(p -> p.getType() == BondType.STACKING).toList();
        assertEquals(c.basePairs(), toolBasePairs.size(), "base pairs of the tool");
        assertEquals(c.stackings(), toolStackings.size(), "stackings of the tool");

        int checked = 0;
        for (boolean stacking : new boolean[] { false, true }) {
            List<int[]> out = positions(json.get(stacking ? "stackings" : "basePairs"));
            List<Pair> in = stacking ? toolStackings : toolBasePairs;
            // none discarded: the i-th pair of the output is the i-th pair of the tool
            assertEquals(in.size(), out.size(), (stacking ? "stackings" : "base pairs") + " in the output and in the tool output");
            for (int i = 0; i < out.size(); i++) {
                OracleRow r1 = oracle.at(out.get(i)[0]);
                OracleRow r2 = oracle.at(out.get(i)[1]);
                String where = c.id() + " " + (stacking ? "stacking " : "pair ") + (i + 1) + " at positions " + out.get(i)[0] + "-" + out.get(i)[1];
                assertNotNull(r1.author(), where + ": the first residue has no coordinates in the reference");
                assertNotNull(r2.author(), where + ": the second residue has no coordinates in the reference");
                Pair p = in.get(i);
                assertTrue(
                    sameResidue(p.getResidue1(), r1, codes),
                    where + ": the tool wrote " + describe(p.getResidue1()) + ", the reference has " + r1.authorKey() + " there"
                );
                assertTrue(
                    sameResidue(p.getResidue2(), r2, codes),
                    where + ": the tool wrote " + describe(p.getResidue2()) + ", the reference has " + r2.authorKey() + " there"
                );
                if (!stacking) {
                    assertEquals(p.getType().getInfo(), json.get("basePairs").get(i).get("normalizedFamily").asText(), where);
                }
                checked++;
            }
        }
        assertEquals(c.pairs(), checked, "pairs checked");

        if (c.tool() == ToolType.RNAVIEW || c.tool() == ToolType.BPNET) {
            // The positions that the file itself gives, found in the reference without the library: the compacted index
            // of a residue is its order among the residues with coordinates, and the number that the tool printed must
            // be the author number of that residue.
            List<OracleRow> modelled = oracle.modelled();
            Map<String, Integer> expected = new TreeMap<>();
            for (RawIndexPair raw : rawIndexPairs(c)) {
                OracleRow a = modelled.get(raw.first() - 1);
                OracleRow b = modelled.get(raw.second() - 1);
                assertEquals(raw.firstAuthor(), a.author(), c.id() + ": the number printed for index " + raw.first());
                assertEquals(raw.secondAuthor(), b.author(), c.id() + ": the number printed for index " + raw.second());
                expected.merge(unordered(a.seqId(), b.seqId()), 1, Integer::sum);
            }
            Map<String, Integer> actual = new TreeMap<>();
            for (String p : jsonPositions(json.get("basePairs"))) actual.merge(p, 1, Integer::sum);
            for (String p : jsonPositions(json.get("stackings"))) actual.merge(p, 1, Integer::sum);
            assertEquals(expected, actual, c.id() + ": positions of the pairs, from the raw file and the reference");
        }
    }

    private static String describe(ResidueId id) {
        return id == null ? "no residue" : id.getAuthSeqId() + (id.getInsertionCode() == null ? "" : id.getInsertionCode());
    }

    // ------------------------------------------------------------------ //
    //  c) The residues with an insertion code that are in pairs           //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("combinations")
    @DisplayName("c. I residui con codice di inserzione nelle coppie escono con il codice, alla posizione dell'oracolo: insieme esatto")
    void residuesWithInsertionCodeInPairs(Combination c) throws Exception {
        Oracle oracle = oracle(c.reference());
        JsonNode json = json(c);
        JsonNode residues = json.get("residues");

        Set<Integer> inPairs = new LinkedHashSet<>();
        int codedPairs = 0;
        for (String kind : new String[] { "basePairs", "stackings" }) {
            for (int[] p : positions(json.get(kind))) {
                inPairs.add(p[0]);
                inPairs.add(p[1]);
                if (oracle.at(p[0]).code() != null || oracle.at(p[1]).code() != null) codedPairs++;
            }
        }
        List<String> touched = new ArrayList<>();
        for (int position : inPairs.stream().sorted().toList()) {
            OracleRow row = oracle.at(position);
            if (row.code() == null) continue;
            touched.add(row.codedKey());
            // in the residue table of the JSON, at the position of the oracle, with the number and the code
            JsonNode residue = residues.get(position - 1);
            assertEquals(position, residue.get("position").asInt());
            assertEquals(row.author().intValue(), residue.get("authSeqId").asInt(), c.id() + " " + row.codedKey());
            assertEquals(row.code(), residue.get("insertionCode").asText(), c.id() + " " + row.codedKey());
        }
        assertEquals(c.codedResidues(), touched, c.id() + ": residues with an insertion code that are in some pair");
        assertEquals(c.codedPairs(), codedPairs, c.id() + ": pairs that touch a residue with an insertion code");

        // the same set without the output: from what the tool wrote (the tools that report the codes) or from the raw
        // file and the order of the residues (RNAview, bpnet, which do not write the code)
        List<String> expected = new ArrayList<>();
        if (c.tool() == ToolType.RNAVIEW || c.tool() == ToolType.BPNET) {
            Set<Integer> positions = new LinkedHashSet<>();
            List<OracleRow> modelled = oracle.modelled();
            for (RawIndexPair raw : rawIndexPairs(c)) {
                positions.add(modelled.get(raw.first() - 1).seqId());
                positions.add(modelled.get(raw.second() - 1).seqId());
            }
            for (int position : positions.stream().sorted().toList()) {
                if (oracle.at(position).code() != null) expected.add(oracle.at(position).codedKey());
            }
        } else {
            Set<String> keys = new LinkedHashSet<>();
            for (Pair p : parsed(c).getPairs()) {
                for (ResidueId id : new ResidueId[] { p.getResidue1(), p.getResidue2() }) {
                    if (id.getInsertionCode() != null) keys.add(id.getAuthSeqId() + id.getInsertionCode());
                }
            }
            for (OracleRow row : oracle.rows) {
                if (row.code() != null && keys.contains(row.authorKey())) expected.add(row.codedKey());
            }
        }
        assertEquals(expected, touched, c.id() + ": the same set, from the tool");

        // RNAML has no field for the code: its pairs are at the positions of the JSON, which the oracle has just placed
        Document d = rnaml(c);
        assertEquals(jsonPositions(json.get("basePairs")), rnamlPositions(d, "base-pair"));
        assertEquals(jsonPositions(json.get("stackings")), rnamlPositions(d, "base-stack"));
    }

    // ------------------------------------------------------------------ //
    //  d) The complete table                                              //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("combinations")
    @DisplayName("d. Tabella completa 1..N: numeri d'autore e codici di tutte le posizioni uguali all'oracolo, sequenza BPSEQ = sequenza canonica")
    void completeTableMatchesTheOracle(Combination c) throws Exception {
        Oracle oracle = oracle(c.reference());
        Run run = run(c);
        JsonNode residues = json(c).get("residues");

        assertEquals(c.positions(), oracle.rows.size(), "positions of the reference");
        assertEquals(c.positions(), residues.size(), "residues of the JSON");
        assertEquals(c.unmodelled(), oracle.unmodelledPositions().size(), "positions without coordinates of the reference");
        List<Integer> unmodelled = new ArrayList<>();
        for (int i = 0; i < residues.size(); i++) {
            JsonNode r = residues.get(i);
            OracleRow o = oracle.at(i + 1);
            String where = c.id() + " position " + (i + 1);
            assertEquals(i + 1, r.get("position").asInt(), where);
            assertEquals(o.seqId(), r.get("labelSeqId").asInt(), where);
            assertEquals(o.monId(), r.get("residueName").asText(), where);
            if (o.author() == null) {
                // a residue without coordinates: it is in the table, with no author number and no code
                assertTrue(r.get("authSeqId").isNull(), where + ": authSeqId");
                assertTrue(r.get("insertionCode").isNull(), where + ": insertionCode");
                unmodelled.add(i + 1);
            } else {
                assertEquals(o.author().intValue(), r.get("authSeqId").asInt(), where + ": authSeqId");
                if (o.code() == null) {
                    assertTrue(r.get("insertionCode").isNull(), where + ": insertionCode");
                } else {
                    assertEquals(o.code(), r.get("insertionCode").asText(), where + ": insertionCode");
                }
            }
        }
        assertEquals(oracle.unmodelledPositions(), unmodelled, c.id() + ": positions without coordinates");

        // BPSEQ: one row per position, the sequence is the canonical one of the entity, no residue without coordinates is paired
        StringBuilder sequence = new StringBuilder();
        List<String> rows = run.bpseq().lines().toList();
        for (String row : rows) sequence.append(row.split(" ")[1]);
        assertEquals(oracle.can, sequence.toString(), c.id() + ": BPSEQ sequence");
        assertEquals(c.positions(), oracle.can.length());
        for (int position : oracle.unmodelledPositions()) {
            assertEquals("0", rows.get(position - 1).split(" ")[2], c.id() + ": BPSEQ partner of the position without coordinates " + position);
        }

        // RNAML: the table 1..N, the sequence of the reference
        Document d = rnaml(c);
        Element table = (Element) d.getElementsByTagName("numbering-table").item(0);
        assertEquals(String.valueOf(c.positions()), table.getAttribute("length"));
        StringBuilder expectedTable = new StringBuilder();
        for (int i = 1; i <= c.positions(); i++) expectedTable.append(i > 1 ? " " : "").append(i);
        assertEquals(expectedTable.toString(), table.getTextContent().trim().replaceAll("\\s+", " "));
        assertEquals(oracle.can, d.getElementsByTagName("seq-data").item(0).getTextContent(), c.id() + ": RNAML sequence");
    }

    @Test
    @DisplayName("d. L'oracolo legge i fatti dei fixture: 1522 posizioni e 15 senza coordinate in 1FJG A, 19 codici, 17A in 5LZA v, nessun codice in 4V9D AV")
    void oracleReadsTheDocumentedFacts() throws Exception {
        Oracle f = oracle(REF_1FJG_A);
        assertEquals(1522, f.rows.size());
        assertEquals(1522, f.can.length());
        // no coordinates for positions 1-5 and 1513-1522 (the README of the fixtures, and the C1' rows of the file)
        List<Integer> expected = new ArrayList<>();
        for (int i = 1; i <= 5; i++) expected.add(i);
        for (int i = 1513; i <= 1522; i++) expected.add(i);
        assertEquals(expected, f.unmodelledPositions());
        assertEquals(
            List.of(
                "129A@124", "190A@186", "190B@187", "190C@188", "190D@189", "190E@190", "190F@191", "190G@192", "190H@193",
                "190I@194", "190J@195", "190K@196", "190L@197", "1003A@982", "1030A@1010", "1030B@1011", "1030C@1012",
                "1030D@1013", "1361A@1344"
            ),
            f.codedResidues()
        );
        // the number 190 exists both without (position 185) and with codes
        assertEquals("190", f.at(185).authorKey());
        assertEquals("190A", f.at(186).authorKey());

        Oracle v = oracle(REF_5LZA_V);
        assertEquals(77, v.rows.size());
        assertEquals(List.of("17A@18"), v.codedResidues());
        assertEquals("17", v.at(17).authorKey());
        assertTrue(v.unmodelledPositions().isEmpty());

        Oracle av = oracle(REF_4V9D_AV);
        assertEquals(76, av.rows.size());
        assertTrue(av.codedResidues().isEmpty());
        assertTrue(av.unmodelledPositions().isEmpty());
    }

    // ------------------------------------------------------------------ //
    //  e) The number of pairs                                             //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("combinations")
    @DisplayName("e. Numero di coppie in uscita = coppie del file del tool: nessuna scartata dal riallineamento, e il solo WARN è quello della catena abbreviata di 4V9D")
    void pairCounts(Combination c) throws Exception {
        JsonNode json = json(c);
        int expected = rawInteractionCount(c);
        assertEquals(expected, c.pairs(), c.id() + ": pairs that the raw file of the tool states");
        assertEquals(c.basePairs(), json.get("basePairs").size(), c.id() + ": base pairs");
        assertEquals(c.stackings(), json.get("stackings").size(), c.id() + ": stackings");
        assertEquals(expected, parsed(c).getPairs().size(), c.id() + ": pairs read by the parser");

        // a pair that cannot be aligned is discarded with a warning of the realignment: there is none. The only warning is
        // the one of the chain that RNAview shortens (V for AV in 4V9D), once for each of the four outputs of run().
        List<String> warnings = run(c).realignmentWarnings();
        if (c.id().equals("4V9D AV RNAVIEW")) {
            assertEquals(4, warnings.size(), warnings.toString());
            for (String warning : warnings) {
                assertTrue(warning.contains("the tool output has chain V and the reference chain is AV:"), warning);
            }
        } else {
            assertEquals(List.of(), warnings, c.id() + ": warnings of the realignment");
        }

        Document d = rnaml(c);
        assertEquals(c.basePairs(), d.getElementsByTagName("base-pair").getLength());
        assertEquals(c.stackings(), d.getElementsByTagName("base-stack").getLength());

        // the canonical BPSEQ is symmetric and every pair of it is a cWW pair of the JSON
        List<String> rows = run(c).bpseq().lines().toList();
        Set<String> cww = new LinkedHashSet<>();
        for (JsonNode bp : json.get("basePairs")) {
            if (bp.get("normalizedFamily").asText().equals("cWW")) {
                cww.add(unordered(bp.get("firstResidue").asInt(), bp.get("secondResidue").asInt()));
            }
        }
        for (int i = 0; i < rows.size(); i++) {
            int partner = Integer.parseInt(rows.get(i).split(" ")[2]);
            if (partner == 0) continue;
            assertEquals(i + 1, Integer.parseInt(rows.get(partner - 1).split(" ")[2]), c.id() + ": row " + (i + 1) + " is not symmetric");
            assertTrue(cww.contains(unordered(i + 1, partner)), c.id() + ": " + (i + 1) + "-" + partner + " is not a cWW pair of the JSON");
        }
    }

    @Test
    @DisplayName("e. Gli stessi conteggi dei test del riallineamento: RNAview 1FJG 1080 coppie, RNAview 4V9D 44, bpnet 5LZA v 26, tutte tenute")
    void countsOfTheRealignmentTests() throws Exception {
        for (Map.Entry<String, Integer> known : Map.of("1FJG A RNAVIEW", 1080, "4V9D AV RNAVIEW", 44, "5LZA v BPNET", 26).entrySet()) {
            Combination c = combination(known.getKey());
            JsonNode json = json(c);
            assertEquals(known.getValue().intValue(), json.get("basePairs").size() + json.get("stackings").size(), known.getKey());
            assertEquals(known.getValue().intValue(), parsed(c).getPairs().size(), known.getKey() + ": pairs read, all of them kept");
        }
    }

    // ------------------------------------------------------------------ //
    //  f) FR3D text file with several chains or models, wrong chain       //
    // ------------------------------------------------------------------ //

    /** The warnings and errors that a call logs, and whether the realignment started. */
    private static final class LogWatcher implements AutoCloseable {

        private final Logger root = (Logger) LoggerFactory.getLogger(org.slf4j.Logger.ROOT_LOGGER_NAME);
        private final ListAppender<ILoggingEvent> appender = new ListAppender<>();

        LogWatcher() {
            appender.start();
            root.addAppender(appender);
        }

        List<String> warnings() {
            return appender.list
                .stream()
                .filter(e -> e.getLevel().isGreaterOrEqual(Level.WARN))
                .map(e -> e.getLoggerName() + ": " + e.getFormattedMessage())
                .toList();
        }

        boolean realignmentStarted() {
            return appender.list.stream().anyMatch(e -> e.getLoggerName().endsWith("ReferenceReindexer"));
        }

        @Override
        public void close() {
            root.detachAppender(appender);
        }
    }

    @Test
    @DisplayName("f. FR3D testuale con due catene o due modelli: ParseException con riga e colonna, prima del riallineamento; catena richiesta sbagliata: IllegalArgumentException")
    void textFileWithSeveralChainsOrModelsAndWrongChain(@TempDir Path directory) throws Exception {
        List<String> original = new ArrayList<>(lines(FR3D_5LZA));
        while (original.get(original.size() - 1).isBlank()) original.remove(original.size() - 1);
        int count = original.size();

        // (a) the lines of the file and the same lines with the chain v changed into w
        List<String> twoChains = new ArrayList<>(original);
        for (String line : original) twoChains.add(line.replace("|v|", "|w|"));
        // (b) the lines of the file and the same lines with the model 1 changed into 2
        List<String> twoModels = new ArrayList<>(original);
        for (String line : original) twoModels.add(line.replace("|1|v|", "|2|v|"));
        Path chainsFile = directory.resolve("two_chains.txt");
        Path modelsFile = directory.resolve("two_models.txt");
        Files.write(chainsFile, twoChains);
        Files.write(modelsFile, twoModels);
        assertEquals(2 * count, twoChains.size());
        assertTrue(twoChains.get(count).contains("|w|") && !twoChains.get(count).contains("|v|"));
        assertTrue(twoModels.get(count).contains("|2|v|") && !twoModels.get(count).contains("|1|v|"));

        File reference = file(REF_5LZA_V);
        RnaUnifier unifier = new RnaUnifier();

        // control: the file of one chain, as it is, is realigned (the log of the realignment is seen) and gives 77 rows
        try (LogWatcher log = new LogWatcher()) {
            String bpseq = unifier.processLocal(file(FR3D_5LZA), ToolType.FR3D, OutputFormat.BPSEQ, reference, "v");
            assertEquals(77, bpseq.lines().count());
            assertTrue(log.realignmentStarted(), "the realignment logs when it runs");
        }

        // The parser refuses the file when it reads it, which the library does before it moves the positions onto the
        // reference: the error has the line (the first one of the second chain or model) and the column of the parser,
        // and the realignment never starts. It is the same error as without a reference.
        String prefix = "line " + (count + 1) + ":0 a text file must have a single chain and a single model; found ";
        for (OutputFormat format : OutputFormat.values()) {
            try (LogWatcher log = new LogWatcher()) {
                ParseException chains = assertThrows(
                    ParseException.class,
                    () -> unifier.processLocal(chainsFile.toFile(), ToolType.FR3D, format, reference, "v"),
                    "two chains, " + format
                );
                assertEquals(prefix + "models: 1; chains: v, w", chains.getMessage());
                assertEquals(0, chains.getErrorOffset());
                assertFalse(log.realignmentStarted());
            }
            try (LogWatcher log = new LogWatcher()) {
                ParseException models = assertThrows(
                    ParseException.class,
                    () -> unifier.processLocal(modelsFile.toFile(), ToolType.FR3D, format, reference, "v"),
                    "two models, " + format
                );
                assertEquals(prefix + "models: 1, 2; chains: v", models.getMessage());
                assertEquals(0, models.getErrorOffset());
                assertFalse(log.realignmentStarted());
            }
        }
        ParseException withoutReference = assertThrows(
            ParseException.class,
            () -> unifier.process(chainsFile.toFile(), ToolType.FR3D, OutputFormat.BPSEQ)
        );
        assertEquals(prefix + "models: 1; chains: v, w", withoutReference.getMessage());

        // A file of a single chain with the wrong chain requested (V instead of v, and a chain that does not exist):
        // the reference does not have it, and the error lists the chains it has. Nothing is logged as a warning.
        for (String wrong : List.of("V", "w")) {
            for (OutputFormat format : OutputFormat.values()) {
                try (LogWatcher log = new LogWatcher()) {
                    IllegalArgumentException e = assertThrows(
                        IllegalArgumentException.class,
                        () -> unifier.processLocal(file(FR3D_5LZA), ToolType.FR3D, format, reference, wrong),
                        wrong + ", " + format
                    );
                    assertEquals(
                        "Author chain '" + wrong + "' is not a polymer chain of 5LZA_chain_v_C1prime.cif (model 1). Author chains available: [v]",
                        e.getMessage()
                    );
                    assertEquals(List.of(), log.warnings());
                    assertFalse(log.realignmentStarted());
                }
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  g) Where the tools disagree on the residues with a code            //
    // ------------------------------------------------------------------ //

    /** The canonical pairs (partner > position) of the BPSEQ of a combination, as "min-max". */
    private static Set<String> canonicalPairs(Combination c) {
        Set<String> pairs = new LinkedHashSet<>();
        int i = 0;
        for (String row : run(c).bpseq().lines().toList()) {
            i++;
            int partner = Integer.parseInt(row.split(" ")[2]);
            if (partner > i) pairs.add(i + "-" + partner);
        }
        return pairs;
    }

    private static int[] partners(Combination c) {
        List<String> rows = run(c).bpseq().lines().toList();
        int[] partner = new int[rows.size() + 1];
        for (int i = 1; i <= rows.size(); i++) partner[i] = Integer.parseInt(rows.get(i - 1).split(" ")[2]);
        return partner;
    }

    private static Combination combination(String id) {
        return COMBINATIONS.stream().filter(c -> c.id().equals(id)).findFirst().orElseThrow();
    }

    @Test
    @DisplayName("g. 1FJG A, quattro tool: i disaccordi dei BPSEQ canonici sui residui con codice e le posizioni con partner diversi, insieme esatto")
    void toolsDisagreeOnFjgOnlyWhereTheyDoNotAnnotateTheSamePair() {
        List<Combination> tools = List.of(
            combination("1FJG A FR3D"),
            combination("1FJG A MCANNOTATE"),
            combination("1FJG A RNAVIEW"),
            combination("1FJG A X3DNA")
        );
        Oracle oracle = oracle(REF_1FJG_A);
        Set<Integer> coded = new LinkedHashSet<>();
        for (OracleRow row : oracle.rows) if (row.code() != null) coded.add(row.seqId());

        // The canonical pairs that touch a residue with a code, and the tools that have each one. Seven pairs: five
        // are in all the tools (the helix 182-197 .. 187-192, with 190A-190L); 185-194 (190 with 190I) is not in the
        // FR3D file at all (the file has no pair of any kind for that residue pair), and 982-1021 (1003A with 1038) is
        // cWW only in DSSR: RNAview has it as cWS, MC-Annotate with an unknown bond type, and FR3D has no pair for it.
        Map<String, List<String>> byPair = new TreeMap<>();
        for (Combination c : tools) {
            for (String pair : canonicalPairs(c)) {
                String[] ends = pair.split("-");
                if (coded.contains(Integer.parseInt(ends[0])) || coded.contains(Integer.parseInt(ends[1]))) {
                    byPair.computeIfAbsent(pair, k -> new ArrayList<>()).add(c.tool().name());
                }
            }
        }
        List<String> all = List.of("FR3D", "MCANNOTATE", "RNAVIEW", "X3DNA");
        Map<String, List<String>> expected = new TreeMap<>();
        for (String pair : List.of("182-197", "183-196", "184-195", "186-193", "187-192")) expected.put(pair, all);
        expected.put("185-194", List.of("MCANNOTATE", "RNAVIEW", "X3DNA"));
        expected.put("982-1021", List.of("X3DNA"));
        assertEquals(expected, byPair);

        // The positions that two tools pair with different residues (canonical). They are three, and none is a residue
        // with a code: the files of the tools themselves say different things there. At 268 (author number 272) RNAview
        // lists 254-272 as "+/+ cis" and 251-272 as "W/W cis" with one hydrogen bond, MC-Annotate lists both as Ww/Ww
        // and Wh/Wh, FR3D and DSSR only 254-272 as cWW; at 788 (author 804) RNAview has 778-804 and 775-804, the other
        // tools 778-804; at 1022 (author 1039) RNAview says 1003-1039 and DSSR says 1002-1039. The output keeps what each
        // file says (see the check of every pair), and the canonical BPSEQ keeps one partner for a position.
        Map<Integer, Map<String, Integer>> conflicts = new TreeMap<>();
        Map<String, int[]> partners = new LinkedHashMap<>();
        for (Combination c : tools) partners.put(c.tool().name(), partners(c));
        for (int position = 1; position <= 1522; position++) {
            Map<String, Integer> byTool = new TreeMap<>();
            for (Map.Entry<String, int[]> e : partners.entrySet()) {
                if (e.getValue()[position] != 0) byTool.put(e.getKey(), e.getValue()[position]);
            }
            if (byTool.values().stream().distinct().count() > 1) conflicts.put(position, byTool);
        }
        Map<Integer, Map<String, Integer>> expectedConflicts = new TreeMap<>();
        expectedConflicts.put(268, Map.of("FR3D", 250, "MCANNOTATE", 247, "RNAVIEW", 247, "X3DNA", 250));
        expectedConflicts.put(788, Map.of("FR3D", 762, "MCANNOTATE", 762, "RNAVIEW", 759, "X3DNA", 762));
        expectedConflicts.put(1022, Map.of("RNAVIEW", 981, "X3DNA", 980));
        assertEquals(expectedConflicts, new TreeMap<>(conflicts));
        for (int position : expectedConflicts.keySet()) assertFalse(coded.contains(position));
    }

    @Test
    @DisplayName("g. 5LZA v, quattro tool: stesse 22 coppie canoniche (Barnaba ne ha una in più, 33-39), nessuna coppia tocca 17A")
    void toolsAgreeOnFiveLzaV() {
        Set<String> fr3d = canonicalPairs(combination("5LZA v FR3D"));
        assertEquals(22, fr3d.size());
        assertEquals(fr3d, canonicalPairs(combination("5LZA v MCANNOTATE")));
        assertEquals(fr3d, canonicalPairs(combination("5LZA v BPNET")));
        Set<String> barnaba = new LinkedHashSet<>(canonicalPairs(combination("5LZA v BARNABA")));
        assertTrue(barnaba.remove("33-39"), "Barnaba has the pair 33-39 that the other tools do not have");
        assertEquals(fr3d, barnaba);

        // position 18 is 17A: the number 17 is at position 17, and none of the four tools has a pair, of any kind, for either
        for (String id : List.of("5LZA v FR3D", "5LZA v MCANNOTATE", "5LZA v BPNET", "5LZA v BARNABA")) {
            Combination c = combination(id);
            assertEquals(0, c.codedPairs(), id);
            assertEquals(0, partners(c)[18], id + ": canonical partner of 17A");
        }
    }
}
