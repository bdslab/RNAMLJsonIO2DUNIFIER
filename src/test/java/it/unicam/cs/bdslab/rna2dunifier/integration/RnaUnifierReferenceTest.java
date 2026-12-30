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

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import it.unicam.cs.bdslab.rna2dunifier.OutputFormat;
import it.unicam.cs.bdslab.rna2dunifier.RnaUnifier;
import it.unicam.cs.bdslab.rna2dunifier.exporter.BpseqExporter;
import it.unicam.cs.bdslab.rna2dunifier.models.BasePairInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader;
import it.unicam.cs.bdslab.rna2dunifier.reference.CifDownloader;
import it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer;
import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.FileInputStream;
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
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.concurrent.CopyOnWriteArrayList;
import java.util.regex.Pattern;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.xml.sax.InputSource;

/**
 * Tests of the methods of {@link RnaUnifier} that use a reference: {@code process}, {@code processLocal},
 * {@code parse} and {@code parseLocal}. The download is replaced by a fake {@link CifDownloader} that copies a
 * fixture; a {@link ProxySelector} records every network access attempt, and none is allowed.
 *
 * <p>Facts used (checked with a script on the downloaded files, see the README of the fixtures): 4PLX chain B has 76
 * positions with author number = position and no coordinates for 56, 57, 58; 2K95 chain A has 48 positions.
 */
@DisplayName("RnaUnifier – con riferimento mmCIF/PDB")
class RnaUnifierReferenceTest {

    private static final String REF_4PLX = "mmcif/4PLX.cif";
    private static final String REF_2K95 = "mmcif/2K95_model1.cif";

    private static final String BPNET_4PLX_B = "rna-output/bpnet/4PLX_B.4PLX_B.out";

    private static final List<String> TOOL_FILES_4PLX_B = List.of(
        "BARNABA:rna-output/barnaba/4PLX_B.pdb.ANNOTATE.pairing.out",
        "BPNET:rna-output/bpnet/4PLX_B.4PLX_B.out",
        "FR3D:rna-output/fr3d/4PLX_B_B_basepair.json",
        "MCANNOTATE:rna-output/mc-annotate/txt/4PLX_B.txt",
        "RNAPOLIS:rna-output/rnapolis/4PLX_B.3db",
        "X3DNA:rna-output/x3dna-dssr/4PLX_B_dssr.json"
    );

    private static final List<String> TOOL_FILES_2K95_A = List.of(
        "BARNABA:rna-output/barnaba/2K95_A.pdb.ANNOTATE.pairing.out",
        "BPNET:rna-output/bpnet/2K95_A.2K95_A.out",
        "FR3D:rna-output/fr3d/2K95_A_A_basepair.json",
        "MCANNOTATE:rna-output/mc-annotate/txt/2K95_A.txt",
        "RNAPOLIS:rna-output/rnapolis/2K95_A.3db",
        "RNAVIEW:rna-output/rnaview/2K95_A.pdb.out",
        "X3DNA:rna-output/x3dna-dssr/2K95_A_dssr.json"
    );

    // ------------------------------------------------------------------ //
    //  Network guard and fake downloader                                  //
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

    /** Copies a fixture into a temporary {@code .cif} file, like a download would, and records what happens. */
    private static final class FakeDownloader implements CifDownloader {

        private final String fixture;
        final List<String> requested = new ArrayList<>();
        final List<File> returned = new ArrayList<>();

        FakeDownloader(String fixture) {
            this.fixture = fixture;
        }

        @Override
        public File download(String pdbId) throws IOException {
            requested.add(pdbId);
            File temp = Files.createTempFile("fake-download-", ".cif").toFile();
            try (InputStream is = resourceStream(fixture)) {
                Files.write(temp.toPath(), is.readAllBytes());
            }
            returned.add(temp);
            return temp;
        }
    }

    private FakeDownloader fake;
    private RnaUnifier unifier;

    @BeforeEach
    void setUp() {
        fake = new FakeDownloader(REF_4PLX);
        unifier = new RnaUnifier(new BpseqExporter(), fake);
    }

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static InputStream resourceStream(String path) {
        InputStream is = RnaUnifierReferenceTest.class.getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private static File file(String path) {
        URL url = RnaUnifierReferenceTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static String raw(String path) throws IOException {
        try (InputStream is = resourceStream(path)) {
            return new String(is.readAllBytes(), StandardCharsets.UTF_8);
        }
    }

    private static ToolType toolOf(String entry) {
        return ToolType.valueOf(entry.substring(0, entry.indexOf(':')));
    }

    private static String pathOf(String entry) {
        return entry.substring(entry.indexOf(':') + 1);
    }

    private static List<String> rows(String bpseq) {
        return bpseq.lines().toList();
    }

    /** Partner column of every row of a canonical BPSEQ. */
    private static int[] partners(String bpseq) {
        List<String> rows = rows(bpseq);
        int[] partner = new int[rows.size()];
        for (int i = 0; i < rows.size(); i++) {
            String[] cols = rows.get(i).split(" ");
            assertEquals(3, cols.length, rows.get(i));
            assertEquals(String.valueOf(i + 1), cols[0]);
            partner[i] = Integer.parseInt(cols[2]);
        }
        return partner;
    }

    private static void assertSymmetric(int[] partner) {
        for (int i = 0; i < partner.length; i++) {
            if (partner[i] != 0) {
                assertTrue(partner[i] <= partner.length);
                assertEquals(i + 1, partner[partner[i] - 1], "row " + (i + 1) + " is not symmetric");
            }
        }
    }

    /** The BPSEQ of the same pipeline, written out step by step with the public pieces: the expected text. */
    private static String directCanonical(ToolType tool, String toolPath, String reference, String chain) throws Exception {
        ChainReference ref = ChainReferenceReader.read(file(reference), chain);
        try (InputStream is = resourceStream(toolPath)) {
            ExtendedRNASecondaryStructure parsed = ParserFactory.getParser(tool).parse(is);
            return new BpseqExporter().printCanonicalBPSEQ(ReferenceReindexer.reindex(parsed, tool, ref));
        }
    }

    /** A string that identifies an enriched structure, without the execution date. */
    private static String summary(EnrichedRNASecondaryStructure e) {
        StringBuilder sb = new StringBuilder();
        sb.append("seq=").append(e.getSource().getSequence()).append('\n');
        sb.append("bp=").append(e.getBasePairInteractions().size());
        sb.append(" st=").append(e.getStackingInteractions().size());
        sb.append(" tr=").append(e.getBaseTripleInteractions().size()).append('\n');
        e.getResidueByPosition().forEach((pos, id) ->
            sb.append(pos).append(':').append(id.getAuthSeqId()).append(':').append(id.getAuthAsymId()).append(':')
                .append(id.getLabelSeqId()).append(':').append(id.getLabelAsymId()).append(':').append(id.getResidueName()).append('\n')
        );
        return sb.toString();
    }

    private static void assertValidJson(String json) throws IOException {
        JsonNode root = new ObjectMapper().readTree(json);
        // the top-level keys the JsonExporterTest checks for the current schema
        for (String key : new String[] { "schemaVersion", "structure", "residues", "basePairs", "stackings", "baseTriples" }) {
            assertTrue(root.has(key), "Missing top-level key: " + key);
        }
        assertFalse(root.get("residues").isEmpty());
    }

    private static void assertWellFormedRnaml(String xml) throws Exception {
        DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/nonvalidating/load-external-dtd", false);
        DocumentBuilder builder = factory.newDocumentBuilder();
        builder.setEntityResolver((publicId, systemId) -> new InputSource(new StringReader("")));
        assertEquals(
            "rnaml",
            builder.parse(new ByteArrayInputStream(xml.getBytes(StandardCharsets.UTF_8))).getDocumentElement().getTagName()
        );
    }

    // ------------------------------------------------------------------ //
    //  1-2. processLocal                                                  //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("1. processLocal BPSEQ (bpnet 4PLX_B, riferimento 4PLX.cif B): 76 righe, 56-58 a 0, simmetrico, uguale alla pipeline a mano")
    void processLocalBpseq() throws Exception {
        String result = unifier.processLocal(file(BPNET_4PLX_B), ToolType.BPNET, OutputFormat.BPSEQ, file(REF_4PLX), "B");

        assertEquals(76, rows(result).size());
        int[] partner = partners(result);
        for (int unmodelled : List.of(56, 57, 58)) {
            assertEquals(0, partner[unmodelled - 1], "row " + unmodelled + " is a residue without coordinates");
        }
        assertSymmetric(partner);
        assertTrue(Arrays.stream(partner).anyMatch(p -> p != 0));
        // the same text as the pieces used one by one (parser, reindexer, exporter)
        assertEquals(directCanonical(ToolType.BPNET, BPNET_4PLX_B, REF_4PLX, "B"), result);
        // and without a reference the output is the shorter, compacted one (73 residues)
        assertEquals(73, rows(unifier.process(file(BPNET_4PLX_B), ToolType.BPNET, OutputFormat.BPSEQ)).size());
        assertEquals(0, fake.requested.size(), "a local reference never downloads");
    }

    @Test
    @DisplayName("2. processLocal con BPSEQE (77 righe), JSON (valido) e RNAML (ben formato) su 4PLX_B")
    void processLocalOtherFormats() throws Exception {
        String bpseqe = unifier.processLocal(file(BPNET_4PLX_B), ToolType.BPNET, OutputFormat.BPSEQE, file(REF_4PLX), "B");
        assertEquals(77, rows(bpseqe).size(), "header + 76 positions");
        assertTrue(rows(bpseqe).get(0).startsWith("id"));

        String json = unifier.processLocal(file(BPNET_4PLX_B), ToolType.BPNET, OutputFormat.JSON, file(REF_4PLX), "B");
        assertValidJson(json);

        String rnaml = unifier.processLocal(file(BPNET_4PLX_B), ToolType.BPNET, OutputFormat.RNAML, file(REF_4PLX), "B");
        assertWellFormedRnaml(rnaml);
    }

    // ------------------------------------------------------------------ //
    //  3. process (download) with the fake downloader                     //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("3. process con il downloader finto: stesso testo di processLocal, una sola chiamata, file temporaneo cancellato (anche in errore)")
    void processDownloadsOnceAndDeletesTheTemporaryFile() throws Exception {
        String viaDownload = unifier.process(file(BPNET_4PLX_B), ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "B");
        String local = unifier.processLocal(file(BPNET_4PLX_B), ToolType.BPNET, OutputFormat.BPSEQ, file(REF_4PLX), "B");

        assertEquals(local, viaDownload);
        assertEquals(List.of("4PLX"), fake.requested, "one call, with the ID given");
        assertEquals(1, fake.returned.size());
        assertFalse(fake.returned.get(0).exists(), "the temporary file is deleted");

        // an error of the reader (chain not in the reference): the file is deleted all the same
        FakeDownloader second = new FakeDownloader(REF_4PLX);
        RnaUnifier other = new RnaUnifier(new BpseqExporter(), second);
        IllegalArgumentException e = assertThrows(
            IllegalArgumentException.class,
            () -> other.process(file(BPNET_4PLX_B), ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "Z")
        );
        assertTrue(e.getMessage().contains("[A, B, C]"), e.getMessage());
        assertEquals(1, second.requested.size());
        assertFalse(second.returned.get(0).exists(), "the temporary file is deleted after an error too");

        // an error of the tool output: the reference was read, the file is deleted
        FakeDownloader third = new FakeDownloader(REF_4PLX);
        RnaUnifier another = new RnaUnifier(new BpseqExporter(), third);
        assertThrows(
            IOException.class,
            () -> another.process(new File("does-not-exist.out"), ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "B")
        );
        assertFalse(third.returned.get(0).exists());
    }

    // ------------------------------------------------------------------ //
    //  4. parse / parseLocal                                              //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("4. parseLocal e parse: ResidueId con labelSeqId e labelAsymId del riferimento e authSeqId originale del tool")
    void parseReturnsEnrichedStructureWithLabels() throws Exception {
        // Direct reading of the bpnet file (lines 27, 62 and 86): "2 2 G ? B 54 54 U ? B W:WC", "37 37 U ? B 73 76 A23 ? B W:WC"
        // (serial 73 is PDB number 76) and "61 64 A ? B 51 51 C ? B s:sC" (serial 61 is PDB number 64).
        String text = raw(BPNET_4PLX_B);
        assertTrue(Pattern.compile("^\\s*2\\s+2\\s+G\\s+\\?\\s+B\\s+54\\s+54\\s+U\\s+\\?\\s+B\\s+W:WC", Pattern.MULTILINE).matcher(text).find());
        assertTrue(Pattern.compile("^\\s*37\\s+37\\s+U\\s+\\?\\s+B\\s+73\\s+76\\s+A23\\s+\\?\\s+B\\s+W:WC", Pattern.MULTILINE).matcher(text).find());
        assertTrue(Pattern.compile("^\\s*61\\s+64\\s+A\\s+\\?\\s+B\\s+51\\s+51\\s+C\\s+\\?\\s+B\\s+s:sC", Pattern.MULTILINE).matcher(text).find());

        EnrichedRNASecondaryStructure local = unifier.parseLocal(file(BPNET_4PLX_B), ToolType.BPNET, file(REF_4PLX), "B");
        EnrichedRNASecondaryStructure downloaded = unifier.parse(file(BPNET_4PLX_B), ToolType.BPNET, "4PLX", "B");
        assertEquals(summary(local), summary(downloaded));

        for (EnrichedRNASecondaryStructure enriched : List.of(local, downloaded)) {
            assertEquals(76, enriched.getSource().getSequence().length());
            for (int[] expected : new int[][] { { 2, 54 }, { 37, 76 }, { 64, 51 } }) {
                BasePairInteraction bp = findInteraction(enriched, expected[0], expected[1]);
                assertNotNull(bp, "pair " + expected[0] + "-" + expected[1]);
                for (ResidueId id : List.of(bp.getFirstResidue(), bp.getSecondResidue())) {
                    assertEquals("B", id.getLabelAsymId());
                    assertEquals("B", id.getAuthAsymId());
                    // 4PLX chain B: the reference position of an author number is the number itself
                    assertEquals(id.getAuthSeqId(), id.getLabelSeqId());
                }
            }
            // the residue of the A23 pair keeps its raw name, and sits at position 76 (zero-based 75)
            ResidueId a23 = enriched.getResidueByPosition().get(75);
            assertEquals(76, a23.getAuthSeqId());
            assertEquals(76, a23.getLabelSeqId());
            assertEquals("A23", a23.getResidueName());
            // positions after the unmodelled 56-58 are not shifted: the author number 64 is at zero-based 63
            assertEquals(64, enriched.getResidueByPosition().get(63).getAuthSeqId());
            enriched.getResidueByPosition().forEach((pos, id) -> assertEquals(pos + 1, id.getLabelSeqId()));
        }
        assertEquals(List.of("4PLX"), fake.requested);
    }

    private static BasePairInteraction findInteraction(EnrichedRNASecondaryStructure e, int a, int b) {
        for (BasePairInteraction bp : e.getBasePairInteractions()) {
            int x = bp.getFirstResidue().getAuthSeqId();
            int y = bp.getSecondResidue().getAuthSeqId();
            if ((x == a && y == b) || (x == b && y == a)) return bp;
        }
        return null;
    }

    // ------------------------------------------------------------------ //
    //  5. With and without ToolType, File and InputStream                 //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("5. Overload con e senza ToolType, con File e con InputStream, per le quattro famiglie: stesso risultato (tutti i tool sono rilevati)")
    void overloadsAgree() throws Exception {
        // The automatic detection recognises the output of all the seven tools (checked on every file used here).
        for (String entry : TOOL_FILES_4PLX_B) {
            ToolType tool = toolOf(entry);
            String path = pathOf(entry);
            File toolFile = file(path);
            File ref = file(REF_4PLX);

            String expected = unifier.processLocal(toolFile, tool, OutputFormat.BPSEQ, ref, "B");
            String expectedSummary = summary(unifier.parseLocal(toolFile, tool, ref, "B"));

            // processLocal
            assertEquals(expected, unifier.processLocal(toolFile, OutputFormat.BPSEQ, ref, "B"), tool + " File auto");
            try (InputStream is = new FileInputStream(toolFile)) {
                assertEquals(expected, unifier.processLocal(is, tool, OutputFormat.BPSEQ, ref, "B"), tool + " stream");
            }
            try (InputStream is = new FileInputStream(toolFile)) {
                assertEquals(expected, unifier.processLocal(is, OutputFormat.BPSEQ, ref, "B"), tool + " stream auto");
            }
            // process (download)
            assertEquals(expected, unifier.process(toolFile, tool, OutputFormat.BPSEQ, "4PLX", "B"));
            assertEquals(expected, unifier.process(toolFile, OutputFormat.BPSEQ, "4PLX", "B"));
            try (InputStream is = new FileInputStream(toolFile)) {
                assertEquals(expected, unifier.process(is, tool, OutputFormat.BPSEQ, "4PLX", "B"));
            }
            try (InputStream is = new FileInputStream(toolFile)) {
                assertEquals(expected, unifier.process(is, OutputFormat.BPSEQ, "4PLX", "B"));
            }
            // parseLocal
            assertEquals(expectedSummary, summary(unifier.parseLocal(toolFile, ref, "B")), tool + " parseLocal auto");
            try (InputStream is = new FileInputStream(toolFile)) {
                assertEquals(expectedSummary, summary(unifier.parseLocal(is, tool, ref, "B")));
            }
            try (InputStream is = new FileInputStream(toolFile)) {
                assertEquals(expectedSummary, summary(unifier.parseLocal(is, ref, "B")));
            }
            // parse (download)
            assertEquals(expectedSummary, summary(unifier.parse(toolFile, tool, "4PLX", "B")));
            assertEquals(expectedSummary, summary(unifier.parse(toolFile, "4PLX", "B")));
            try (InputStream is = new FileInputStream(toolFile)) {
                assertEquals(expectedSummary, summary(unifier.parse(is, tool, "4PLX", "B")));
            }
            try (InputStream is = new FileInputStream(toolFile)) {
                assertEquals(expectedSummary, summary(unifier.parse(is, "4PLX", "B")));
            }
        }
        // every download left no temporary file
        assertTrue(fake.returned.stream().noneMatch(File::exists));
        assertEquals(fake.returned.size(), fake.requested.size());
    }

    // ------------------------------------------------------------------ //
    //  6. modelNumber                                                     //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("6. modelNumber: senza = con 1; 2 su un file a un modello è rifiutato dal lettore; 0 è rifiutato prima di leggere")
    void modelNumber() throws Exception {
        File tool = file(BPNET_4PLX_B);
        File ref = file(REF_4PLX);

        String withoutModel = unifier.processLocal(tool, ToolType.BPNET, OutputFormat.BPSEQ, ref, "B");
        assertEquals(withoutModel, unifier.processLocal(tool, ToolType.BPNET, OutputFormat.BPSEQ, ref, "B", 1));
        assertEquals(withoutModel, unifier.process(tool, ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "B", 1));
        assertEquals(
            summary(unifier.parseLocal(tool, ToolType.BPNET, ref, "B")),
            summary(unifier.parseLocal(tool, ToolType.BPNET, ref, "B", 1))
        );
        assertEquals(
            summary(unifier.parse(tool, ToolType.BPNET, "4PLX", "B")),
            summary(unifier.parse(tool, ToolType.BPNET, "4PLX", "B", 1))
        );

        // model 2: 4PLX has one model: the reader says so (checked: _atom_site has model number 1 only)
        IllegalArgumentException e = assertThrows(
            IllegalArgumentException.class,
            () -> unifier.processLocal(tool, ToolType.BPNET, OutputFormat.BPSEQ, ref, "B", 2)
        );
        assertTrue(e.getMessage().contains("1 model"), e.getMessage());
        FakeDownloader d = new FakeDownloader(REF_4PLX);
        RnaUnifier u = new RnaUnifier(new BpseqExporter(), d);
        assertThrows(IllegalArgumentException.class, () -> u.parse(tool, ToolType.BPNET, "4PLX", "B", 2));
        assertFalse(d.returned.get(0).exists(), "temporary file deleted after the model error");

        // model 0 (and a negative one): refused before anything is read, even a file and a reference that do not exist
        File missingTool = new File("no-tool-output.out");
        File missingRef = new File("no-reference.cif");
        assertThrows(IllegalArgumentException.class, () -> unifier.processLocal(missingTool, ToolType.BPNET, OutputFormat.BPSEQ, missingRef, "B", 0));
        assertThrows(IllegalArgumentException.class, () -> unifier.parseLocal(missingTool, missingRef, "B", -1));
        FakeDownloader never = new FakeDownloader(REF_4PLX);
        RnaUnifier v = new RnaUnifier(new BpseqExporter(), never);
        assertThrows(IllegalArgumentException.class, () -> v.process(missingTool, OutputFormat.BPSEQ, "4PLX", "B", 0));
        assertThrows(IllegalArgumentException.class, () -> v.parse(missingTool, "4PLX", "B", 0));
        assertTrue(never.requested.isEmpty(), "no download for an invalid model number");
    }

    // ------------------------------------------------------------------ //
    //  7. Validation                                                      //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("7a. Argomenti null: NullPointerException con il nome dell'argomento, prima di leggere o scaricare qualunque cosa")
    void nullArguments() {
        File tool = new File("no-tool-output.out"); // does not exist: never opened
        File ref = new File("no-reference.cif");
        InputStream stream = null;
        File nullFile = null;
        ToolType nullTool = null;
        OutputFormat nullFormat = null;
        String nullString = null;

        // process
        assertNpe("toolOutput", () -> unifier.process(nullFile, ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "B"));
        assertNpe("toolOutput", () -> unifier.process(stream, ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "B"));
        assertNpe("toolType", () -> unifier.process(tool, nullTool, OutputFormat.BPSEQ, "4PLX", "B"));
        assertNpe("format", () -> unifier.process(tool, ToolType.BPNET, nullFormat, "4PLX", "B"));
        assertNpe("format", () -> unifier.process(tool, nullFormat, "4PLX", "B"));
        assertNpe("pdbId", () -> unifier.process(tool, ToolType.BPNET, OutputFormat.BPSEQ, nullString, "B"));
        assertNpe("authChainId", () -> unifier.process(tool, ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", nullString));
        assertNpe("authChainId", () -> unifier.process(tool, OutputFormat.BPSEQ, "4PLX", nullString, 1));
        // processLocal
        assertNpe("toolOutput", () -> unifier.processLocal(nullFile, ToolType.BPNET, OutputFormat.BPSEQ, ref, "B"));
        assertNpe("toolType", () -> unifier.processLocal(tool, nullTool, OutputFormat.BPSEQ, ref, "B"));
        assertNpe("format", () -> unifier.processLocal(tool, ToolType.BPNET, nullFormat, ref, "B"));
        assertNpe("referenceFile", () -> unifier.processLocal(tool, ToolType.BPNET, OutputFormat.BPSEQ, nullFile, "B"));
        assertNpe("referenceFile", () -> unifier.processLocal(new ByteArrayInputStream(new byte[0]), OutputFormat.BPSEQ, nullFile, "B"));
        assertNpe("authChainId", () -> unifier.processLocal(tool, ToolType.BPNET, OutputFormat.BPSEQ, ref, nullString));
        // parse
        assertNpe("toolOutput", () -> unifier.parse(nullFile, ToolType.BPNET, "4PLX", "B"));
        assertNpe("toolType", () -> unifier.parse(tool, nullTool, "4PLX", "B"));
        assertNpe("pdbId", () -> unifier.parse(tool, nullString, "B"));
        assertNpe("authChainId", () -> unifier.parse(tool, "4PLX", nullString));
        // parseLocal
        assertNpe("toolOutput", () -> unifier.parseLocal(nullFile, ToolType.BPNET, ref, "B"));
        assertNpe("toolType", () -> unifier.parseLocal(tool, nullTool, ref, "B"));
        assertNpe("referenceFile", () -> unifier.parseLocal(tool, ToolType.BPNET, nullFile, "B"));
        assertNpe("authChainId", () -> unifier.parseLocal(tool, ref, nullString));

        assertTrue(fake.requested.isEmpty(), "the downloader is never called");
        // the downloader itself is not optional
        assertThrows(NullPointerException.class, () -> new RnaUnifier(new BpseqExporter(), null));
    }

    private static void assertNpe(String argument, org.junit.jupiter.api.function.Executable call) {
        NullPointerException e = assertThrows(NullPointerException.class, call);
        assertEquals(argument, e.getMessage());
    }

    @Test
    @DisplayName("7b. authChainId vuoto o blank → IllegalArgumentException; PDB ID non valido → IllegalArgumentException senza richieste di rete")
    void blankChainAndInvalidPdbId() throws Exception {
        File tool = file(BPNET_4PLX_B);
        File ref = file(REF_4PLX);
        for (String chain : List.of("", " ", "\t")) {
            assertThrows(IllegalArgumentException.class, () -> unifier.processLocal(tool, ToolType.BPNET, OutputFormat.BPSEQ, ref, chain));
            assertThrows(IllegalArgumentException.class, () -> unifier.process(tool, ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", chain));
            assertThrows(IllegalArgumentException.class, () -> unifier.parse(tool, "4PLX", chain));
        }

        RnaUnifier real = new RnaUnifier(); // the real downloader: it must not even try
        for (String bad : List.of("", "ABCDE", "4PL", "../x", " 4PLX", "4PL/")) {
            // with the fake downloader: refused by the unifier, before any call
            assertThrows(IllegalArgumentException.class, () -> unifier.process(tool, ToolType.BPNET, OutputFormat.BPSEQ, bad, "B"), "'" + bad + "'");
            assertThrows(IllegalArgumentException.class, () -> unifier.parse(tool, bad, "B"), "'" + bad + "'");
            // with the real one: refused too, and the ProxySelector (checked after every test) sees no request
            assertThrows(IllegalArgumentException.class, () -> real.process(tool, ToolType.BPNET, OutputFormat.BPSEQ, bad, "B"), "'" + bad + "'");
            assertThrows(IllegalArgumentException.class, () -> real.parse(tool, ToolType.BPNET, bad, "B"), "'" + bad + "'");
        }
        assertTrue(fake.requested.isEmpty());
    }

    // ------------------------------------------------------------------ //
    //  8. Errors are propagated                                           //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("8. Errori propagati: catena inesistente, RNApolis con lunghezza diversa, riferimento o file del tool inesistente")
    void errorsArePropagated() throws Exception {
        File ref = file(REF_4PLX);
        File bpnet = file(BPNET_4PLX_B);

        // chain not in the reference (checked on _struct_asym: polymer chains A, B, C)
        IllegalArgumentException chain = assertThrows(
            IllegalArgumentException.class,
            () -> unifier.processLocal(bpnet, ToolType.BPNET, OutputFormat.BPSEQ, ref, "Z")
        );
        assertTrue(chain.getMessage().contains("[A, B, C]"), chain.getMessage());

        // RNApolis file of chain B (73 residues) against chain A (76 modelled residues)
        File rnapolisB = file("rna-output/rnapolis/4PLX_B.3db");
        IllegalArgumentException length = assertThrows(
            IllegalArgumentException.class,
            () -> unifier.processLocal(rnapolisB, ToolType.RNAPOLIS, OutputFormat.BPSEQ, ref, "A")
        );
        assertTrue(length.getMessage().contains("73") && length.getMessage().contains("76"), length.getMessage());
        assertThrows(IllegalArgumentException.class, () -> unifier.parseLocal(rnapolisB, ToolType.RNAPOLIS, ref, "A"));
        // ... and the same with the stream and with auto-detection
        try (InputStream is = new FileInputStream(rnapolisB)) {
            assertThrows(IllegalArgumentException.class, () -> unifier.processLocal(is, OutputFormat.BPSEQ, ref, "A"));
        }

        // reference and tool output that do not exist
        assertThrows(IOException.class, () -> unifier.processLocal(bpnet, ToolType.BPNET, OutputFormat.BPSEQ, new File("no-such-reference.cif"), "B"));
        assertThrows(IOException.class, () -> unifier.processLocal(new File("no-such-tool-output.out"), ToolType.BPNET, OutputFormat.BPSEQ, ref, "B"));
        // an unknown reference type
        assertThrows(IllegalArgumentException.class, () -> unifier.processLocal(bpnet, ToolType.BPNET, OutputFormat.BPSEQ, new File("reference.txt"), "B"));
        // a tool output that is not one of the seven formats: detection fails, the parse errors are not hidden
        assertThrows(Exception.class, () -> unifier.processLocal(new ByteArrayInputStream("hello".getBytes(StandardCharsets.UTF_8)), OutputFormat.BPSEQ, ref, "B"));
    }

    // ------------------------------------------------------------------ //
    //  10. The seven tools                                                //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("10. processLocal BPSEQ con ogni tool: 4PLX_B (76 righe, 56-58 a 0) e 2K95_A (48 righe), simmetrici")
    void allTools() throws Exception {
        for (String entry : TOOL_FILES_4PLX_B) {
            String result = unifier.processLocal(file(pathOf(entry)), toolOf(entry), OutputFormat.BPSEQ, file(REF_4PLX), "B");
            int[] partner = partners(result);
            assertEquals(76, partner.length, entry);
            for (int unmodelled : List.of(56, 57, 58)) {
                assertEquals(0, partner[unmodelled - 1], entry + " row " + unmodelled);
            }
            assertSymmetric(partner);
            assertTrue(Arrays.stream(partner).anyMatch(p -> p != 0), entry);
            assertEquals(directCanonical(toolOf(entry), pathOf(entry), REF_4PLX, "B"), result, entry);
        }
        for (String entry : TOOL_FILES_2K95_A) {
            String result = unifier.processLocal(file(pathOf(entry)), toolOf(entry), OutputFormat.BPSEQ, file(REF_2K95), "A");
            int[] partner = partners(result);
            assertEquals(48, partner.length, entry);
            assertSymmetric(partner);
            // the pair 93-121 (first and 29th residue) is canonical in every tool (see ReferenceReindexerTest)
            assertEquals(29, partner[0], entry);
            assertEquals(1, partner[28], entry);
        }
    }

    // -------------------------------------------------------------------------
    // JSON with a reference has the complete residue table
    // -------------------------------------------------------------------------

    @Test
    @DisplayName("process/processLocal/parse con riferimento: il JSON ha la tabella completa 1..76 con i non modellati; RNAML invariato")
    void jsonWithReferenceHasTheCompleteTable() throws Exception {
        ObjectMapper mapper = new ObjectMapper();
        File tool = file(BPNET_4PLX_B);
        File ref = file(REF_4PLX);

        String local = unifier.processLocal(tool, ToolType.BPNET, OutputFormat.JSON, ref, "B");
        JsonNode root = mapper.readTree(local);
        assertEquals("0.4.0", root.get("schemaVersion").asText());
        assertEquals(76, root.get("residues").size());
        List<Integer> unmodelled = new ArrayList<>();
        for (JsonNode r : root.get("residues")) {
            assertEquals(r.get("position").asInt(), r.get("labelSeqId").asInt());
            if (r.get("authSeqId").isNull()) unmodelled.add(r.get("position").asInt());
        }
        // the three residues of 4PLX chain B without coordinates (script on _pdbx_poly_seq_scheme)
        assertEquals(List.of(56, 57, 58), unmodelled);
        assertEquals("B", root.get("structure").get("labelAsymId").asText());

        // the same through the download path and the fake downloader (only the execution date differs)
        JsonNode viaDownload = mapper.readTree(unifier.process(tool, ToolType.BPNET, OutputFormat.JSON, "4PLX", "B"));
        ((com.fasterxml.jackson.databind.node.ObjectNode) root.get("structure").get("provenance")).remove("executionDate");
        ((com.fasterxml.jackson.databind.node.ObjectNode) viaDownload.get("structure").get("provenance")).remove("executionDate");
        assertEquals(root, viaDownload);

        // parse / parseLocal: the enriched structure carries the table
        assertEquals(76, unifier.parseLocal(tool, ToolType.BPNET, ref, "B").getReferenceResidues().size());
        assertEquals(76, unifier.parse(tool, ToolType.BPNET, "4PLX", "B").getReferenceResidues().size());
        assertEquals(76, unifier.parse(tool, "4PLX", "B", 1).getReferenceResidues().size());

        // without a reference: the table is empty and the JSON has only the residues with interactions
        assertTrue(RnaModelEnricherHolder.noReference(tool).getReferenceResidues().isEmpty());

        // RNAML is not changed by the table: numbering-table 1..76 and no label field
        String rnaml = unifier.processLocal(tool, ToolType.BPNET, OutputFormat.RNAML, ref, "B");
        assertFalse(rnaml.contains("labelSeqId"));
        assertFalse(rnaml.contains("labelAsymId"));
        String table = rnaml.substring(rnaml.indexOf("<numbering-table"), rnaml.indexOf("</numbering-table>"));
        table = table.substring(table.indexOf('>') + 1).trim().replaceAll("\\s+", " ");
        StringBuilder expected = new StringBuilder();
        for (int i = 1; i <= 76; i++) expected.append(i > 1 ? " " : "").append(i);
        assertEquals(expected.toString(), table);
    }

    /** The structure enriched without a reference, through the old path. */
    private static final class RnaModelEnricherHolder {

        static it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure noReference(File tool) throws Exception {
            try (InputStream is = new FileInputStream(tool)) {
                return it.unicam.cs.bdslab.rna2dunifier.enrichment.RnaModelEnricher.enrich(
                    ParserFactory.getParser(ToolType.BPNET).parse(is),
                    ToolType.BPNET
                );
            }
        }
    }

    // -------------------------------------------------------------------------
    // The letter of the parent of the modified residues, end to end
    // -------------------------------------------------------------------------

    @Test
    @DisplayName("x3dna 5LZA catena a con la fixture: BPSEQ e JSON hanno la lettera del padre nei modificati, e il riallineatore non trova lettere discordanti")
    void modifiedResiduesHaveTheParentLetterEndToEnd() throws Exception {
        File tool = file("rna-output/x3dna-dssr/5LZA_a_1_dssr.json");
        File ref = file("mmcif/5LZA_chain_a_C1prime.cif");

        // The 11 rows of _pdbx_struct_mod_residue of the fixture, read from its text:
        // "<id> A <comp> <label_seq> a <comp> <auth_seq> ? <parent> 'modified residue'"
        java.util.Map<Integer, String> parents = new java.util.TreeMap<>();
        java.util.Map<Integer, String> names = new java.util.TreeMap<>();
        java.util.regex.Matcher m = Pattern.compile(
            "^\\d+\\s+A\\s+(\\S+)\\s+(\\d+)\\s+a\\s+\\S+\\s+\\d+\\s+\\S+\\s+(\\S+)\\s+'modified residue'",
            Pattern.MULTILINE
        ).matcher(raw("mmcif/5LZA_chain_a_C1prime.cif"));
        while (m.find()) {
            names.put(Integer.parseInt(m.group(2)), m.group(1));
            parents.put(Integer.parseInt(m.group(2)), m.group(3));
        }
        assertEquals(11, parents.size());
        assertEquals("U", parents.get(515)); // PSU
        assertEquals("G", parents.get(526)); // G7M
        assertEquals("A", parents.get(1518)); // MA6

        String bpseq = unifier.processLocal(tool, ToolType.X3DNA, OutputFormat.BPSEQ, ref, "a");
        List<String> rows = bpseq.lines().toList();
        assertEquals(1539, rows.size());
        JsonNode json = new ObjectMapper().readTree(unifier.processLocal(tool, ToolType.X3DNA, OutputFormat.JSON, ref, "a"));
        String jsonSequence = json.get("structure").get("sequence").asText();
        assertEquals(1539, jsonSequence.length());
        for (java.util.Map.Entry<Integer, String> e : parents.entrySet()) {
            int position = e.getKey();
            assertEquals(e.getValue(), rows.get(position - 1).split(" ")[1], "BPSEQ letter at " + position);
            assertEquals(e.getValue().charAt(0), jsonSequence.charAt(position - 1), "JSON sequence at " + position);
            // the name is the original one, and the author number is kept
            JsonNode residue = json.get("residues").get(position - 1);
            assertEquals(position, residue.get("position").asInt());
            assertEquals(names.get(position), residue.get("residueName").asText());
        }
        assertFalse(jsonSequence.contains("N"), "no modified residue is left with N in this chain");

        // The modified residues that a pair touches (x3dna names them 2MG, 5MC, PSU, ...): at least some, and every
        // pair letter agrees with the reference letter when both are A, C, G or U (what the realignment checks)
        ChainReference reference = ChainReferenceReader.read(ref, "a");
        ExtendedRNASecondaryStructure parsed;
        try (InputStream is = resourceStream("rna-output/x3dna-dssr/5LZA_a_1_dssr.json")) {
            parsed = ParserFactory.getParser(ToolType.X3DNA).parse(is);
        }
        ExtendedRNASecondaryStructure aligned = ReferenceReindexer.reindex(parsed, ToolType.X3DNA, reference);
        java.util.Set<Integer> touched = new java.util.TreeSet<>();
        int disagreements = 0;
        for (var pair : aligned.getPairs()) {
            for (int side = 1; side <= 2; side++) {
                int position = (side == 1 ? pair.getPos1() : pair.getPos2()) + 1;
                String toolLetter = side == 1 ? pair.getNucleotide1() : pair.getNucleotide2();
                char referenceLetter = reference.residueAt(position).letter();
                if (parents.containsKey(position)) touched.add(position);
                if (toolLetter != null && toolLetter.length() == 1 && "ACGU".contains(toolLetter) && "ACGU".indexOf(referenceLetter) >= 0) {
                    if (toolLetter.charAt(0) != referenceLetter) disagreements++;
                }
            }
        }
        assertEquals(0, disagreements, "the tool letter and the reference letter agree: no warning about the letters");
        assertFalse(touched.isEmpty(), "some modified residue is in a pair: " + touched);
        for (int position : touched) {
            assertNotEquals('N', reference.residueAt(position).letter());
        }
    }

    // -------------------------------------------------------------------------
    // Letters that do not agree with the reference: no output file
    // -------------------------------------------------------------------------

    @Test
    @DisplayName("SINTETICO, Barnaba 5LZA v senza la residue map: processToFile e processToFileLocal lanciano IllegalArgumentException, non creano il file e non toccano quello che c'è")
    void rejectedLettersWriteNoFile(@TempDir java.nio.file.Path directory) throws Exception {
        // Synthetic: the real compacted output without its "# residue-map" lines
        String text = raw("rna-output/barnaba/extrarnas-compact/5LZA_v_1-lower.compact.pdb.ANNOTATE.pairing.out");
        String cut = text.replaceAll("(?m)^# residue-map.*\\R", "");
        assertNotEquals(text, cut);
        File tool = Files.writeString(directory.resolve("barnaba.out"), cut).toFile();
        File ref = file("mmcif/5LZA_chain_v_C1prime.cif");
        RnaUnifier downloading = new RnaUnifier(new BpseqExporter(), new FakeDownloader("mmcif/5LZA_chain_v_C1prime.cif"));

        File missing = directory.resolve("missing.txt").toFile();
        File existing = Files.writeString(directory.resolve("existing.txt"), "previous content").toFile();
        for (OutputFormat format : OutputFormat.values()) {
            for (File out : List.of(missing, existing)) {
                IllegalArgumentException local = assertThrows(
                    IllegalArgumentException.class,
                    () -> unifier.processToFileLocal(tool, ToolType.BARNABA, out, format, ref, "v")
                );
                assertTrue(local.getMessage().contains("31 of the 61 compared residues"), local.getMessage());
                IllegalArgumentException remote = assertThrows(
                    IllegalArgumentException.class,
                    () -> downloading.processToFile(tool, ToolType.BARNABA, out, format, "5LZA", "v")
                );
                assertEquals(local.getMessage(), remote.getMessage());
            }
        }
        assertFalse(missing.exists(), "no output file is created");
        assertEquals("previous content", Files.readString(existing.toPath()));
    }
}
