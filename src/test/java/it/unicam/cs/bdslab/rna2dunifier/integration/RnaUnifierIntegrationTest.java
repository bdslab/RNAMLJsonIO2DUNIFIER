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

package it.unicam.cs.bdslab.rna2dunifier.integration;

import static org.junit.jupiter.api.Assertions.*;

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import it.unicam.cs.bdslab.rna2dunifier.OutputFormat;
import it.unicam.cs.bdslab.rna2dunifier.RnaUnifier;
import it.unicam.cs.bdslab.rna2dunifier.enrichment.RnaModelEnricher;
import it.unicam.cs.bdslab.rna2dunifier.exporter.BpseqExporter;
import it.unicam.cs.bdslab.rna2dunifier.exporter.JsonExporter;
import it.unicam.cs.bdslab.rna2dunifier.exporter.RnamlExporter;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.*;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Path;
import java.text.ParseException;
import java.util.List;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.w3c.dom.Document;
import org.xml.sax.InputSource;

/**
 * End-to-end integration tests of {@link RnaUnifier}, without a reference structure, on the real example files
 * of the seven supported tools (Barnaba, FR3D, RNAview, mc-annotate, bpnet, RNApolis and x3dna-DSSR).
 *
 * <p>They check that the complete pipeline (parse → export) produces:
 * <ul>
 *   <li>the extended BPSEQ (valid header, 14 columns per row) and the canonical BPSEQ (one row per position, 1-based
 *       indices), from a {@code File} or an {@code InputStream}, with the tool given or auto-detected, as a string
 *       or written to a file with {@code processToFile};</li>
 *   <li>a valid JSON document and a well-formed RNAML document for every tool;</li>
 *   <li>the same output as the exporters called directly, and a {@code NullPointerException} for a {@code null}
 *       format, thrown before the input is read.</li>
 * </ul>
 */
@DisplayName("RnaUnifier – end-to-end integration")
class RnaUnifierIntegrationTest {

    private RnaUnifier unifier;

    @BeforeEach
    void setUp() {
        unifier = new RnaUnifier();
    }

    // ------------------------------------------------------------------ //
    //  Utility                                                           //
    // ------------------------------------------------------------------ //

    /** Risolve un percorso di risorsa come File. */
    private File resourceFile(String path) {
        URL url = getClass().getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new RuntimeException("Invalid resource URI: " + path, e);
        }
    }

    /** Verifica che l'output extended BPSEQ abbia un'intestazione corretta. */
    private void assertValidExtendedBpseqHeader(String output) {
        String header = output.lines().findFirst().orElse("");
        assertTrue(header.startsWith("id"), "Header should start with 'Index'");
        assertTrue(header.contains("nt"), "Header should contain 'Nucleotide'");
        assertTrue(header.contains("cWW"), "Header should contain cWW");
        assertTrue(header.contains("tWW"), "Header should contain tWW");
        assertTrue(header.contains("cWH"), "Header should contain cWH");
        assertTrue(header.contains("tWH"), "Header should contain tWH");
        assertTrue(header.contains("cWS"), "Header should contain cWS");
        assertTrue(header.contains("tWS"), "Header should contain tWS");
        assertTrue(header.contains("cHH"), "Header should contain cHH");
        assertTrue(header.contains("tHH"), "Header should contain tHH");
        assertTrue(header.contains("cHS"), "Header should contain cHS");
        assertTrue(header.contains("tHS"), "Header should contain tHS");
        assertTrue(header.contains("cSS"), "Header should contain cSS");
        assertTrue(header.contains("tSS"), "Header should contain tSS");
    }

    /** Verifica che ogni riga dati abbia esattamente 14 colonne. */
    private void assertDataLinesHave14Columns(String output) {
        output
            .lines()
            .skip(1)
            .filter(l -> !l.isBlank())
            .forEach(line -> {
                String[] cols = line.split("\\s+");
                assertEquals(14, cols.length, "Every row should have 14 columns: " + line);
            });
    }

    // ------------------------------------------------------------------ //
    //  process(File, ToolType, OutputFormat) – BPSEQE                    //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("process(File, BARNABA, BPSEQE) produces valid extended BPSEQ")
    void processBarnabaExtended() throws IOException, ParseException {
        File f = resourceFile("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out");
        String result = unifier.process(f, ToolType.BARNABA, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertFalse(result.isBlank());
        assertValidExtendedBpseqHeader(result);
        assertDataLinesHave14Columns(result);
    }

    @Test
    @DisplayName("process(File, FR3D, BPSEQE) produces valid extended BPSEQ")
    void processFr3dExtended() throws IOException, ParseException {
        File f = resourceFile("rna-output/fr3d/1YMO_A_A_basepair.json");
        String result = unifier.process(f, ToolType.FR3D, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertValidExtendedBpseqHeader(result);
        assertDataLinesHave14Columns(result);
    }

    @Test
    @DisplayName("process(File, RNAVIEW, BPSEQE) produces valid extended BPSEQ")
    void processRnaviewExtended() throws IOException, ParseException {
        File f = resourceFile("rna-output/rnaview/1YMO_A.pdb.out");
        String result = unifier.process(f, ToolType.RNAVIEW, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertValidExtendedBpseqHeader(result);
    }

    @Test
    @DisplayName("process(File, MCANNOTATE, BPSEQE) produces valid extended BPSEQ")
    void processMcAnnotateExtended() throws IOException, ParseException {
        File f = resourceFile("rna-output/mc-annotate/txt/1YMO_A.txt");
        String result = unifier.process(f, ToolType.MCANNOTATE, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertValidExtendedBpseqHeader(result);
    }

    @Test
    @DisplayName("process(File, BPNET, BPSEQE) produces valid extended BPSEQ")
    void processBpnetExtended() throws IOException, ParseException {
        File f = resourceFile("rna-output/bpnet/1YMO_A.1YMO_A.out");
        String result = unifier.process(f, ToolType.BPNET, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertValidExtendedBpseqHeader(result);
    }

    @Test
    @DisplayName("process(File, RNAPOLIS, BPSEQE) produces valid extended BPSEQ")
    void processRnapolisExtended() throws IOException, ParseException {
        File f = resourceFile("rna-output/rnapolis/1YMO_A.3db");
        String result = unifier.process(f, ToolType.RNAPOLIS, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertValidExtendedBpseqHeader(result);
    }

    @Test
    @DisplayName("process(File, X3DNA, BPSEQE) produces valid extended BPSEQ")
    void processX3dnaExtended() throws IOException, ParseException {
        File f = resourceFile("rna-output/x3dna-dssr/1YMO_A_dssr.json");
        String result = unifier.process(f, ToolType.X3DNA, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertValidExtendedBpseqHeader(result);
    }

    // ------------------------------------------------------------------ //
    //  process(File, ToolType, OutputFormat) – BPSEQ                     //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("process(File, BARNABA, BPSEQ) produces canonical BPSEQ without header")
    void processBarnabaCanonical() throws IOException, ParseException {
        File f = resourceFile("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out");
        String result = unifier.process(f, ToolType.BARNABA, OutputFormat.BPSEQ);

        assertNotNull(result);
        assertFalse(result.isBlank());
        // Il canonical BPSEQ non ha un'intestazione con i tipi LW
        assertFalse(result.startsWith("Index"), "The canonical BPSEQ should not start with header");
        // Ogni riga deve avere esattamente 3 colonne
        result
            .lines()
            .filter(l -> !l.isBlank())
            .forEach(line -> {
                String[] cols = line.split(" ");
                assertEquals(3, cols.length, "Every row of canonical BPSEQ should have 3 columns: " + line);
            });
    }

    @Test
    @DisplayName("process canonical: the positions are 1-based and positive")
    void canonicalPositionsOneBased() throws IOException, ParseException {
        File f = resourceFile("rna-output/fr3d/1YMO_A_A_basepair.json");
        String result = unifier.process(f, ToolType.FR3D, OutputFormat.BPSEQ);

        result
            .lines()
            .filter(l -> !l.isBlank())
            .forEach(line -> {
                String[] cols = line.split(" ");
                int idx = Integer.parseInt(cols[0]);
                int partner = Integer.parseInt(cols[2]);
                assertTrue(idx >= 1, "Index should be >= 1: " + line);
                // 0 = unpaired nucleotide (one row per position)
                assertTrue(partner >= 0, "Partner should be >= 0: " + line);
            });
    }

    // ------------------------------------------------------------------ //
    //  process(File, OutputFormat) – auto-detect                         //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("process(File, BPSEQE) with auto-detect on file RNAview")
    void processAutoDetectRnaview() throws IOException, ParseException {
        File f = resourceFile("rna-output/rnaview/1YMO_A.pdb.out");
        String result = unifier.process(f, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertValidExtendedBpseqHeader(result);
    }

    @Test
    @DisplayName("process(File, BPSEQE) with auto-detect on file FR3D JSON")
    void processAutoDetectFr3d() throws IOException, ParseException {
        File f = resourceFile("rna-output/fr3d/1YMO_A_A_basepair.json");
        String result = unifier.process(f, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertValidExtendedBpseqHeader(result);
    }

    @Test
    @DisplayName("process(File, BPSEQE) with auto-detect on file X3DNA JSON")
    void processAutoDetectX3dna() throws IOException, ParseException {
        File f = resourceFile("rna-output/x3dna-dssr/1YMO_A_dssr.json");
        String result = unifier.process(f, OutputFormat.BPSEQE);

        assertNotNull(result);
        assertValidExtendedBpseqHeader(result);
    }

    // ------------------------------------------------------------------ //
    //  processToFile                                                     //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("processToFile writes the output to the destination file")
    void processToFileWritesOutput(@TempDir Path tempDir) throws IOException, ParseException {
        File input = resourceFile("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out");
        File output = tempDir.resolve("output.ebpseq").toFile();

        unifier.processToFile(input, ToolType.BARNABA, output, OutputFormat.BPSEQE);

        assertTrue(output.exists(), "The output file should be created");
        assertTrue(output.length() > 0, "The output file should not be empty");
    }

    @Test
    @DisplayName("processToFile: the file content is the same as process()")
    void processToFileContentMatchesProcess(@TempDir Path tempDir) throws IOException, ParseException {
        File input = resourceFile("rna-output/fr3d/1YMO_A_A_basepair.json");
        File output = tempDir.resolve("out.ebpseq").toFile();

        String direct = unifier.process(input, ToolType.FR3D, OutputFormat.BPSEQE);
        unifier.processToFile(input, ToolType.FR3D, output, OutputFormat.BPSEQE);
        String fromFile = new String(java.nio.file.Files.readAllBytes(output.toPath()), StandardCharsets.UTF_8);

        assertEquals(direct, fromFile, "The written content on the file should be the same of the direct output");
    }

    @Test
    @DisplayName("processToFile with auto-detect creates the file correctly")
    void processToFileAutoDetect(@TempDir Path tempDir) throws IOException, ParseException {
        File input = resourceFile("rna-output/rnaview/1YMO_A.pdb.out");
        File output = tempDir.resolve("auto.ebpseq").toFile();

        unifier.processToFile(input, output, OutputFormat.BPSEQE);

        assertTrue(output.exists());
        String content = new String(java.nio.file.Files.readAllBytes(output.toPath()), StandardCharsets.UTF_8);
        assertValidExtendedBpseqHeader(content);
    }

    // ------------------------------------------------------------------ //
    //  process(InputStream, ToolType, OutputFormat)                       //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("process(InputStream, BARNABA, BPSEQE) produces valid BPSEQ")
    void processInputStream() throws IOException, ParseException {
        try (
            InputStream is = getClass()
                .getClassLoader()
                .getResourceAsStream("rna-output/barnaba/2K95_A.pdb.ANNOTATE.pairing.out")
        ) {
            assertNotNull(is);
            String result = unifier.process(is, ToolType.BARNABA, OutputFormat.BPSEQE);
            assertNotNull(result);
            assertValidExtendedBpseqHeader(result);
        }
    }

    @Test
    @DisplayName("process canonical (Barnaba 1YMO_A): one row per position, consecutive indices, partner 0 for unpaired")
    void canonicalHasOneRowPerPosition() throws IOException, ParseException {
        File f = resourceFile("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out");
        List<String> rows = unifier.process(f, ToolType.BARNABA, OutputFormat.BPSEQ).lines().filter(l -> !l.isBlank()).toList();
        // The extended output has a header and one row per position: its data rows give the sequence length.
        long sequenceLength = unifier.process(f, ToolType.BARNABA, OutputFormat.BPSEQE).lines().filter(l -> !l.isBlank()).count() - 1;

        assertEquals(47, sequenceLength);
        assertEquals(sequenceLength, rows.size());
        int unpaired = 0;
        for (int i = 0; i < rows.size(); i++) {
            String[] cols = rows.get(i).split(" ");
            assertEquals(3, cols.length, rows.get(i));
            assertEquals(i + 1, Integer.parseInt(cols[0]), "indices must be consecutive from 1");
            int partner = Integer.parseInt(cols[2]);
            assertTrue(partner >= 0 && partner <= sequenceLength, "partner out of range: " + rows.get(i));
            if (partner == 0) unpaired++;
        }
        // Before the change only the 30 positions in a canonical pair had a row; the other 17 now have partner 0.
        assertEquals(17, unpaired);
    }

    // ------------------------------------------------------------------ //
    //  Invariant: extended contains more information than canonical     //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("Extended output contains more rows/characters than the canonical output")
    void extendedLongerThanCanonical() throws IOException, ParseException {
        File f = resourceFile("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out");
        String extended = unifier.process(f, ToolType.BARNABA, OutputFormat.BPSEQE);
        String canonical = unifier.process(f, ToolType.BARNABA, OutputFormat.BPSEQ);

        assertTrue(
            extended.length() > canonical.length(),
            "Extended output should be more long than the canonical output"
        );
    }

    // ------------------------------------------------------------------ //
    //  OutputFormat JSON / RNAML                                         //
    // ------------------------------------------------------------------ //

    /** One real fixture per tool, the same ones used by the tests above. */
    private static final String[][] FIXTURES = {
        { "BARNABA", "rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out" },
        { "FR3D", "rna-output/fr3d/1YMO_A_A_basepair.json" },
        { "RNAVIEW", "rna-output/rnaview/1YMO_A.pdb.out" },
        { "MCANNOTATE", "rna-output/mc-annotate/txt/1YMO_A.txt" },
        { "BPNET", "rna-output/bpnet/1YMO_A.1YMO_A.out" },
        { "RNAPOLIS", "rna-output/rnapolis/1YMO_A.3db" },
        { "X3DNA", "rna-output/x3dna-dssr/1YMO_A_dssr.json" },
    };

    /** Fixtures whose tool the auto-detection recognises (the ones used by the auto-detect tests above). */
    private static final String[][] AUTO_DETECTABLE = {
        { "RNAVIEW", "rna-output/rnaview/1YMO_A.pdb.out" },
        { "FR3D", "rna-output/fr3d/1YMO_A_A_basepair.json" },
        { "X3DNA", "rna-output/x3dna-dssr/1YMO_A_dssr.json" },
    };

    private InputStream resourceStream(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    /** Valid JSON with the top-level keys of the current schema (see JsonExporterTest) and some residues. */
    private void assertValidJson(String json) throws IOException {
        assertNotNull(json);
        JsonNode root = new ObjectMapper().readTree(json);
        assertEquals(JsonExporter.SCHEMA_VERSION, root.get("schemaVersion").asText());
        for (String key : new String[] { "schemaVersion", "structure", "residues", "basePairs", "stackings", "baseTriples" }) {
            assertTrue(root.has(key), "Missing top-level key: " + key);
        }
        assertTrue(root.get("residues").isArray());
        assertFalse(root.get("residues").isEmpty(), "residues should not be empty");
    }

    /** Well-formed XML (same parser setup as RnamlExporterWellFormednessTest) whose root element is rnaml. */
    private void assertWellFormedRnaml(String xml) throws Exception {
        assertNotNull(xml);
        DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
        factory.setFeature("http://apache.org/xml/features/nonvalidating/load-external-dtd", false);
        DocumentBuilder builder = factory.newDocumentBuilder();
        builder.setEntityResolver((publicId, systemId) -> new InputSource(new StringReader("")));
        Document doc = builder.parse(new ByteArrayInputStream(xml.getBytes(StandardCharsets.UTF_8)));
        assertEquals("rnaml", doc.getDocumentElement().getTagName());
        assertTrue(doc.getElementsByTagName("molecule").getLength() >= 1, "rnaml should contain a molecule");
    }

    /** The only time-dependent field of the JSON document is structure.provenance.executionDate. */
    private String neutralizeJsonDate(String json) {
        String result = json.replaceAll("\"executionDate\"\\s*:\\s*\"[^\"]*\"", "\"executionDate\": \"<date>\"");
        assertTrue(result.contains("\"executionDate\": \"<date>\""), "executionDate not found in the JSON");
        return result;
    }

    /** The only time-dependent part of the RNAML document is the <date> element (day, month, year). */
    private String neutralizeRnamlDate(String xml) {
        String result = xml.replaceAll("(?s)<date>.*?</date>", "<date>DATE</date>");
        assertTrue(result.contains("<date>DATE</date>"), "<date> not found in the RNAML");
        return result;
    }

    @Test
    @DisplayName("process(File, ToolType, JSON) gives valid JSON for every tool")
    void processJsonAllTools() throws Exception {
        for (String[] fx : FIXTURES) {
            String json = unifier.process(resourceFile(fx[1]), ToolType.valueOf(fx[0]), OutputFormat.JSON);
            assertValidJson(json);
        }
    }

    @Test
    @DisplayName("process(File, ToolType, RNAML) gives well-formed RNAML for every tool")
    void processRnamlAllTools() throws Exception {
        for (String[] fx : FIXTURES) {
            String xml = unifier.process(resourceFile(fx[1]), ToolType.valueOf(fx[0]), OutputFormat.RNAML);
            assertWellFormedRnaml(xml);
        }
    }

    @Test
    @DisplayName("process(File, JSON / RNAML) with auto-detect")
    void processFileAutoDetectJsonAndRnaml() throws Exception {
        for (String[] fx : AUTO_DETECTABLE) {
            File f = resourceFile(fx[1]);
            assertValidJson(unifier.process(f, OutputFormat.JSON));
            assertWellFormedRnaml(unifier.process(f, OutputFormat.RNAML));
        }
    }

    @Test
    @DisplayName("process(InputStream, ToolType, JSON / RNAML)")
    void processInputStreamWithToolTypeJsonAndRnaml() throws Exception {
        for (String[] fx : FIXTURES) {
            try (InputStream is = resourceStream(fx[1])) {
                assertValidJson(unifier.process(is, ToolType.valueOf(fx[0]), OutputFormat.JSON));
            }
            try (InputStream is = resourceStream(fx[1])) {
                assertWellFormedRnaml(unifier.process(is, ToolType.valueOf(fx[0]), OutputFormat.RNAML));
            }
        }
    }

    @Test
    @DisplayName("process(InputStream, JSON / RNAML) with auto-detect")
    void processInputStreamAutoDetectJsonAndRnaml() throws Exception {
        for (String[] fx : AUTO_DETECTABLE) {
            try (InputStream is = resourceStream(fx[1])) {
                assertValidJson(unifier.process(is, OutputFormat.JSON));
            }
            try (InputStream is = resourceStream(fx[1])) {
                assertWellFormedRnaml(unifier.process(is, OutputFormat.RNAML));
            }
        }
    }

    @Test
    @DisplayName("processToFile(File, ToolType, File, JSON / RNAML) writes a valid document")
    void processToFileWithToolTypeJsonAndRnaml(@TempDir Path tempDir) throws Exception {
        File input = resourceFile("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out");
        File jsonOut = tempDir.resolve("out.json").toFile();
        File rnamlOut = tempDir.resolve("out.rnaml").toFile();

        unifier.processToFile(input, ToolType.BARNABA, jsonOut, OutputFormat.JSON);
        unifier.processToFile(input, ToolType.BARNABA, rnamlOut, OutputFormat.RNAML);

        assertValidJson(new String(java.nio.file.Files.readAllBytes(jsonOut.toPath()), StandardCharsets.UTF_8));
        assertWellFormedRnaml(new String(java.nio.file.Files.readAllBytes(rnamlOut.toPath()), StandardCharsets.UTF_8));
    }

    @Test
    @DisplayName("processToFile(File, File, JSON / RNAML) with auto-detect writes a valid document")
    void processToFileAutoDetectJsonAndRnaml(@TempDir Path tempDir) throws Exception {
        File input = resourceFile("rna-output/fr3d/1YMO_A_A_basepair.json");
        File jsonOut = tempDir.resolve("auto.json").toFile();
        File rnamlOut = tempDir.resolve("auto.rnaml").toFile();

        unifier.processToFile(input, jsonOut, OutputFormat.JSON);
        unifier.processToFile(input, rnamlOut, OutputFormat.RNAML);

        assertValidJson(new String(java.nio.file.Files.readAllBytes(jsonOut.toPath()), StandardCharsets.UTF_8));
        assertWellFormedRnaml(new String(java.nio.file.Files.readAllBytes(rnamlOut.toPath()), StandardCharsets.UTF_8));
    }

    private ExtendedRNASecondaryStructure parseDirectly(String[] fixture) throws Exception {
        try (InputStream is = resourceStream(fixture[1])) {
            return ParserFactory.getParser(ToolType.valueOf(fixture[0])).parse(is);
        }
    }

    @Test
    @DisplayName("BPSEQ and BPSEQE from the facade equal BpseqExporter called directly (every tool)")
    void bpseqOutputsEqualDirectExporter() throws Exception {
        BpseqExporter direct = new BpseqExporter();
        for (String[] fx : FIXTURES) {
            ExtendedRNASecondaryStructure structure = parseDirectly(fx);
            File f = resourceFile(fx[1]);
            ToolType tool = ToolType.valueOf(fx[0]);
            assertEquals(direct.printCanonicalBPSEQ(structure), unifier.process(f, tool, OutputFormat.BPSEQ), fx[0] + " BPSEQ");
            assertEquals(direct.printExtendedBPSEQ(structure), unifier.process(f, tool, OutputFormat.BPSEQE), fx[0] + " BPSEQE");
        }
    }

    @Test
    @DisplayName("JSON from the facade equals JsonExporter on the enriched structure (execution date neutralised)")
    void jsonOutputEqualsDirectExporter() throws Exception {
        JsonExporter direct = new JsonExporter();
        for (String[] fx : FIXTURES) {
            ToolType tool = ToolType.valueOf(fx[0]);
            String expected = direct.export(RnaModelEnricher.enrich(parseDirectly(fx), tool, "2026-01-01T00:00:00Z"));
            String actual = unifier.process(resourceFile(fx[1]), tool, OutputFormat.JSON);
            assertEquals(neutralizeJsonDate(expected), neutralizeJsonDate(actual), fx[0] + " JSON");
        }
    }

    @Test
    @DisplayName("RNAML from the facade equals RnamlExporter on the enriched structure (date element neutralised)")
    void rnamlOutputEqualsDirectExporter() throws Exception {
        RnamlExporter direct = new RnamlExporter();
        for (String[] fx : FIXTURES) {
            ToolType tool = ToolType.valueOf(fx[0]);
            String expected = direct.export(RnaModelEnricher.enrich(parseDirectly(fx), tool, "2026-01-01T00:00:00Z"));
            String actual = unifier.process(resourceFile(fx[1]), tool, OutputFormat.RNAML);
            assertEquals(neutralizeRnamlDate(expected), neutralizeRnamlDate(actual), fx[0] + " RNAML");
        }
    }

    @Test
    @DisplayName("format == null throws NullPointerException on all six methods, before the input is read")
    void nullFormatThrowsNullPointerException(@TempDir Path tempDir) {
        // A file that does not exist and a stream that fails when read: if the input were
        // touched first, the exception would be an IOException instead of the NullPointerException.
        File missing = tempDir.resolve("does-not-exist.out").toFile();
        File output = tempDir.resolve("never-written.txt").toFile();
        InputStream failing = new InputStream() {
            @Override
            public int read() throws IOException {
                throw new IOException("the stream must not be read");
            }
        };

        assertEquals("format", assertThrows(NullPointerException.class, () -> unifier.process(missing, ToolType.BARNABA, null)).getMessage());
        assertEquals("format", assertThrows(NullPointerException.class, () -> unifier.process(missing, (OutputFormat) null)).getMessage());
        assertEquals("format", assertThrows(NullPointerException.class, () -> unifier.process(failing, ToolType.BARNABA, null)).getMessage());
        assertEquals("format", assertThrows(NullPointerException.class, () -> unifier.process(failing, (OutputFormat) null)).getMessage());
        assertEquals(
            "format",
            assertThrows(NullPointerException.class, () -> unifier.processToFile(missing, ToolType.BARNABA, output, null)).getMessage()
        );
        assertEquals("format", assertThrows(NullPointerException.class, () -> unifier.processToFile(missing, output, null)).getMessage());
        assertFalse(output.exists(), "nothing should be written when format is null");
    }
}
