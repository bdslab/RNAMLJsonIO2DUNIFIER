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
import com.fasterxml.jackson.databind.node.ObjectNode;
import it.unicam.cs.bdslab.rna2dunifier.OutputFormat;
import it.unicam.cs.bdslab.rna2dunifier.RnaUnifier;
import it.unicam.cs.bdslab.rna2dunifier.exporter.BpseqExporter;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.reference.CifDownloader;
import java.io.ByteArrayInputStream;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.net.Proxy;
import java.net.ProxySelector;
import java.net.SocketAddress;
import java.net.URI;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.concurrent.CopyOnWriteArrayList;
import java.util.stream.Stream;
import javax.xml.parsers.DocumentBuilder;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.EnumSource;
import org.junit.jupiter.params.provider.MethodSource;
import org.xml.sax.InputSource;

/**
 * The methods {@code processToFile} and {@code processToFileLocal} of {@link RnaUnifier} that align the tool output
 * to a reference: eight methods, with a PDB ID (the mmCIF file is downloaded) or with a local reference file, with the
 * tool given or detected, with the model of the reference given or not.
 *
 * <p>Every method must give in the output file the string that the corresponding {@code process} or
 * {@code processLocal} returns, and nothing when that call fails. The files of the tests are the ones already in the
 * repository: the output of bpnet for 4PLX chain B with {@code 4PLX.cif}, and for 2K95 chain A with
 * {@code 2K95_models1-2.cif}. The BPSEQ and the extended BPSEQ are also compared with the files of Extrarnas, which the
 * library never reads, read here with CRLF turned into LF. The methods with a PDB ID use a downloader that copies a
 * fixture, and a {@link ProxySelector} records every network access attempt: none is allowed.
 *
 * <p>The execution date written in the JSON and the RNAML documents is the moment of the call, so the date is the only
 * thing taken out when a document is compared with the one that {@code process} returns.
 */
@DisplayName("RnaUnifier – processToFile e processToFileLocal con riferimento")
class RnaUnifierProcessToFileReferenceTest {

    private static final String REF_4PLX = "mmcif/4PLX.cif";
    private static final String REF_2K95 = "mmcif/2K95_models1-2.cif";
    private static final String BPNET_4PLX_B = "rna-output/bpnet/4PLX_B.4PLX_B.out";
    private static final String BPNET_2K95_A = "rna-output/bpnet/2K95_A.2K95_A.out";

    @TempDir
    Path dir;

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

    // ------------------------------------------------------------------ //
    //  The eight methods                                                  //
    // ------------------------------------------------------------------ //

    /** What a call needs; a field that a method does not take is ignored by it. */
    private record Args(
        File tool,
        ToolType type,
        File out,
        OutputFormat format,
        File reference,
        String pdbId,
        String chain,
        int model
    ) {
        Args with(File newTool, File newReference, String newChain, int newModel) {
            return new Args(newTool, type, out, format, newReference, pdbId, newChain, newModel);
        }
    }

    private interface Write {
        void run(RnaUnifier u, Args a) throws Exception;
    }

    private interface Produce {
        String run(RnaUnifier u, Args a) throws Exception;
    }

    /** One of the eight methods, with the method it must agree with. */
    private enum Variant {
        PDB_TYPED(
            true,
            true,
            false,
            (u, a) -> u.processToFile(a.tool(), a.type(), a.out(), a.format(), a.pdbId(), a.chain()),
            (u, a) -> u.process(a.tool(), a.type(), a.format(), a.pdbId(), a.chain())
        ),
        PDB_TYPED_MODEL(
            true,
            true,
            true,
            (u, a) -> u.processToFile(a.tool(), a.type(), a.out(), a.format(), a.pdbId(), a.chain(), a.model()),
            (u, a) -> u.process(a.tool(), a.type(), a.format(), a.pdbId(), a.chain(), a.model())
        ),
        PDB_DETECTED(
            true,
            false,
            false,
            (u, a) -> u.processToFile(a.tool(), a.out(), a.format(), a.pdbId(), a.chain()),
            (u, a) -> u.process(a.tool(), a.format(), a.pdbId(), a.chain())
        ),
        PDB_DETECTED_MODEL(
            true,
            false,
            true,
            (u, a) -> u.processToFile(a.tool(), a.out(), a.format(), a.pdbId(), a.chain(), a.model()),
            (u, a) -> u.process(a.tool(), a.format(), a.pdbId(), a.chain(), a.model())
        ),
        LOCAL_TYPED(
            false,
            true,
            false,
            (u, a) -> u.processToFileLocal(a.tool(), a.type(), a.out(), a.format(), a.reference(), a.chain()),
            (u, a) -> u.processLocal(a.tool(), a.type(), a.format(), a.reference(), a.chain())
        ),
        LOCAL_TYPED_MODEL(
            false,
            true,
            true,
            (u, a) -> u.processToFileLocal(a.tool(), a.type(), a.out(), a.format(), a.reference(), a.chain(), a.model()),
            (u, a) -> u.processLocal(a.tool(), a.type(), a.format(), a.reference(), a.chain(), a.model())
        ),
        LOCAL_DETECTED(
            false,
            false,
            false,
            (u, a) -> u.processToFileLocal(a.tool(), a.out(), a.format(), a.reference(), a.chain()),
            (u, a) -> u.processLocal(a.tool(), a.format(), a.reference(), a.chain())
        ),
        LOCAL_DETECTED_MODEL(
            false,
            false,
            true,
            (u, a) -> u.processToFileLocal(a.tool(), a.out(), a.format(), a.reference(), a.chain(), a.model()),
            (u, a) -> u.processLocal(a.tool(), a.format(), a.reference(), a.chain(), a.model())
        );

        final boolean pdbId;
        final boolean typed;
        final boolean withModel;
        final Write write;
        final Produce produce;

        Variant(boolean pdbId, boolean typed, boolean withModel, Write write, Produce produce) {
            this.pdbId = pdbId;
            this.typed = typed;
            this.withModel = withModel;
            this.write = write;
            this.produce = produce;
        }
    }

    /** The unifier for a variant: the methods with a PDB ID get a downloader that never uses the network. */
    private static RnaUnifier unifier(Variant v, FakeDownloader fake) {
        return v.pdbId ? new RnaUnifier(new BpseqExporter(), fake) : new RnaUnifier();
    }

    private Args args(Variant v, OutputFormat format) {
        return new Args(file(BPNET_4PLX_B), ToolType.BPNET, dir.resolve("out.txt").toFile(), format, file(REF_4PLX), "4PLX", "B", 1);
    }

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static InputStream resourceStream(String path) {
        InputStream is = RnaUnifierProcessToFileReferenceTest.class.getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private static File file(String path) {
        URL url = RnaUnifierProcessToFileReferenceTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    /** A file of the repository, read with CRLF turned into LF (the working copy on Windows can convert it). */
    private static String reference(String path) throws IOException {
        try (InputStream is = resourceStream(path)) {
            return new String(is.readAllBytes(), StandardCharsets.UTF_8).replace("\r\n", "\n");
        }
    }

    /** A file written by a method, read as it is. */
    private static String written(File out) throws IOException {
        return new String(Files.readAllBytes(out.toPath()), StandardCharsets.UTF_8);
    }

    /** The document without the moment of the execution, the only thing that two calls do not share. */
    private static String withoutExecutionDate(OutputFormat format, String document) throws IOException {
        return switch (format) {
            case JSON -> {
                JsonNode root = new ObjectMapper().readTree(document);
                ((ObjectNode) root.get("structure").get("provenance")).remove("executionDate");
                yield root.toString();
            }
            case RNAML -> document.replaceAll("(?s)<date>.*?</date>", "<date/>");
            default -> document;
        };
    }

    private static Stream<Arguments> formatsWithExtrarnasFile() {
        return Stream.of(
            Arguments.of(OutputFormat.BPSEQ, "extrarnas-reference/4PLX_B_1_BPNET.bpseq.txt"),
            Arguments.of(OutputFormat.BPSEQE, "extrarnas-reference/4PLX_B_1_BPNET.bpseqe.txt")
        );
    }

    // ------------------------------------------------------------------ //
    //  1-2. Local reference, BPSEQ and extended BPSEQ                     //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("formatsWithExtrarnasFile")
    @DisplayName("processToFileLocal with the tool type writes what processLocal returns, and the text of Extrarnas")
    void localWithToolTypeMatchesProcessLocalAndExtrarnas(OutputFormat format, String extrarnas) throws Exception {
        Args a = args(Variant.LOCAL_TYPED, format);
        RnaUnifier unifier = new RnaUnifier();

        unifier.processToFileLocal(a.tool(), a.type(), a.out(), a.format(), a.reference(), a.chain());

        assertEquals(unifier.processLocal(a.tool(), a.type(), a.format(), a.reference(), a.chain()), written(a.out()));
        assertEquals(reference(extrarnas), written(a.out()));
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("formatsWithExtrarnasFile")
    @DisplayName("processToFileLocal with the tool detected writes the same text")
    void localDetectedMatchesProcessLocalAndExtrarnas(OutputFormat format, String extrarnas) throws Exception {
        Args a = args(Variant.LOCAL_DETECTED, format);
        RnaUnifier unifier = new RnaUnifier();

        unifier.processToFileLocal(a.tool(), a.out(), a.format(), a.reference(), a.chain());

        assertEquals(unifier.processLocal(a.tool(), a.format(), a.reference(), a.chain()), written(a.out()));
        assertEquals(reference(extrarnas), written(a.out()));
    }

    // ------------------------------------------------------------------ //
    //  3. PDB ID                                                          //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @EnumSource(value = Variant.class, names = { "PDB_TYPED", "PDB_DETECTED" })
    @DisplayName("processToFile with a PDB ID writes what process returns; one download of 4PLX, temporary file deleted")
    void pdbIdMatchesProcessAndDownloadsOnce(Variant v) throws Exception {
        Args a = args(v, OutputFormat.BPSEQ);
        FakeDownloader fake = new FakeDownloader(REF_4PLX);
        FakeDownloader other = new FakeDownloader(REF_4PLX);

        v.write.run(unifier(v, fake), a);
        String expected = v.produce.run(unifier(v, other), a);

        assertEquals(expected, written(a.out()));
        assertEquals(reference("extrarnas-reference/4PLX_B_1_BPNET.bpseq.txt"), written(a.out()));
        assertEquals(List.of("4PLX"), fake.requested, "one call, with the PDB ID given");
        assertEquals(1, fake.returned.size());
        assertFalse(fake.returned.get(0).exists(), "the temporary file is deleted after use");
    }

    // ------------------------------------------------------------------ //
    //  4. The four formats                                                //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @EnumSource(OutputFormat.class)
    @DisplayName("every output format is written as processLocal returns it; the JSON and the RNAML are well formed")
    void fourFormats(OutputFormat format) throws Exception {
        Args a = args(Variant.LOCAL_TYPED, format);
        RnaUnifier unifier = new RnaUnifier();

        unifier.processToFileLocal(a.tool(), a.type(), a.out(), a.format(), a.reference(), a.chain());

        String text = written(a.out());
        String expected = unifier.processLocal(a.tool(), a.type(), a.format(), a.reference(), a.chain());
        assertEquals(withoutExecutionDate(format, expected), withoutExecutionDate(format, text));
        switch (format) {
            case BPSEQ -> assertEquals(76, text.lines().count());
            case BPSEQE -> assertEquals(77, text.lines().count());
            case JSON -> {
                JsonNode root = new ObjectMapper().readTree(text);
                assertEquals(76, root.get("residues").size());
                assertFalse(root.get("basePairs").isEmpty());
            }
            case RNAML -> {
                DocumentBuilderFactory factory = DocumentBuilderFactory.newInstance();
                factory.setFeature("http://apache.org/xml/features/nonvalidating/load-external-dtd", false);
                DocumentBuilder builder = factory.newDocumentBuilder();
                builder.setEntityResolver((publicId, systemId) -> new InputSource(new java.io.StringReader("")));
                assertEquals(
                    "rnaml",
                    builder.parse(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8))).getDocumentElement().getTagName()
                );
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  5. modelNumber                                                     //
    // ------------------------------------------------------------------ //

    private static Stream<Arguments> localModels() {
        return Stream.of(Variant.LOCAL_TYPED_MODEL, Variant.LOCAL_DETECTED_MODEL).flatMap(v ->
            Stream.of(1, 2).map(model -> Arguments.of(v, model))
        );
    }

    @ParameterizedTest(name = "{0}, model {1}")
    @MethodSource("localModels")
    @DisplayName("processToFileLocal with a modelNumber: the file is what processLocal returns and structure.modelId is the model")
    void localModelNumber(Variant v, int model) throws Exception {
        // 2K95 has two models in the fixture, with the same residues: only the model number tells them apart
        Args a = args(v, OutputFormat.JSON).with(file(BPNET_2K95_A), file(REF_2K95), "A", model);
        RnaUnifier unifier = new RnaUnifier();

        v.write.run(unifier, a);

        String text = written(a.out());
        assertEquals(withoutExecutionDate(OutputFormat.JSON, v.produce.run(unifier, a)), withoutExecutionDate(OutputFormat.JSON, text));
        assertEquals(model, new ObjectMapper().readTree(text).get("structure").get("modelId").asInt());
    }

    @ParameterizedTest(name = "{0}")
    @EnumSource(value = Variant.class, names = { "PDB_TYPED_MODEL", "PDB_DETECTED_MODEL" })
    @DisplayName("processToFile with a PDB ID and model 2 of the reference: structure.modelId is 2")
    void pdbIdModelNumber(Variant v) throws Exception {
        Args a = new Args(file(BPNET_2K95_A), ToolType.BPNET, dir.resolve("out.txt").toFile(), OutputFormat.JSON, null, "2K95", "A", 2);
        FakeDownloader fake = new FakeDownloader(REF_2K95);
        FakeDownloader other = new FakeDownloader(REF_2K95);

        v.write.run(unifier(v, fake), a);

        String text = written(a.out());
        assertEquals(withoutExecutionDate(OutputFormat.JSON, v.produce.run(unifier(v, other), a)), withoutExecutionDate(OutputFormat.JSON, text));
        assertEquals(2, new ObjectMapper().readTree(text).get("structure").get("modelId").asInt());
        assertEquals(List.of("2K95"), fake.requested);
        assertFalse(fake.returned.get(0).exists());
    }

    @ParameterizedTest(name = "{0}")
    @EnumSource(value = Variant.class, names = { "PDB_TYPED", "PDB_DETECTED" })
    @DisplayName("processToFile with a PDB ID: model 1 given is the same as the model omitted")
    void pdbIdExplicitModelOneIsTheDefault(Variant v) throws Exception {
        Variant withModel = v == Variant.PDB_TYPED ? Variant.PDB_TYPED_MODEL : Variant.PDB_DETECTED_MODEL;
        Args a = args(v, OutputFormat.BPSEQ);
        Args b = new Args(a.tool(), a.type(), dir.resolve("with-model.txt").toFile(), a.format(), a.reference(), a.pdbId(), a.chain(), 1);

        v.write.run(unifier(v, new FakeDownloader(REF_4PLX)), a);
        withModel.write.run(unifier(withModel, new FakeDownloader(REF_4PLX)), b);

        assertEquals(written(a.out()), written(b.out()));
        assertEquals(76, written(a.out()).lines().count());
    }

    // ------------------------------------------------------------------ //
    //  6. Null arguments                                                  //
    // ------------------------------------------------------------------ //

    private static void assertNpe(String argument, Variant v, Args a, FakeDownloader fake) throws IOException {
        NullPointerException e = assertThrows(NullPointerException.class, () -> v.write.run(unifier(v, fake), a), argument);
        assertEquals(argument, e.getMessage());
        assertFalse(a.out() != null && a.out().exists(), "no output file for a null " + argument);
        assertTrue(fake.requested.isEmpty(), "nothing is downloaded for a null " + argument);
    }

    @ParameterizedTest(name = "{0}")
    @EnumSource(Variant.class)
    @DisplayName("a null argument gives a NullPointerException with its name, before anything is read or downloaded, and no file")
    void nullArguments(Variant v) throws Exception {
        FakeDownloader fake = new FakeDownloader(REF_4PLX);
        Args base = args(v, OutputFormat.BPSEQ);

        assertNpe("toolOutput", v, new Args(null, base.type(), base.out(), base.format(), base.reference(), base.pdbId(), base.chain(), 1), fake);
        if (v.typed) {
            assertNpe("toolType", v, new Args(base.tool(), null, base.out(), base.format(), base.reference(), base.pdbId(), base.chain(), 1), fake);
        }
        assertNpe("outputFile", v, new Args(base.tool(), base.type(), null, base.format(), base.reference(), base.pdbId(), base.chain(), 1), fake);
        assertNpe("format", v, new Args(base.tool(), base.type(), base.out(), null, base.reference(), base.pdbId(), base.chain(), 1), fake);
        if (v.pdbId) {
            assertNpe("pdbId", v, new Args(base.tool(), base.type(), base.out(), base.format(), base.reference(), null, base.chain(), 1), fake);
        } else {
            assertNpe("referenceFile", v, new Args(base.tool(), base.type(), base.out(), base.format(), null, base.pdbId(), base.chain(), 1), fake);
        }
        assertNpe("authChainId", v, new Args(base.tool(), base.type(), base.out(), base.format(), base.reference(), base.pdbId(), null, 1), fake);

        if (!v.pdbId) {
            // the check comes before any reading: a null format with a tool output and a reference that do not exist
            // is a NullPointerException, not an IOException
            Args missing = new Args(
                dir.resolve("no-tool-output.out").toFile(),
                base.type(),
                base.out(),
                null,
                dir.resolve("no-reference.cif").toFile(),
                null,
                "B",
                1
            );
            assertNpe("format", v, missing, fake);
        }
    }

    // ------------------------------------------------------------------ //
    //  7-8. Failures and overwriting                                      //
    // ------------------------------------------------------------------ //

    private enum Failure {
        MISSING_REFERENCE,
        WRONG_CHAIN,
        MODEL_ZERO,
        INVALID_TOOL_OUTPUT
    }

    private static Stream<Arguments> failures() {
        List<Arguments> list = new ArrayList<>();
        for (Variant v : Variant.values()) {
            for (Failure f : Failure.values()) {
                if (f == Failure.MISSING_REFERENCE && v.pdbId) continue; // a PDB ID has no file of its own
                if (f == Failure.MODEL_ZERO && !v.withModel) continue; // the model cannot be given
                list.add(Arguments.of(v, f));
            }
        }
        return list.stream();
    }

    private static String withoutTemporaryName(String message) {
        return message == null ? null : message.replaceAll("fake-download-\\d+", "fake-download");
    }

    private Args failingArgs(Variant v, Failure f) throws IOException {
        Args a = args(v, OutputFormat.BPSEQ);
        return switch (f) {
            case MISSING_REFERENCE -> a.with(a.tool(), dir.resolve("no-such-reference.cif").toFile(), a.chain(), 1);
            case WRONG_CHAIN -> a.with(a.tool(), a.reference(), "Z", 1);
            case MODEL_ZERO -> a.with(a.tool(), a.reference(), a.chain(), 0);
            case INVALID_TOOL_OUTPUT -> {
                File garbage = dir.resolve("garbage.out").toFile();
                Files.writeString(garbage.toPath(), "hello world\n");
                yield a.with(garbage, a.reference(), a.chain(), 1);
            }
        };
    }

    @ParameterizedTest(name = "{0}, {1}")
    @MethodSource("failures")
    @DisplayName("a failure gives the exception of process or processLocal, and the output file is not created or changed")
    void failuresLeaveNoFile(Variant v, Failure f) throws Exception {
        Args a = failingArgs(v, f);

        // the exception that the method it delegates to throws
        Throwable expected = assertThrows(Throwable.class, () -> v.produce.run(unifier(v, new FakeDownloader(REF_4PLX)), a));

        // no output file before: none after
        FakeDownloader fake = new FakeDownloader(REF_4PLX);
        Throwable thrown = assertThrows(Throwable.class, () -> v.write.run(unifier(v, fake), a));
        assertEquals(expected.getClass(), thrown.getClass(), f.name());
        // the temporary file of a downloaded reference has a different random name at every call
        assertEquals(withoutTemporaryName(expected.getMessage()), withoutTemporaryName(thrown.getMessage()));
        assertFalse(a.out().exists(), "the output file is not created");
        fake.returned.forEach(temp -> assertFalse(temp.exists(), "the temporary file is deleted also after an error"));

        // an output file already there: its content is the same
        Files.writeString(a.out().toPath(), "previous content");
        assertThrows(Throwable.class, () -> v.write.run(unifier(v, new FakeDownloader(REF_4PLX)), a));
        assertEquals("previous content", written(a.out()));
    }

    @ParameterizedTest(name = "{0}")
    @EnumSource(Variant.class)
    @DisplayName("an output file that exists is overwritten: it holds only the new result")
    void existingFileIsOverwritten(Variant v) throws Exception {
        Args a = args(v, OutputFormat.BPSEQ);
        Files.writeString(a.out().toPath(), "x".repeat(20000));

        v.write.run(unifier(v, new FakeDownloader(REF_4PLX)), a);

        String result = written(a.out());
        assertEquals(v.produce.run(unifier(v, new FakeDownloader(REF_4PLX)), a), result);
        assertFalse(result.contains("x"));
        assertEquals(76, result.lines().count());
    }
}
