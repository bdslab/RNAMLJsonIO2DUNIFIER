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

package it.unicam.cs.bdslab.rna2dunifier.reference;

import static org.junit.jupiter.api.Assertions.*;

import com.sun.net.httpserver.HttpExchange;
import com.sun.net.httpserver.HttpServer;
import it.unicam.cs.bdslab.rna2dunifier.OutputFormat;
import it.unicam.cs.bdslab.rna2dunifier.RnaUnifier;
import it.unicam.cs.bdslab.rna2dunifier.exporter.BpseqExporter;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.io.OutputStream;
import java.net.InetAddress;
import java.net.InetSocketAddress;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.file.DirectoryStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.Paths;
import java.util.List;
import java.util.concurrent.CopyOnWriteArrayList;
import org.junit.jupiter.api.AfterEach;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Tests of {@link RcsbCifDownloader} against a {@link HttpServer} on {@code 127.0.0.1} started by each test: nothing
 * contacts files.rcsb.org. The server serves the fixture {@code 4PLX.cif} at {@code /4PLX.cif}, redirects
 * {@code /1OLD.cif} to it, and answers 404 anywhere else.
 */
@DisplayName("RcsbCifDownloader – contro un server HTTP locale")
class RcsbCifDownloaderTest {

    private HttpServer server;
    private String baseUrl;
    private byte[] served;
    private final List<String> requestedPaths = new CopyOnWriteArrayList<>();
    private final List<String> userAgents = new CopyOnWriteArrayList<>();

    @BeforeEach
    void startServer() throws Exception {
        served = fixtureBytes("mmcif/4PLX.cif");
        server = HttpServer.create(new InetSocketAddress(InetAddress.getByName("127.0.0.1"), 0), 0);
        server.createContext("/", this::handle);
        server.start();
        baseUrl = "http://127.0.0.1:" + server.getAddress().getPort() + "/";
    }

    @AfterEach
    void stopServer() {
        server.stop(0);
    }

    private void handle(HttpExchange exchange) throws IOException {
        String path = exchange.getRequestURI().getPath();
        requestedPaths.add(path);
        userAgents.add(exchange.getRequestHeaders().getFirst("User-Agent"));
        try (exchange) {
            if (path.equals("/4PLX.cif")) {
                exchange.sendResponseHeaders(200, served.length);
                try (OutputStream os = exchange.getResponseBody()) {
                    os.write(served);
                }
            } else if (path.equals("/1OLD.cif")) {
                exchange.getResponseHeaders().add("Location", "/4PLX.cif");
                exchange.sendResponseHeaders(302, -1);
            } else {
                byte[] body = "not found".getBytes();
                exchange.sendResponseHeaders(404, body.length);
                try (OutputStream os = exchange.getResponseBody()) {
                    os.write(body);
                }
            }
        }
    }

    private static byte[] fixtureBytes(String resource) throws IOException {
        try (InputStream is = RcsbCifDownloaderTest.class.getClassLoader().getResourceAsStream(resource)) {
            assertNotNull(is, "Resource not found: " + resource);
            return is.readAllBytes();
        }
    }

    private static File fixtureFile(String resource) {
        URL url = RcsbCifDownloaderTest.class.getClassLoader().getResource(resource);
        assertNotNull(url, "Resource not found: " + resource);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    /** The files {@code rna2dunifier-*.cif} in the temporary directory. */
    private static int downloadedTempFiles() throws IOException {
        int count = 0;
        try (DirectoryStream<Path> stream = Files.newDirectoryStream(Paths.get(System.getProperty("java.io.tmpdir")), "rna2dunifier-*.cif")) {
            for (Path ignored : stream) {
                count++;
            }
        }
        return count;
    }

    @Test
    @DisplayName("a. Download riuscito: il file ha esattamente il contenuto servito, è in una cartella temporanea e ha estensione .cif")
    void successfulDownload() throws Exception {
        File file = new RcsbCifDownloader(baseUrl).download("4PLX");
        try {
            assertArrayEquals(served, Files.readAllBytes(file.toPath()));
            assertTrue(file.getName().endsWith(".cif"));
            assertTrue(file.getName().startsWith("rna2dunifier-"));
            assertEquals(Paths.get(System.getProperty("java.io.tmpdir")).toRealPath(), file.toPath().toRealPath().getParent());
            assertEquals(List.of("/4PLX.cif"), requestedPaths);
            assertEquals(List.of("RNA2DUnifier"), userAgents, "the User-Agent header");
        } finally {
            Files.deleteIfExists(file.toPath());
        }
        // the base URL works without the final slash too
        File second = new RcsbCifDownloader(baseUrl.substring(0, baseUrl.length() - 1)).download("4PLX");
        try {
            assertArrayEquals(served, Files.readAllBytes(second.toPath()));
        } finally {
            Files.deleteIfExists(second.toPath());
        }
    }

    @Test
    @DisplayName("b. Risposta 404: IOException con l'ID e lo status, e nessun file temporaneo lasciato")
    void notFoundLeavesNoFile() throws Exception {
        int before = downloadedTempFiles();
        IOException e = assertThrows(IOException.class, () -> new RcsbCifDownloader(baseUrl).download("9ZZZ"));
        assertTrue(e.getMessage().contains("9ZZZ") && e.getMessage().contains("404"), e.getMessage());
        assertEquals(before, downloadedTempFiles(), "the temporary file is deleted");
        assertEquals(List.of("/9ZZZ.cif"), requestedPaths);
    }

    @Test
    @DisplayName("c. L'ID viene portato in maiuscolo nell'URL: 4plx -> /4PLX.cif")
    void idIsUpperCased() throws Exception {
        File file = new RcsbCifDownloader(baseUrl).download("4plx");
        try {
            assertEquals(List.of("/4PLX.cif"), requestedPaths);
            assertArrayEquals(served, Files.readAllBytes(file.toPath()));
        } finally {
            Files.deleteIfExists(file.toPath());
        }
    }

    @Test
    @DisplayName("d. ID non valido (vuoto, 5 caratteri, 3 caratteri, percorso): IllegalArgumentException e il server non riceve richieste")
    void invalidIdsNeverReachTheServer() throws Exception {
        RcsbCifDownloader downloader = new RcsbCifDownloader(baseUrl);
        int before = downloadedTempFiles();
        for (String bad : List.of("", "ABCDE", "4PL", "../x", "4PL/", " 4PLX", "4PL.", "ÀBCD", "A4PL")) {
            assertThrows(IllegalArgumentException.class, () -> downloader.download(bad), "'" + bad + "'");
            assertThrows(IllegalArgumentException.class, () -> RcsbCifDownloader.requireValidPdbId(bad), "'" + bad + "'");
        }
        assertThrows(NullPointerException.class, () -> downloader.download(null));
        assertTrue(requestedPaths.isEmpty(), "the server received: " + requestedPaths);
        assertEquals(before, downloadedTempFiles(), "no temporary file is created for an invalid ID");
        // valid IDs: a digit and three letters or digits
        for (String good : List.of("4PLX", "4plx", "2K95", "5LZA", "1abc", "9999")) {
            assertDoesNotThrow(() -> RcsbCifDownloader.requireValidPdbId(good));
        }
    }

    @Test
    @DisplayName("e. Una redirezione 302 viene seguita")
    void redirectIsFollowed() throws Exception {
        File file = new RcsbCifDownloader(baseUrl).download("1OLD");
        try {
            assertEquals(List.of("/1OLD.cif", "/4PLX.cif"), requestedPaths);
            assertArrayEquals(served, Files.readAllBytes(file.toPath()));
        } finally {
            Files.deleteIfExists(file.toPath());
        }
    }

    @Test
    @DisplayName("f. Un server non raggiungibile: IOException e nessun file temporaneo lasciato")
    void unreachableServerLeavesNoFile() throws Exception {
        int before = downloadedTempFiles();
        server.stop(0); // the port is now closed
        assertThrows(IOException.class, () -> new RcsbCifDownloader(baseUrl).download("4PLX"));
        assertEquals(before, downloadedTempFiles());
    }

    @Test
    @DisplayName("g. RnaUnifier con il downloader reale puntato al server locale: stesso risultato di processLocal, file temporaneo cancellato")
    void unifierWithTheRealDownloaderOnLocalhost() throws Exception {
        RnaUnifier unifier = new RnaUnifier(new BpseqExporter(), new RcsbCifDownloader(baseUrl));
        File tool = fixtureFile("rna-output/bpnet/4PLX_B.4PLX_B.out");
        int before = downloadedTempFiles();

        String downloaded = unifier.process(tool, ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "B");
        String local = unifier.processLocal(tool, ToolType.BPNET, OutputFormat.BPSEQ, fixtureFile("mmcif/4PLX.cif"), "B");

        assertEquals(local, downloaded);
        assertEquals(76, downloaded.lines().count());
        assertEquals(List.of("/4PLX.cif"), requestedPaths);
        assertEquals(before, downloadedTempFiles(), "the temporary file of the download is deleted");

        // a chain that is not in the downloaded file: the error is the reader's, the temporary file is gone as well
        assertThrows(IllegalArgumentException.class, () -> unifier.process(tool, ToolType.BPNET, OutputFormat.BPSEQ, "4PLX", "Z"));
        assertEquals(before, downloadedTempFiles());
    }
}
