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

import java.io.File;
import java.io.IOException;
import java.net.URI;
import java.net.http.HttpClient;
import java.net.http.HttpRequest;
import java.net.http.HttpResponse;
import java.nio.file.Files;
import java.nio.file.Path;
import java.time.Duration;
import java.util.Locale;
import java.util.Objects;
import java.util.regex.Pattern;

/**
 * Downloads the mmCIF file of a PDB entry from the RCSB PDB ({@code https://files.rcsb.org/download/<ID>.cif}).
 *
 * <p>The PDB ID is validated before any request: it must be a digit followed by three letters or digits, so that an
 * input cannot alter the URL. The file is written to a temporary file ({@code rna2dunifier-*.cif}); on any error the
 * temporary file is deleted before the exception is thrown.
 */
public final class RcsbCifDownloader implements CifDownloader {

    /** The base URL of the RCSB download service. */
    public static final String DEFAULT_BASE_URL = "https://files.rcsb.org/download/";

    private static final Pattern PDB_ID = Pattern.compile("^[0-9][A-Za-z0-9]{3}$");

    private final String baseUrl;
    private final HttpClient client;

    /** Creates a downloader of the RCSB PDB. */
    public RcsbCifDownloader() {
        this(DEFAULT_BASE_URL);
    }

    /**
     * Creates a downloader with another base URL (for tests, against a local server).
     *
     * @param baseUrl the URL the ID is appended to; a final {@code /} is added if missing
     */
    public RcsbCifDownloader(String baseUrl) {
        Objects.requireNonNull(baseUrl, "baseUrl");
        this.baseUrl = baseUrl.endsWith("/") ? baseUrl : baseUrl + "/";
        this.client = HttpClient.newBuilder()
            .followRedirects(HttpClient.Redirect.NORMAL)
            .connectTimeout(Duration.ofSeconds(10))
            .build();
    }

    /**
     * Checks that a string is a PDB ID: a digit followed by three letters or digits.
     *
     * @param pdbId the PDB ID
     * @throws NullPointerException     if {@code pdbId} is {@code null}
     * @throws IllegalArgumentException if it is not a valid PDB ID
     */
    public static void requireValidPdbId(String pdbId) {
        Objects.requireNonNull(pdbId, "pdbId");
        if (!PDB_ID.matcher(pdbId).matches()) {
            throw new IllegalArgumentException("Not a PDB ID (a digit and three letters or digits, like 4PLX): '" + pdbId + "'");
        }
    }

    @Override
    public File download(String pdbId) throws IOException {
        requireValidPdbId(pdbId);
        String id = pdbId.toUpperCase(Locale.ROOT);
        HttpRequest request = HttpRequest.newBuilder(URI.create(baseUrl + id + ".cif"))
            .timeout(Duration.ofSeconds(60))
            .header("User-Agent", "RNA2DUnifier")
            .GET()
            .build();

        Path temp = Files.createTempFile("rna2dunifier-", ".cif");
        try {
            HttpResponse<Path> response = client.send(request, HttpResponse.BodyHandlers.ofFile(temp));
            if (response.statusCode() != 200) {
                throw new IOException("Cannot download the mmCIF of " + id + ": HTTP status " + response.statusCode());
            }
            return temp.toFile();
        } catch (InterruptedException e) {
            deleteQuietly(temp);
            Thread.currentThread().interrupt();
            throw new IOException("Interrupted while downloading the mmCIF of " + id, e);
        } catch (IOException | RuntimeException e) {
            deleteQuietly(temp);
            throw e;
        }
    }

    private static void deleteQuietly(Path path) {
        try {
            Files.deleteIfExists(path);
        } catch (IOException ignored) {
            // nothing more can be done: the original exception is the one worth reporting
        }
    }
}
