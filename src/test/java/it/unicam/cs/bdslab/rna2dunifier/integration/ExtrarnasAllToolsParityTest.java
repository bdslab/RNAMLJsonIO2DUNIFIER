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
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import java.util.stream.Stream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

/**
 * Parity of the BPSEQ and of the extended BPSEQ of the library with the ones of Extrarnas, the reference tool of the
 * group, for four annotators (FR3D in its text format, RNApolis, RNAview and x3dna-DSSR) on three chains (4PLX chain
 * {@code B}, 5LZA chain {@code v} in lower case, 1FJG chain {@code A}): 12 combinations, 24 files in
 * {@code src/test/resources/extrarnas-reference/all-tools/bpseq}.
 *
 * <p>The library output is the one a user gets with a reference: {@link RnaUnifier#processLocal(File, ToolType,
 * OutputFormat, File, String)} on the tool output that Extrarnas read, in {@code all-tools/tool-output}, and on the
 * reduced mmCIF file of the chain that is already in the repository. The positions are the ones of the complete sequence of
 * the reference, residues without coordinates included. The files of Extrarnas are read normalising CRLF to LF, because
 * the working copy on Windows can convert them.
 *
 * <p>The equality is complete: the text of the library is the text of Extrarnas, row by row, spacing included. The files of
 * Extrarnas are the expected values and the library never reads them.
 *
 * <p>The output of RNAview writes the chain in upper case ({@code V}) also for the chain {@code v} of 5LZA: one test checks
 * that the library keeps every pair of that file.
 */
@DisplayName("Parity with the BPSEQ and the extended BPSEQ of Extrarnas, four annotators")
class ExtrarnasAllToolsParityTest {

    private static final String DIRECTORY = "extrarnas-reference/all-tools/";

    /** The columns of the extended BPSEQ. */
    private static final List<String> COLUMNS = List.of("id", "nt", "cWW", "tWW", "cWH", "tWH", "cWS", "tWS", "cHH", "tHH", "cHS", "tHS", "cSS", "tSS");

    /** A chain of the reference files: its id, its author chain, the reference and the length. */
    private record Chain(String id, String authChain, String reference, int length) {}

    private static final List<Chain> CHAINS = List.of(
        new Chain("4PLX_1_B", "B", "mmcif/4PLX.cif", 76),
        new Chain("5LZA_1-lower_v", "v", "mmcif/5LZA_chain_v_C1prime.cif", 77),
        new Chain("1FJG_1_A", "A", "mmcif/1FJG_chain_A_C1prime.cif", 1522)
    );

    /** A combination: the chain and the annotator, with the name Extrarnas gives it and the file of the annotator. */
    private record Combination(Chain chain, String name, ToolType tool, String toolOutput) {
        String expected(String extension) {
            return DIRECTORY + "bpseq/" + chain.id() + "_" + name + "." + extension + ".txt";
        }

        @Override
        public String toString() {
            return chain.id() + " " + name;
        }
    }

    private static final List<Combination> COMBINATIONS = combinations();

    private static List<Combination> combinations() {
        List<Combination> all = new ArrayList<>();
        for (Chain c : CHAINS) {
            String base = DIRECTORY + "tool-output/" + c.id();
            all.add(new Combination(c, "FR3D", ToolType.FR3D, base + "_basepair.txt"));
            all.add(new Combination(c, "RNAPOLIS_ANNOTATOR", ToolType.RNAPOLIS, base + ".3db"));
            all.add(new Combination(c, "RNAVIEW", ToolType.RNAVIEW, base + ".pdb.out"));
            all.add(new Combination(c, "X3DNA", ToolType.X3DNA, base + "_dssr.json"));
        }
        return List.copyOf(all);
    }

    private static Stream<Arguments> combinationArguments() {
        return COMBINATIONS.stream().map(Arguments::of);
    }

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static File file(String path) {
        URL url = ExtrarnasAllToolsParityTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static String raw(String path) throws IOException {
        try (InputStream is = ExtrarnasAllToolsParityTest.class.getClassLoader().getResourceAsStream(path)) {
            assertNotNull(is, "Resource not found: " + path);
            return new String(is.readAllBytes(), StandardCharsets.UTF_8).replace("\r\n", "\n");
        }
    }

    private static String library(Combination c, OutputFormat format) throws Exception {
        return new RnaUnifier().processLocal(file(c.toolOutput()), c.tool(), format, file(c.chain().reference()), c.chain().authChain());
    }

    private static List<String> lines(String text) {
        assertTrue(text.endsWith("\n"), "the text ends with a line end");
        return Arrays.asList(text.substring(0, text.length() - 1).split("\n", -1));
    }

    // ------------------------------------------------------------------ //
    //  a) Canonical BPSEQ                                                 //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("combinationArguments")
    @DisplayName("a. BPSEQ canonico = Extrarnas, riga per riga, uguaglianza completa")
    void canonicalBpseqMatchesExtrarnas(Combination c) throws Exception {
        String mine = library(c, OutputFormat.BPSEQ);
        String theirs = raw(c.expected("bpseq"));
        List<String> mineLines = lines(mine);
        List<String> theirLines = lines(theirs);
        assertEquals(c.chain().length(), theirLines.size(), "rows of Extrarnas");
        assertEquals(theirLines.size(), mineLines.size(), "rows of the library");
        for (int k = 0; k < theirLines.size(); k++) {
            assertEquals(theirLines.get(k), mineLines.get(k), "row " + (k + 1));
        }
        assertEquals(theirs, mine);
    }

    // ------------------------------------------------------------------ //
    //  b) Extended BPSEQ                                                  //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("combinationArguments")
    @DisplayName("b. BPSEQ esteso = Extrarnas, riga per riga e colonna per colonna, uguaglianza completa (spaziatura compresa)")
    void extendedBpseqMatchesExtrarnas(Combination c) throws Exception {
        String mine = library(c, OutputFormat.BPSEQE);
        String theirs = raw(c.expected("bpseqe"));
        List<String> mineLines = lines(mine);
        List<String> theirLines = lines(theirs);
        assertEquals(c.chain().length() + 1, theirLines.size(), "rows of Extrarnas, with the header");
        assertEquals(theirLines.size(), mineLines.size(), "rows of the library");
        // the columns are aligned with spaces, so the header has the names of the columns and a variable spacing
        assertEquals(COLUMNS, Arrays.asList(theirLines.get(0).trim().split("\\s+")));
        for (int k = 0; k < theirLines.size(); k++) {
            assertEquals(theirLines.get(k), mineLines.get(k), k == 0 ? "header" : "row of position " + k);
        }
        assertEquals(theirs, mine);
    }

    // ------------------------------------------------------------------ //
    //  c) Sanity                                                          //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("c. Sanita': le 12 combinazioni leggono i file della cartella giusta e ogni file ha il numero di righe atteso")
    void referenceFilesAreThereWithTheExpectedRows() throws Exception {
        assertEquals("id,chain,model\n4PLX,B,1\n5LZA,v,1\n1FJG,A,1\n", raw(DIRECTORY + "input.csv"));
        assertEquals(12, COMBINATIONS.size());
        for (Combination c : COMBINATIONS) {
            String canonical = raw(c.expected("bpseq"));
            String extended = raw(c.expected("bpseqe"));
            assertEquals(c.chain().length(), lines(canonical).size(), c + " canonical");
            assertEquals(c.chain().length() + 1, lines(extended).size(), c + " extended, with the header");
            for (int k = 0; k < c.chain().length(); k++) {
                assertTrue(lines(canonical).get(k).startsWith((k + 1) + " "), c + " canonical row " + (k + 1));
                assertTrue(lines(extended).get(k + 1).startsWith((k + 1) + " "), c + " extended row " + (k + 1));
            }
            assertEquals(COLUMNS, Arrays.asList(lines(extended).get(0).trim().split("\\s+")), c.toString());
            assertTrue(file(c.toolOutput()).isFile(), "tool output of " + c);
        }
        // the lengths of the three chains: 76, 77 and 1522 positions
        assertEquals(List.of(76, 77, 1522), CHAINS.stream().map(Chain::length).toList());
        // the library reads the same number of positions: the whole reference sequence
        assertEquals(76, lines(library(COMBINATIONS.get(0), OutputFormat.BPSEQ)).size());
        assertEquals(77, lines(library(COMBINATIONS.get(4), OutputFormat.BPSEQ)).size());
        assertEquals(1522, lines(library(COMBINATIONS.get(8), OutputFormat.BPSEQ)).size());
    }

    // ------------------------------------------------------------------ //
    //  d) RNAview writes the chain in upper case                          //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("d. RNAview 5LZA catena v (scritta V): tutte le 38 coppie del file sono tenute, nessuna scartata")
    void rnaviewKeepsEveryPairWhenItWritesTheChainInUpperCase() throws Exception {
        Combination c = COMBINATIONS.stream().filter(x -> x.tool() == ToolType.RNAVIEW && x.chain().authChain().equals("v")).findFirst().orElseThrow();

        // the pairs of the file: the lines between BEGIN_base-pair and END_base-pair, counted here on the text
        List<String> text = lines(raw(c.toolOutput()));
        int begin = text.indexOf("BEGIN_base-pair");
        int end = text.indexOf("END_base-pair");
        assertTrue(begin >= 0 && end > begin, "the base-pair section of the RNAview file");
        List<String> pairLines = text.subList(begin + 1, end).stream().filter(l -> !l.isBlank()).toList();
        assertEquals(38, pairLines.size());
        // every pair is written with the chain V on both sides, never v
        for (String line : pairLines) {
            assertTrue(line.matches("\\s*\\d+_\\d+,\\s+V:\\s.*\\s+V:\\s.*"), line);
        }

        // none is discarded: the JSON document has one base pair or stacking for every line of the file
        JsonNode json = new ObjectMapper().readTree(library(c, OutputFormat.JSON));
        assertEquals(38, json.get("basePairs").size() + json.get("stackings").size());
        assertEquals("v", json.get("structure").get("authAsymId").asText());
    }
}
