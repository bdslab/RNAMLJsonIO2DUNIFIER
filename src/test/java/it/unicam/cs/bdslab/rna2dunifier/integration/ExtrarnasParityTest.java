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
import java.util.Map;
import java.util.TreeMap;
import java.util.stream.Stream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;

/**
 * Parity of the BPSEQ and of the extended BPSEQ of the library with the ones of Extrarnas, the reference tool of the
 * group, on four chains (4PLX chains A, B and C, 5LZA chain {@code v}) and three annotators (Barnaba, bpnet,
 * MC-Annotate): 12 combinations, 24 files in {@code src/test/resources/extrarnas-reference}.
 *
 * <p>The library output is the one a user gets with a reference: {@link RnaUnifier#processLocal(File, ToolType,
 * OutputFormat, File, String)} on the tool output already in the repository and on the mmCIF file of the chain. The
 * positions are the ones of the complete sequence of the reference, residues without coordinates included. The files of
 * Extrarnas are read normalising CRLF to LF, because the working copy on Windows can convert them.
 *
 * <p><strong>One difference is known and accepted.</strong> The first and the last residue of each 4PLX chain are modified
 * ({@code GTP} at position 1 and {@code A23} at position 76). Extrarnas writes the letter of the parent ({@code G} and
 * {@code A}); the library writes {@code N}, because the mmCIF file does not declare the parent of these two residues
 * ({@code _pdbx_struct_mod_residue}). The test asserts exactly these two letters, and nothing else may differ: not the
 * partners, not the other letters, not the bond columns, not the spacing. The four modified residues of 5LZA {@code v}
 * have their parent declared and give no difference. When the rule of the letter of a modified residue changes, this
 * difference has to go and the test has to be narrowed to full equality.
 */
@DisplayName("Parity with the BPSEQ and the extended BPSEQ of Extrarnas")
class ExtrarnasParityTest {

    private static final String DIRECTORY = "extrarnas-reference/";

    /** A chain of the reference files: its id, the tool outputs of the repository, the reference and the length. */
    private record Chain(String id, String toolPrefix, String authChain, String reference, int length) {}

    private static final List<Chain> CHAINS = List.of(
        new Chain("4PLX_A_1", "4PLX_A", "A", "mmcif/4PLX.cif", 76),
        new Chain("4PLX_B_1", "4PLX_B", "B", "mmcif/4PLX.cif", 76),
        new Chain("4PLX_C_1", "4PLX_C", "C", "mmcif/4PLX.cif", 76),
        new Chain("5LZA_v_1-lower", "5LZA_v_1-lower", "v", "mmcif/5LZA_chain_v_C1prime.cif", 77)
    );

    /** A combination: the chain and the annotator, with the name that Extrarnas gives it and its input in the repository. */
    private record Combination(Chain chain, String name, ToolType tool, String toolOutput) {
        String reference(String extension) {
            return DIRECTORY + chain.id() + "_" + name + "." + extension + ".txt";
        }

        @Override
        public String toString() {
            return chain.id() + " " + name;
        }
    }

    private static Stream<Arguments> combinations() {
        List<Arguments> all = new ArrayList<>();
        for (Chain c : CHAINS) {
            all.add(
                Arguments.of(
                    new Combination(
                        c,
                        "BARNABA",
                        ToolType.BARNABA,
                        "rna-output/barnaba/extrarnas-compact/" + c.id() + ".compact.pdb.ANNOTATE.pairing.out"
                    )
                )
            );
            all.add(
                Arguments.of(
                    new Combination(c, "BPNET", ToolType.BPNET, "rna-output/bpnet/" + c.toolPrefix() + "." + c.toolPrefix() + ".out")
                )
            );
            all.add(
                Arguments.of(
                    new Combination(c, "MC_ANNOTATE", ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/" + c.toolPrefix() + ".txt")
                )
            );
        }
        return all.stream();
    }

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static File file(String path) {
        URL url = ExtrarnasParityTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static String raw(String path) throws IOException {
        try (InputStream is = ExtrarnasParityTest.class.getClassLoader().getResourceAsStream(path)) {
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

    /**
     * The known difference: position (1-based) to the letter of the library and the letter of Extrarnas. Position 1 is
     * {@code GTP} (Extrarnas {@code G}) and position 76 is {@code A23} (Extrarnas {@code A}) in the three chains of 4PLX; 5LZA
     * {@code v} has none.
     */
    private static Map<Integer, String[]> knownLetterDifferences(Chain chain) {
        Map<Integer, String[]> known = new TreeMap<>();
        if (chain.id().startsWith("4PLX")) {
            known.put(1, new String[] { "N", "G" });
            known.put(76, new String[] { "N", "A" });
        }
        return known;
    }

    // ------------------------------------------------------------------ //
    //  a) Canonical BPSEQ                                                 //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("combinations")
    @DisplayName("a. BPSEQ canonico = Extrarnas, riga per riga: l'unica differenza sono le lettere di GTP e A23 in 4PLX, asserite in modo esatto")
    void canonicalBpseqMatchesExtrarnas(Combination c) throws Exception {
        List<String> mine = lines(library(c, OutputFormat.BPSEQ));
        List<String> theirs = lines(raw(c.reference("bpseq")));
        assertEquals(c.chain().length(), theirs.size(), "rows of Extrarnas");
        assertEquals(theirs.size(), mine.size(), "rows of the library");

        Map<Integer, String[]> differences = new TreeMap<>();
        for (int k = 0; k < theirs.size(); k++) {
            String[] a = mine.get(k).split(" ");
            String[] b = theirs.get(k).split(" ");
            assertEquals(3, a.length, mine.get(k));
            assertEquals(3, b.length, theirs.get(k));
            assertEquals(String.valueOf(k + 1), a[0], "position");
            assertEquals(b[0], a[0], "position");
            assertEquals(b[2], a[2], "partner of position " + (k + 1));
            if (!a[1].equals(b[1])) {
                differences.put(k + 1, new String[] { a[1], b[1] });
            } else {
                assertEquals(theirs.get(k), mine.get(k), "row " + (k + 1));
            }
        }

        Map<Integer, String[]> known = knownLetterDifferences(c.chain());
        assertEquals(known.keySet(), differences.keySet(), "positions with a different letter");
        known.forEach((position, letters) -> assertArrayEquals(letters, differences.get(position), "letters of position " + position));
    }

    // ------------------------------------------------------------------ //
    //  b) Extended BPSEQ                                                  //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "{0}")
    @MethodSource("combinations")
    @DisplayName("b. BPSEQ esteso = Extrarnas, riga per riga e colonna per colonna: l'unica differenza sono le stesse lettere, nella colonna nt")
    void extendedBpseqMatchesExtrarnas(Combination c) throws Exception {
        List<String> mine = lines(library(c, OutputFormat.BPSEQE));
        List<String> theirs = lines(raw(c.reference("bpseqe")));
        assertEquals(c.chain().length() + 1, theirs.size(), "rows of Extrarnas, with the header");
        assertEquals(theirs.size(), mine.size(), "rows of the library");
        assertEquals(theirs.get(0), mine.get(0), "header");
        assertEquals("id nt cWW tWW cWH tWH cWS tWS cHH tHH cHS tHS cSS tSS", theirs.get(0));

        Map<Integer, String[]> differences = new TreeMap<>();
        for (int k = 1; k < theirs.size(); k++) {
            String[] a = mine.get(k).trim().split("\\s+");
            String[] b = theirs.get(k).trim().split("\\s+");
            assertEquals(14, a.length, mine.get(k));
            assertEquals(14, b.length, theirs.get(k));
            for (int column = 0; column < 14; column++) {
                if (column != 1) {
                    assertEquals(b[column], a[column], "position " + k + ", column " + column);
                }
            }
            if (!a[1].equals(b[1])) {
                differences.put(k, new String[] { a[1], b[1] });
            } else {
                assertEquals(theirs.get(k), mine.get(k), "row of position " + k + ", spacing included");
            }
        }

        Map<Integer, String[]> known = knownLetterDifferences(c.chain());
        assertEquals(known.keySet(), differences.keySet(), "positions with a different letter");
        known.forEach((position, letters) -> {
            assertArrayEquals(letters, differences.get(position), "letters of position " + position);
            // the rest of the row is the same, spacing included: the letter takes the same width
            String expected = theirs.get(position).replaceFirst(" " + letters[1] + " ", " " + letters[0] + " ");
            assertEquals(expected, mine.get(position), "row of position " + position);
        });
    }

    // ------------------------------------------------------------------ //
    //  c) Sanity                                                          //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("c. Sanità: le 12 combinazioni leggono i file di Extrarnas della cartella giusta e ogni file ha il numero di righe atteso")
    void referenceFilesAreThereWithTheExpectedRows() throws Exception {
        assertEquals("id,chain,model\n4PLX,A,1\n4PLX,B,1\n4PLX,C,1\n5LZA,v,1\n", raw(DIRECTORY + "input.csv"));
        List<Combination> all = combinations().map(a -> (Combination) a.get()[0]).toList();
        assertEquals(12, all.size());
        for (Combination c : all) {
            String canonical = raw(c.reference("bpseq"));
            String extended = raw(c.reference("bpseqe"));
            assertEquals(c.chain().length(), lines(canonical).size(), c + " canonical");
            assertEquals(c.chain().length() + 1, lines(extended).size(), c + " extended, with the header");
            // positions 1..N, in order, and the header of the extended format
            for (int k = 0; k < c.chain().length(); k++) {
                assertTrue(lines(canonical).get(k).startsWith((k + 1) + " "), c + " canonical row " + (k + 1));
                assertTrue(lines(extended).get(k + 1).startsWith((k + 1) + " "), c + " extended row " + (k + 1));
            }
            assertTrue(lines(extended).get(0).startsWith("id nt cWW tWW"), c.toString());
        }
        // the library reads the same number of positions: the whole reference sequence
        assertEquals(76, lines(library(all.get(0), OutputFormat.BPSEQ)).size());
        assertEquals(77, lines(library(all.get(9), OutputFormat.BPSEQ)).size());
    }
}
