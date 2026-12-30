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

import ch.qos.logback.classic.Level;
import ch.qos.logback.classic.Logger;
import ch.qos.logback.classic.spi.ILoggingEvent;
import ch.qos.logback.core.read.ListAppender;
import it.unicam.cs.bdslab.rna2dunifier.enrichment.RnaModelEnricher;
import it.unicam.cs.bdslab.rna2dunifier.exporter.BpseqExporter;
import it.unicam.cs.bdslab.rna2dunifier.models.BasePairInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.slf4j.LoggerFactory;

/**
 * Tests of {@link ReferenceReindexer} on the real outputs of the tools in {@code src/test/resources/rna-output},
 * with the references read from {@code src/test/resources/mmcif}.
 *
 * <p>Facts about the references, checked with a script on the downloaded files (see the README of the fixtures
 * and {@code ChainReferenceReaderTest}): 4PLX has 76 residues per chain with author number = position, chain B has
 * no coordinates for positions 56, 57, 58; 2K95 chain A has 48 residues with author numbers 93-121 for positions
 * 1-29 and 166-184 for positions 30-48. The facts about the tool files are checked by reading the file text
 * directly in the tests, with no parser involved.
 */
@DisplayName("ReferenceReindexer")
class ReferenceReindexerTest {

    private static final String F_4PLX = "mmcif/4PLX.cif";
    private static final String F_2K95 = "mmcif/2K95_model1.cif";
    private static final String F_1FJG = "mmcif/1FJG_chain_A_C1prime.cif";
    private static final String F_5LZA_V = "mmcif/5LZA_chain_v_C1prime.cif";
    private static final String F_PDB = "mmcif/4PLX_chain_B.pdb";
    private static final String F_NO_SEQRES = "mmcif/4PLX_no_seqres.cif";

    /** A real tool output: the tool and the path under rna-output. */
    private record Case(ToolType tool, String path) {
        @Override
        public String toString() {
            return tool + " " + path;
        }
    }

    /** The outputs available for 4PLX chain B (RNAview has no 4PLX_B file). */
    private static final List<Case> CASES_4PLX_B = List.of(
        new Case(ToolType.BARNABA, "barnaba/4PLX_B.pdb.ANNOTATE.pairing.out"),
        new Case(ToolType.BPNET, "bpnet/4PLX_B.4PLX_B.out"),
        new Case(ToolType.FR3D, "fr3d/4PLX_B_B_basepair.json"),
        new Case(ToolType.MCANNOTATE, "mc-annotate/txt/4PLX_B.txt"),
        new Case(ToolType.RNAPOLIS, "rnapolis/4PLX_B.3db"),
        new Case(ToolType.X3DNA, "x3dna-dssr/4PLX_B_dssr.json")
    );

    private static final List<Case> CASES_2K95_A = List.of(
        new Case(ToolType.BARNABA, "barnaba/2K95_A.pdb.ANNOTATE.pairing.out"),
        new Case(ToolType.BPNET, "bpnet/2K95_A.2K95_A.out"),
        new Case(ToolType.FR3D, "fr3d/2K95_A_A_basepair.json"),
        new Case(ToolType.MCANNOTATE, "mc-annotate/txt/2K95_A.txt"),
        new Case(ToolType.RNAPOLIS, "rnapolis/2K95_A.3db"),
        new Case(ToolType.RNAVIEW, "rnaview/2K95_A.pdb.out"),
        new Case(ToolType.X3DNA, "x3dna-dssr/2K95_A_dssr.json")
    );

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static File mmcif(String resource) {
        URL url = ReferenceReindexerTest.class.getClassLoader().getResource(resource);
        assertNotNull(url, "Resource not found: " + resource);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static ChainReference reference(String resource, String authChain) throws IOException {
        return ChainReferenceReader.read(mmcif(resource), authChain);
    }

    private static ExtendedRNASecondaryStructure parse(Case c) throws IOException {
        try (InputStream is = ReferenceReindexerTest.class.getClassLoader().getResourceAsStream("rna-output/" + c.path())) {
            assertNotNull(is, "Resource not found: " + c.path());
            return ParserFactory.getParser(c.tool()).parse(is);
        } catch (java.text.ParseException e) {
            throw new IOException(e);
        }
    }

    /** The raw text of a tool output, for the checks that must not go through a parser. */
    private static String rawText(Case c) throws IOException {
        try (InputStream is = ReferenceReindexerTest.class.getClassLoader().getResourceAsStream("rna-output/" + c.path())) {
            assertNotNull(is, "Resource not found: " + c.path());
            return new String(is.readAllBytes(), StandardCharsets.UTF_8);
        }
    }

    private static boolean rawContains(String text, String regex) {
        return Pattern.compile(regex, Pattern.MULTILINE | Pattern.DOTALL).matcher(text).find();
    }

    private static Pair pairOf(int pos1, int pos2, Integer auth1, Integer auth2, String chain1, String chain2) {
        return new Pair.Builder()
            .setPos1(pos1)
            .setPos2(pos2)
            .setType(BondType.LEONTIS_WESTHOF_cWW)
            .setNucleotide1("A")
            .setNucleotide2("A")
            .setResidue1(new ResidueId.Builder().setAuthSeqId(auth1).setAuthAsymId(chain1).build())
            .setResidue2(new ResidueId.Builder().setAuthSeqId(auth2).setAuthAsymId(chain2).build())
            .build();
    }

    private static ExtendedRNASecondaryStructure structureOf(Pair... pairs) {
        ExtendedRNASecondaryStructure.Builder b = new ExtendedRNASecondaryStructure.Builder().setSequence("AAAA");
        for (Pair p : pairs) {
            b.addPair(p);
        }
        return b.build();
    }

    /** The pair whose residues have these author numbers (in either order). */
    private static Pair findByAuthorNumbers(ExtendedRNASecondaryStructure s, int a, int b) {
        for (Pair p : s.getPairs()) {
            if (p.getResidue1() == null || p.getResidue2() == null) continue;
            int x = p.getResidue1().getAuthSeqId();
            int y = p.getResidue2().getAuthSeqId();
            if ((x == a && y == b) || (x == b && y == a)) return p;
        }
        return null;
    }

    /** The zero-based position of the residue with that author number in the pair. */
    private static int positionOf(Pair p, int authSeqId) {
        return p.getResidue1().getAuthSeqId() == authSeqId ? p.getPos1() : p.getPos2();
    }

    /**
     * What every reindexed structure must satisfy: the sequence is the reference one, no pair is lost, positions
     * are inside the sequence and on modelled residues, and each side has the author number of the reference at
     * its new position (the one of the tool, for the six tools that report it).
     */
    private static void assertAligned(
        ToolType tool,
        ExtendedRNASecondaryStructure in,
        ExtendedRNASecondaryStructure out,
        ChainReference ref
    ) {
        assertEquals(ref.sequence(), out.getSequence());
        assertEquals(ref.length(), out.getSequence().length());
        assertEquals(in.getPairs().size(), out.getPairs().size(), "no pair is discarded on the real files");
        for (int k = 0; k < out.getPairs().size(); k++) {
            Pair o = out.getPairs().get(k);
            Pair i = in.getPairs().get(k);
            for (int side = 1; side <= 2; side++) {
                int pos = side == 1 ? o.getPos1() : o.getPos2();
                ResidueId id = side == 1 ? o.getResidue1() : o.getResidue2();
                assertTrue(pos >= 0 && pos < ref.length(), "position in 0.." + (ref.length() - 1) + ": " + pos);
                ReferenceResidue rr = ref.residueAt(pos + 1);
                assertTrue(rr.modelled(), "pair " + k + " side " + side + " is on an unmodelled position " + (pos + 1));
                assertEquals(rr.authSeqId(), id.getAuthSeqId(), "pair " + k + " side " + side);
                if (tool != ToolType.RNAPOLIS) {
                    ResidueId original = side == 1 ? i.getResidue1() : i.getResidue2();
                    assertEquals(original.getAuthSeqId(), id.getAuthSeqId());
                    assertEquals(original.getAuthAsymId(), id.getAuthAsymId(), "the chain is copied, not invented");
                }
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  1. 4PLX chain B, all the tools                                     //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("1. 4PLX catena B, sei tool: sequenza di 76, posizioni sui residui modellati, numero d'autore corretto, nessuna coppia scartata")
    void allToolsOn4plxChainB() throws IOException {
        ChainReference ref = reference(F_4PLX, "B");
        assertEquals(76, ref.length());
        for (Case c : CASES_4PLX_B) {
            ExtendedRNASecondaryStructure in = parse(c);
            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, c.tool(), ref);
            assertAligned(c.tool(), in, out, ref);
            assertEquals(76, out.getSequence().length(), c.toString());
            // Positions 56, 57, 58 (zero-based 55, 56, 57) have no coordinates in chain B (script on the downloaded
            // 4PLX.cif): no pair may touch them.
            for (Pair p : out.getPairs()) {
                for (int pos : List.of(p.getPos1(), p.getPos2())) {
                    assertFalse(pos >= 55 && pos <= 57, c + ": pair on an unmodelled position " + (pos + 1));
                }
            }
            for (int unmodelled : List.of(56, 57, 58)) {
                assertFalse(ref.residueAt(unmodelled).modelled());
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  2. The shift, checked on the raw text of each tool file            //
    // ------------------------------------------------------------------ //

    /** The pair (n1, n2) of a tool file, found in the parsed structure and in the reindexed one. */
    private void assertShifted(Case c, int n1, int n2) throws IOException {
        ChainReference ref = reference(F_4PLX, "B");
        ExtendedRNASecondaryStructure in = parse(c);
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, c.tool(), ref);

        Pair original = findByAuthorNumbers(in, n1, n2);
        Pair moved = findByAuthorNumbers(out, n1, n2);
        assertNotNull(original, c + ": pair " + n1 + "-" + n2 + " in the parsed structure");
        assertNotNull(moved, c + ": pair " + n1 + "-" + n2 + " in the reindexed structure");
        // In 4PLX chain B the author number is the reference position (script on the file): zero-based number - 1
        assertEquals(n1 - 1, positionOf(moved, n1), c.toString());
        assertEquals(n2 - 1, positionOf(moved, n2), c.toString());
        // The tool's own position of the residue after the gap 56-58 was not that one
        int bigger = Math.max(n1, n2);
        assertNotEquals(bigger - 1, positionOf(original, bigger), c + ": the tool numbering was already the reference one");
        assertEquals(original.getType(), moved.getType());
    }

    @Test
    @DisplayName("2a. Barnaba 4PLX_B: la riga 'U_7_0 A_66_0 WCc' va alle posizioni 6 e 65 (la posizione del tool era 61)")
    void shiftBarnaba() throws IOException {
        Case c = CASES_4PLX_B.get(0);
        // raw text: line 15 of the file is "U_7_0      A_66_0      WCc"
        assertTrue(rawContains(rawText(c), "^U_7_0\\s+A_66_0\\s+WCc"));
        assertShifted(c, 7, 66);
    }

    @Test
    @DisplayName("2b. bpnet 4PLX_B: la riga '61 64 A ? B 51 51 C ? B s:sC' ha numeri d'autore 64 e 51 (seriale 61 -> 64)")
    void shiftBpnet() throws IOException {
        Case c = CASES_4PLX_B.get(1);
        // raw text: line 86 is "    61      64   A ? B       51    51   C ? B    s:sC BP 1.10": serial 61 is PDB number 64
        assertTrue(rawContains(rawText(c), "^\\s*61\\s+64\\s+A\\s+\\?\\s+B\\s+51\\s+51\\s+C\\s+\\?\\s+B\\s+s:sC"));
        assertShifted(c, 64, 51);
    }

    @Test
    @DisplayName("2c. FR3D 4PLX_B: l'annotazione seq_id1 6, seq_id2 65 (tSS) va alle posizioni 5 e 64")
    void shiftFr3d() throws IOException {
        Case c = CASES_4PLX_B.get(2);
        // raw text: the first annotation has seq_id1 "6", bp "tSS", seq_id2 "65"
        assertTrue(rawContains(rawText(c), "\"seq_id1\":\\s*\"6\",.*?\"bp\":\\s*\"tSS\",\\s*\"seq_id2\":\\s*\"65\""));
        assertShifted(c, 6, 65);
    }

    @Test
    @DisplayName("2d. mc-annotate 4PLX_B: la riga 'B7-B66 : U-A Ws/Ww pairing' va alle posizioni 6 e 65")
    void shiftMcAnnotate() throws IOException {
        Case c = CASES_4PLX_B.get(3);
        // raw text: line 138 is "B7-B66 : U-A Ws/Ww pairing antiparallel cis"
        assertTrue(rawContains(rawText(c), "^B7-B66 : U-A Ws/Ww pairing"));
        assertShifted(c, 7, 66);
    }

    @Test
    @DisplayName("2e. x3dna 4PLX_B: la coppia nt1 'B.U7', nt2 'B.A66' (cWW) va alle posizioni 6 e 65")
    void shiftX3dna() throws IOException {
        Case c = CASES_4PLX_B.get(5);
        // raw text: pair index 8 has "nt1": "B.U7", "nt2": "B.A66", "LW": "cWW"
        assertTrue(rawContains(rawText(c), "\"nt1\":\\s*\"B\\.U7\",\\s*\"nt2\":\\s*\"B\\.A66\",.*?\"LW\":\\s*\"cWW\""));
        assertShifted(c, 7, 66);
    }

    @Test
    @DisplayName("2f. RNApolis 4PLX_B: la coppia '{' 6 - '}' 62 della riga cWW (indici compattati) va alle posizioni 6 e 65")
    void shiftRnapolis() throws IOException {
        Case c = CASES_4PLX_B.get(4);
        String cww = rawText(c).lines().filter(l -> l.startsWith("cWW")).findFirst().orElseThrow().split("\\s+")[1];
        // raw text: in the cWW line the character 6 is '{' and the character 62 is '}'
        assertEquals('{', cww.charAt(6));
        assertEquals('}', cww.charAt(62));

        ChainReference ref = reference(F_4PLX, "B");
        ExtendedRNASecondaryStructure in = parse(c);
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, c.tool(), ref);
        // The compacted index 62 is the 63rd modelled residue; the first 55 are positions 1-55, the others skip 56-58,
        // so compacted index i >= 55 is reference position i + 4: 62 -> 66 (author number 66), 6 -> 7.
        boolean found = false;
        for (Pair p : out.getPairs()) {
            if (p.getPos1() == 6 && p.getPos2() == 65) {
                found = true;
                assertEquals(7, p.getResidue1().getAuthSeqId());
                assertEquals(66, p.getResidue2().getAuthSeqId());
            }
        }
        assertTrue(found, "pair (6, 65)");
        assertTrue(in.getPairs().stream().anyMatch(p -> p.getPos1() == 6 && p.getPos2() == 62), "the compacted pair was (6, 62)");
        assertTrue(out.getPairs().stream().noneMatch(p -> p.getPos1() == 6 && p.getPos2() == 62));
    }

    // ------------------------------------------------------------------ //
    //  3. 2K95 chain A, all seven tools                                   //
    // ------------------------------------------------------------------ //

    /** Author number -> reference position for 2K95 chain A, from the file: 93-121 -> 1-29, 166-184 -> 30-48. */
    private static int expectedPosition2k95(int authSeqId) {
        return authSeqId <= 121 ? authSeqId - 92 : authSeqId - 136;
    }

    @Test
    @DisplayName("3. 2K95 catena A, sette tool: proprietà come in 1 e residui a cavallo del salto (121 -> 29, 166 -> 30) mappati bene")
    void allToolsOn2k95ChainA() throws IOException {
        ChainReference ref = reference(F_2K95, "A");
        assertEquals(48, ref.length());
        assertEquals(29, ref.findByAuthor(121, null).orElseThrow().position());
        assertEquals(30, ref.findByAuthor(166, null).orElseThrow().position());

        for (Case c : CASES_2K95_A) {
            ExtendedRNASecondaryStructure in = parse(c);
            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, c.tool(), ref);
            assertAligned(c.tool(), in, out, ref);

            // independent of the reference: every side is at the position given by the numbering of the file
            for (Pair p : out.getPairs()) {
                assertEquals(expectedPosition2k95(p.getResidue1().getAuthSeqId()) - 1, p.getPos1(), c.toString());
                assertEquals(expectedPosition2k95(p.getResidue2().getAuthSeqId()) - 1, p.getPos2(), c.toString());
            }

            // the pair 93-121 (first residue to the last of the first segment): positions 0 and 28 in every tool
            Pair first = findByAuthorNumbers(out, 93, 121);
            assertNotNull(first, c + ": pair 93-121");
            assertEquals(0, positionOf(first, 93));
            assertEquals(28, positionOf(first, 121));
        }
        // raw text: the pair 93-121 is in the tool files (Barnaba "G_93_0 C_121_0 WCc", mc-annotate "A93-A121 : G-C")
        assertTrue(rawContains(rawText(CASES_2K95_A.get(0)), "^G_93_0\\s+C_121_0\\s+WCc"));
        assertTrue(rawContains(rawText(CASES_2K95_A.get(3)), "^A93-A121 : G-C Ww/Ww"));

        // a residue after the jump, in every tool that has author numbers: some pair has a side 166-184 at positions 29-47
        for (Case c : CASES_2K95_A) {
            if (c.tool() == ToolType.RNAPOLIS) continue;
            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(parse(c), c.tool(), ref);
            assertTrue(
                out.getPairs().stream().anyMatch(p -> p.getResidue1().getAuthSeqId() >= 166 || p.getResidue2().getAuthSeqId() >= 166),
                c + ": a pair after the jump"
            );
        }
    }

    // ------------------------------------------------------------------ //
    //  4. 4PLX chain A, RNAview                                           //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("4. 4PLX catena A (nessun non modellato) con RNAview: proprietà come in 1")
    void rnaviewOn4plxChainA() throws IOException {
        ChainReference ref = reference(F_4PLX, "A");
        Case c = new Case(ToolType.RNAVIEW, "rnaview/4PLX_A.pdb.out");
        ExtendedRNASecondaryStructure in = parse(c);
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, c.tool(), ref);
        assertEquals(76, ref.length());
        assertTrue(ref.residues().stream().allMatch(ReferenceResidue::modelled), "chain A has no unmodelled residue");
        assertAligned(c.tool(), in, out, ref);
    }

    // ------------------------------------------------------------------ //
    //  5. Discarded pairs (synthetic structures, reference 4PLX chain B)   //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("5. Coppie scartate: residuo non modellato (57), numero assente (999), catena diversa, numero nullo; le valide restano")
    void discardedPairs() throws IOException {
        ChainReference ref = reference(F_4PLX, "B");

        Pair unmodelled = pairOf(0, 1, 10, 57, "B", "B"); // 57 has no coordinates in chain B
        Pair missing = pairOf(2, 3, 10, 999, "B", "B"); // 999 is not in the reference
        Pair otherChain = pairOf(4, 5, 10, 20, "B", "Z"); // chain Z is not the reference chain
        Pair nullNumber = pairOf(6, 7, 10, null, "B", "B"); // no author number
        Pair noIdentity = new Pair.Builder().setPos1(8).setPos2(9).setType(BondType.LEONTIS_WESTHOF_cWW).build();
        Pair firstBad = pairOf(10, 11, 58, 20, "B", "B"); // one side unmodelled (58), the other valid
        Pair secondBad = pairOf(12, 13, 20, 999, "B", "B"); // one side valid, the other not in the reference
        Pair valid = pairOf(14, 15, 10, 20, "B", "B");
        Pair validNoChain = pairOf(16, 17, 30, 40, null, null); // Barnaba and FR3D have no chain: not checked

        for (Pair bad : List.of(unmodelled, missing, otherChain, nullNumber, noIdentity, firstBad, secondBad)) {
            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(structureOf(bad, valid), ToolType.FR3D, ref);
            assertEquals(1, out.getPairs().size(), "the invalid pair is dropped whole, the valid one stays");
            Pair kept = out.getPairs().get(0);
            assertEquals(9, kept.getPos1());
            assertEquals(19, kept.getPos2());
        }

        // all together, with the valid ones in the middle: order kept
        ExtendedRNASecondaryStructure all = ReferenceReindexer.reindex(
            structureOf(unmodelled, valid, missing, otherChain, validNoChain, nullNumber, noIdentity, firstBad, secondBad),
            ToolType.FR3D,
            ref
        );
        assertEquals(2, all.getPairs().size());
        assertEquals(9, all.getPairs().get(0).getPos1());
        assertEquals(19, all.getPairs().get(0).getPos2());
        assertEquals(29, all.getPairs().get(1).getPos1());
        assertEquals(39, all.getPairs().get(1).getPos2());
        assertNull(all.getPairs().get(1).getResidue1().getAuthAsymId(), "no chain invented");
        // the sequence is the reference one even when pairs are lost
        assertEquals(ref.sequence(), all.getSequence());
    }

    // ------------------------------------------------------------------ //
    //  6. Insertion codes                                                 //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("6a. 5LZA catena v, tool che non riporta il codice: il numero 17 è ambiguo e le coppie che lo usano sono scartate; 17A non è raggiungibile senza codice")
    void insertionCodeInRealReference() throws IOException {
        ChainReference ref = reference(F_5LZA_V, "v");
        // Checked on the file (see ChainReferenceReaderTest): position 17 = author 17 without code, position 18 =
        // author 17 with code A, position 19 = author 18, position 20 = author 19. A tool that does not report the
        // codes cannot say which of the two residues numbered 17 it means.
        assertEquals("A", ref.residueAt(18).insertionCode());
        ExtendedRNASecondaryStructure in = structureOf(
            pairOf(0, 1, 17, 18, "v", "v"),
            pairOf(2, 3, 18, 17, null, null),
            pairOf(4, 5, 18, 19, "v", "v")
        );
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, ToolType.FR3D, ref);

        assertEquals(1, out.getPairs().size(), "the two pairs with number 17 are discarded");
        assertEquals(18, out.getPairs().get(0).getPos1());
        assertEquals(19, out.getPairs().get(0).getPos2());
        assertNull(out.getPairs().get(0).getResidue1().getInsertionCode(), "the tool reported no code");
    }

    @Test
    @DisplayName("6b. Riferimento sintetico, tool che non riporta il codice: un numero che esiste solo con codice fa scartare la coppia; con e senza codice è ambiguo e la scarta")
    void insertionCodeSyntheticReference() {
        // positions 1-6 have author numbers 1, 2, 3, 4, 5 with code A, 6: number 5 exists only with a code
        List<ReferenceResidue> onlyCode = new ArrayList<>();
        for (int i = 1; i <= 6; i++) {
            onlyCode.add(new ReferenceResidue(i, "A", 'A', true, i, i == 5 ? "A" : null));
        }
        ChainReference refOnlyCode = new ChainReference("A", 1, ReferenceSource.PDB, onlyCode);
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(
            structureOf(pairOf(0, 1, 5, 2, "A", "A"), pairOf(2, 3, 2, 3, "A", "A")),
            ToolType.FR3D,
            refOnlyCode
        );
        assertEquals(1, out.getPairs().size(), "the pair with number 5 is discarded");
        assertEquals(1, out.getPairs().get(0).getPos1());
        assertEquals(2, out.getPairs().get(0).getPos2());

        // number 5 both without code (position 5) and with code A (position 6): it is ambiguous, no residue is chosen
        List<ReferenceResidue> both = new ArrayList<>();
        for (int i = 1; i <= 6; i++) {
            both.add(new ReferenceResidue(i, "A", 'A', true, i <= 5 ? i : 5, i == 6 ? "A" : null));
        }
        ChainReference refBoth = new ChainReference("A", 1, ReferenceSource.PDB, both);
        ExtendedRNASecondaryStructure out2 = ReferenceReindexer.reindex(
            structureOf(pairOf(0, 1, 5, 2, "A", "A"), pairOf(2, 3, 5, 3, "A", "A")),
            ToolType.FR3D,
            refBoth
        );
        assertTrue(out2.getPairs().isEmpty(), "both pairs use number 5");
    }

    // ------------------------------------------------------------------ //
    //  7. RNApolis                                                        //
    // ------------------------------------------------------------------ //

    /** Pairs (i, j) of the characters of a dot-bracket line: ( ) [ ] { } < > and A-Z with a-z. */
    private static List<int[]> bracketPairs(String line) {
        Map<Character, Character> closeToOpen = Map.of(')', '(', ']', '[', '}', '{', '>', '<');
        Map<Character, List<Integer>> stacks = new java.util.HashMap<>();
        List<int[]> pairs = new ArrayList<>();
        for (int i = 0; i < line.length(); i++) {
            char ch = line.charAt(i);
            if (closeToOpen.containsKey(ch)) {
                pairs.add(new int[] { stacks.get(closeToOpen.get(ch)).remove(stacks.get(closeToOpen.get(ch)).size() - 1), i });
            } else if ("([{<".indexOf(ch) >= 0 || Character.isUpperCase(ch)) {
                stacks.computeIfAbsent(ch, k -> new ArrayList<>()).add(i);
            } else if (Character.isLowerCase(ch)) {
                List<Integer> st = stacks.get(Character.toUpperCase(ch));
                pairs.add(new int[] { st.remove(st.size() - 1), i });
            }
        }
        return pairs;
    }

    @Test
    @DisplayName("7a. RNApolis 4PLX_B con il riferimento 4PLX.cif B: 73 modellati = 73 residui del file; le coppie vanno ai residui modellati")
    void rnapolisOn4plxChainB() throws IOException {
        Case c = CASES_4PLX_B.get(4);
        ChainReference ref = reference(F_4PLX, "B");
        ExtendedRNASecondaryStructure in = parse(c);
        // raw text: the sequence line has 73 letters, 76 - 3 unmodelled
        String seq = rawText(c).lines().filter(l -> l.startsWith("seq ")).findFirst().orElseThrow().split("\\s+")[1];
        assertEquals(73, seq.length());
        assertEquals(73, ref.residues().stream().filter(ReferenceResidue::modelled).count());

        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, c.tool(), ref);
        assertAligned(c.tool(), in, out, ref);

        // compacted index i -> reference position: 1-55 for i < 55, then skip 56-58 (position i + 4, author = position)
        // (checked on the file: author numbers 1-55 and 59-76)
        // every cWW bracket pair of the raw dot-bracket line is a canonical pair of the result, at the shifted positions
        String cww = rawText(c).lines().filter(l -> l.startsWith("cWW")).findFirst().orElseThrow().split("\\s+")[1];
        Set<String> expected = new HashSet<>();
        for (int[] bp : bracketPairs(cww)) {
            expected.add((bp[0] < 55 ? bp[0] : bp[0] + 3) + "-" + (bp[1] < 55 ? bp[1] : bp[1] + 3));
        }
        Set<String> actual = new HashSet<>();
        for (Pair p : out.getCanonical()) {
            actual.add(Math.min(p.getPos1(), p.getPos2()) + "-" + Math.max(p.getPos1(), p.getPos2()));
        }
        assertEquals(23, expected.size());
        assertEquals(expected, actual);

        // three pairs, by hand from the bracket line (indices 1-based +1, then the gap): (1,53) -> author 2,54;
        // (36,72) -> 37,76; (45,63) -> 46,67
        for (int[] hand : new int[][] { { 2, 54 }, { 37, 76 }, { 46, 67 } }) {
            Pair p = findByAuthorNumbers(out, hand[0], hand[1]);
            assertNotNull(p, hand[0] + "-" + hand[1]);
            assertEquals(hand[0] - 1, positionOf(p, hand[0]));
            assertEquals(hand[1] - 1, positionOf(p, hand[1]));
            assertEquals(BondType.LEONTIS_WESTHOF_cWW, p.getType());
        }
        // the ResidueId come from the reference: number, chain and residue name
        for (Pair p : out.getPairs()) {
            for (ResidueId id : List.of(p.getResidue1(), p.getResidue2())) {
                assertEquals("B", id.getAuthAsymId());
                assertNull(id.getInsertionCode());
                ReferenceResidue rr = ref.findByAuthor(id.getAuthSeqId(), null).orElseThrow();
                assertEquals(rr.residueName(), id.getResidueName());
            }
        }
    }

    @Test
    @DisplayName("7b. RNApolis con un riferimento di lunghezza modellata diversa (4PLX catena A: 76) lancia IllegalArgumentException con i due numeri")
    void rnapolisLengthMismatch() throws IOException {
        Case c = CASES_4PLX_B.get(4);
        ChainReference refA = reference(F_4PLX, "A"); // 76 modelled residues; the RNApolis file of chain B has 73
        IllegalArgumentException e = assertThrows(
            IllegalArgumentException.class,
            () -> ReferenceReindexer.reindex(parse(c), ToolType.RNAPOLIS, refA)
        );
        assertTrue(e.getMessage().contains("73") && e.getMessage().contains("76"), e.getMessage());

        // a structure without sequence cannot be aligned either
        IllegalArgumentException noSeq = assertThrows(
            IllegalArgumentException.class,
            () -> ReferenceReindexer.reindex(new ExtendedRNASecondaryStructure.Builder().build(), ToolType.RNAPOLIS, refA)
        );
        assertTrue(noSeq.getMessage().contains("76"), noSeq.getMessage());
    }

    // ------------------------------------------------------------------ //
    //  8. End to end: exporters and enricher                              //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("8. BPSEQ canonico e esteso della struttura riallineata: 76 righe, partner 0 in 56-58, simmetria; l'enricher conserva i campi label")
    void endToEnd() throws IOException {
        ChainReference ref = reference(F_4PLX, "B");
        BpseqExporter exporter = new BpseqExporter();
        for (Case c : List.of(CASES_4PLX_B.get(0), CASES_4PLX_B.get(4), CASES_4PLX_B.get(1))) {
            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(parse(c), c.tool(), ref);

            List<String> rows = exporter.printCanonicalBPSEQ(out).lines().toList();
            assertEquals(76, rows.size(), c.toString());
            int[] partner = new int[76];
            for (int i = 0; i < 76; i++) {
                String[] cols = rows.get(i).split(" ");
                assertEquals(String.valueOf(i + 1), cols[0]);
                partner[i] = Integer.parseInt(cols[2]);
            }
            for (int unmodelled : List.of(56, 57, 58)) {
                assertEquals(0, partner[unmodelled - 1], c + ": position " + unmodelled);
            }
            for (int i = 0; i < 76; i++) {
                if (partner[i] != 0) {
                    assertEquals(i + 1, partner[partner[i] - 1], c + ": row " + (i + 1) + " is not symmetric");
                }
            }
            assertTrue(java.util.Arrays.stream(partner).anyMatch(p -> p != 0), c + ": some canonical pair");

            List<String> extended = exporter.printExtendedBPSEQ(out).lines().toList();
            assertEquals(77, extended.size(), "header + 76 data rows");

            // integration with the enricher: the label fields set by the reindexer are kept
            EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(out, c.tool());
            assertFalse(enriched.getBasePairInteractions().isEmpty());
            for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
                for (ResidueId id : List.of(bp.getFirstResidue(), bp.getSecondResidue())) {
                    assertEquals("B", id.getLabelAsymId());
                    // 4PLX chain B: author number = reference position (script on the file)
                    assertEquals(id.getAuthSeqId(), id.getLabelSeqId());
                }
            }
            enriched.getResidueByPosition().forEach((pos, id) -> assertEquals(pos + 1, id.getLabelSeqId()));
        }
    }

    // ------------------------------------------------------------------ //
    //  9. Label fields by reference source                                //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("9. Campi label: con SEQRES labelSeqId = posizione e labelAsymId del riferimento; PDB: null; CIF senza SEQRES: solo labelAsymId")
    void labelFields() throws IOException {
        Case c = CASES_4PLX_B.get(1); // bpnet 4PLX_B

        // mmCIF with SEQRES: label_asym_id of chain B is "B" (checked on _struct_asym / _atom_site of 4PLX.cif)
        ChainReference withSeqres = reference(F_4PLX, "B");
        assertEquals(ReferenceSource.MMCIF_WITH_SEQRES, withSeqres.source());
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(parse(c), c.tool(), withSeqres);
        for (Pair p : out.getPairs()) {
            assertEquals(p.getPos1() + 1, p.getResidue1().getLabelSeqId());
            assertEquals(p.getPos2() + 1, p.getResidue2().getLabelSeqId());
            assertEquals("B", p.getResidue1().getLabelAsymId());
            assertEquals("B", p.getResidue2().getLabelAsymId());
            assertEquals("B", p.getResidue1().getAuthAsymId(), "the author chain is the tool's");
        }

        // PDB: there is no label at all
        ChainReference pdb = reference(F_PDB, "B");
        assertEquals(ReferenceSource.PDB, pdb.source());
        assertEquals(73, pdb.length());
        ExtendedRNASecondaryStructure outPdb = ReferenceReindexer.reindex(parse(c), c.tool(), pdb);
        assertEquals(73, outPdb.getSequence().length());
        for (Pair p : outPdb.getPairs()) {
            for (ResidueId id : List.of(p.getResidue1(), p.getResidue2())) {
                assertNull(id.getLabelSeqId());
                assertNull(id.getLabelAsymId());
            }
            // the positions are the ordinal of the PDB: author number 59 is position 56
            assertEquals(pdb.residueAt(p.getPos1() + 1).authSeqId(), p.getResidue1().getAuthSeqId());
            assertEquals(pdb.residueAt(p.getPos2() + 1).authSeqId(), p.getResidue2().getAuthSeqId());
        }

        // mmCIF without SEQRES: no label_seq_id, but the label_asym_id is there (BioJava's Chain.getId(): "B")
        ChainReference noSeqres = reference(F_NO_SEQRES, "B");
        assertEquals(ReferenceSource.MMCIF_WITHOUT_SEQRES, noSeqres.source());
        assertEquals("B", noSeqres.labelAsymId());
        ExtendedRNASecondaryStructure outNo = ReferenceReindexer.reindex(parse(c), c.tool(), noSeqres);
        for (Pair p : outNo.getPairs()) {
            for (ResidueId id : List.of(p.getResidue1(), p.getResidue2())) {
                assertNull(id.getLabelSeqId());
                assertEquals("B", id.getLabelAsymId());
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  10. Fields copied, input untouched                                 //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("10. Gli altri campi delle coppie sono copiati, headerInfo è copiata e la struttura di ingresso non è modificata")
    void fieldsCopiedAndInputUntouched() throws IOException {
        ChainReference ref = reference(F_4PLX, "B");
        for (Case c : CASES_4PLX_B) {
            ExtendedRNASecondaryStructure in = parse(c);
            List<Pair> pairsBefore = new ArrayList<>(in.getPairs());
            List<Pair> canonicalBefore = new ArrayList<>(in.getCanonical());
            String sequenceBefore = in.getSequence();
            Map<String, String> headerBefore = Map.copyOf(in.getHeaderInfo());
            List<int[]> positionsBefore = in.getPairs().stream().map(p -> new int[] { p.getPos1(), p.getPos2() }).toList();

            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, c.tool(), ref);

            assertEquals(pairsBefore.size(), out.getPairs().size(), c.toString());
            for (int k = 0; k < pairsBefore.size(); k++) {
                Pair i = pairsBefore.get(k);
                Pair o = out.getPairs().get(k);
                assertEquals(i.getType(), o.getType());
                assertEquals(i.getNucleotide1(), o.getNucleotide1());
                assertEquals(i.getNucleotide2(), o.getNucleotide2());
                assertEquals(i.getFirstEdge(), o.getFirstEdge());
                assertEquals(i.getSecondEdge(), o.getSecondEdge());
                assertEquals(i.getCisTransOrientation(), o.getCisTransOrientation());
                assertEquals(i.getStrandOrientation(), o.getStrandOrientation());
                assertEquals(i.getSaengerClassification(), o.getSaengerClassification());
                assertEquals(i.getStackingTopology(), o.getStackingTopology());
            }
            assertEquals(headerBefore, out.getHeaderInfo(), c.toString());

            // the input: same lists, same elements by identity, same sequence, same positions
            assertEquals(pairsBefore.size(), in.getPairs().size());
            for (int k = 0; k < pairsBefore.size(); k++) {
                assertSame(pairsBefore.get(k), in.getPairs().get(k));
                assertEquals(positionsBefore.get(k)[0], in.getPairs().get(k).getPos1());
                assertEquals(positionsBefore.get(k)[1], in.getPairs().get(k).getPos2());
            }
            assertEquals(canonicalBefore.size(), in.getCanonical().size());
            for (int k = 0; k < canonicalBefore.size(); k++) {
                assertSame(canonicalBefore.get(k), in.getCanonical().get(k));
            }
            assertEquals(sequenceBefore, in.getSequence());
            assertEquals(headerBefore, in.getHeaderInfo());
            // and the canonical list of the result follows the cWW pairs of the result
            assertEquals(
                out.getPairs().stream().filter(p -> p.getType().isCanonical()).count(),
                out.getCanonical().size()
            );
        }
    }

    // ------------------------------------------------------------------ //
    //  11. Null arguments                                                 //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("11. Argomenti null: NullPointerException con il nome dell'argomento")
    void nullArguments() throws IOException {
        ChainReference ref = reference(F_4PLX, "B");
        ExtendedRNASecondaryStructure s = structureOf();
        assertEquals("structure", assertThrows(NullPointerException.class, () -> ReferenceReindexer.reindex(null, ToolType.BPNET, ref)).getMessage());
        assertEquals("toolType", assertThrows(NullPointerException.class, () -> ReferenceReindexer.reindex(s, null, ref)).getMessage());
        assertEquals("reference", assertThrows(NullPointerException.class, () -> ReferenceReindexer.reindex(s, ToolType.BPNET, null)).getMessage());
    }

    // ------------------------------------------------------------------ //
    //  12. Insertion codes reported or unknown                            //
    // ------------------------------------------------------------------ //
    //
    // 5LZA chain v, checked on the text of the fixture (_pdbx_poly_seq_scheme): seq_id 17 = C, author 17 without
    // code; seq_id 18 = U, author 17 with code A; seq_id 19 = G, author 18. Zero-based positions 16, 17 and 18.
    // Every other author number of the first 16 residues is equal to its seq_id.

    /** A cWW pair of two residues given by author number and insertion code ({@code null} for none). */
    private static Pair pairWithCodes(int pos1, int pos2, int auth1, String code1, int auth2, String code2) {
        return new Pair.Builder()
            .setPos1(pos1)
            .setPos2(pos2)
            .setType(BondType.LEONTIS_WESTHOF_cWW)
            .setResidue1(new ResidueId.Builder().setAuthSeqId(auth1).setInsertionCode(code1).build())
            .setResidue2(new ResidueId.Builder().setAuthSeqId(auth2).setInsertionCode(code2).build())
            .build();
    }

    private static ExtendedRNASecondaryStructure structureWithCodes(boolean reportsInsertionCodes, Pair... pairs) {
        ExtendedRNASecondaryStructure.Builder b = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("AAAA")
            .setReportsInsertionCodes(reportsInsertionCodes);
        for (Pair p : pairs) {
            b.addPair(p);
        }
        return b.build();
    }

    private static void assertPositions(Pair p, int pos1, int pos2) {
        assertEquals(pos1, p.getPos1(), "pos1");
        assertEquals(pos2, p.getPos2(), "pos2");
    }

    /** Synthetic reference of six residues, author numbers and codes given position by position. */
    private static ChainReference syntheticReference(int[] numbers, String[] codes) {
        List<ReferenceResidue> residues = new ArrayList<>();
        for (int i = 0; i < numbers.length; i++) {
            residues.add(new ReferenceResidue(i + 1, "A", 'A', true, numbers[i], codes[i]));
        }
        return new ChainReference("A", 1, ReferenceSource.PDB, residues);
    }

    @Test
    @DisplayName("12a. 5LZA catena v, tool che riporta il codice: 17 senza codice e 18 vanno alle posizioni 16 e 18; il codice resta null")
    void reportedNoCodeIsExact() throws IOException {
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(
            structureWithCodes(true, pairWithCodes(0, 1, 17, null, 18, null)),
            ToolType.X3DNA,
            reference(F_5LZA_V, "v")
        );
        assertEquals(1, out.getPairs().size());
        assertPositions(out.getPairs().get(0), 16, 18);
        assertNull(out.getPairs().get(0).getResidue1().getInsertionCode());
    }

    @Test
    @DisplayName("12b. 5LZA catena v, codice A: 17A va alla posizione 17; 17 e 17A non finiscono mai sulla stessa posizione")
    void reportedCodeIsExact() throws IOException {
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(
            structureWithCodes(true, pairWithCodes(0, 1, 17, "A", 2, null), pairWithCodes(2, 3, 17, null, 17, "A")),
            ToolType.X3DNA,
            reference(F_5LZA_V, "v")
        );
        assertEquals(2, out.getPairs().size());
        assertPositions(out.getPairs().get(0), 17, 1);
        assertEquals(17, out.getPairs().get(0).getResidue1().getAuthSeqId());
        assertEquals("A", out.getPairs().get(0).getResidue1().getInsertionCode());
        assertPositions(out.getPairs().get(1), 16, 17);
    }

    @Test
    @DisplayName("12c. 5LZA catena v, codice B che nel riferimento non c'è: la coppia è scartata, le valide restano")
    void unknownCodeDiscardsThePair() throws IOException {
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(
            structureWithCodes(true, pairWithCodes(0, 1, 17, "B", 2, null), pairWithCodes(2, 3, 18, null, 3, null)),
            ToolType.X3DNA,
            reference(F_5LZA_V, "v")
        );
        assertEquals(1, out.getPairs().size(), "the pair with 17B is discarded");
        assertPositions(out.getPairs().get(0), 18, 2);
    }

    @Test
    @DisplayName("12d. 5LZA catena v, tool che non riporta il codice: il numero 17 è ambiguo e la coppia è scartata; le altre restano")
    void ambiguousNumberWithoutReportedCodesDiscardsThePair() throws IOException {
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(
            structureWithCodes(false, pairWithCodes(0, 1, 17, null, 2, null), pairWithCodes(2, 3, 18, null, 3, null)),
            ToolType.FR3D,
            reference(F_5LZA_V, "v")
        );
        assertEquals(1, out.getPairs().size(), "the pair with the ambiguous number is discarded");
        assertPositions(out.getPairs().get(0), 18, 2);
    }

    @Test
    @DisplayName("12e. 5LZA catena v, flag false ma residuo con codice A: vale la chiave esatta, posizione 17")
    void codeOfTheResidueWinsOverTheFlag() throws IOException {
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(
            structureWithCodes(false, pairWithCodes(0, 1, 17, "A", 2, null)),
            ToolType.FR3D,
            reference(F_5LZA_V, "v")
        );
        assertEquals(1, out.getPairs().size());
        assertPositions(out.getPairs().get(0), 17, 1);
    }

    @Test
    @DisplayName("12f. Riferimento sintetico: un numero che esiste solo con codice, chiesto senza codice, fa scartare la coppia con o senza flag")
    void numberOnlyWithCodeAskedWithoutCode() {
        // positions 1-6: author numbers 1, 2, 3, 4, 5 with code A, 6
        ChainReference ref = syntheticReference(new int[] { 1, 2, 3, 4, 5, 6 }, new String[] { null, null, null, null, "A", null });
        for (boolean flag : new boolean[] { true, false }) {
            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(
                structureWithCodes(flag, pairWithCodes(0, 1, 5, null, 2, null), pairWithCodes(2, 3, 2, null, 3, null)),
                ToolType.FR3D,
                ref
            );
            assertEquals(1, out.getPairs().size(), "flag " + flag);
            assertPositions(out.getPairs().get(0), 1, 2);
        }
    }

    @Test
    @DisplayName("12g. Riferimento sintetico con 5 e 5A: con il flag vanno a posizioni distinte, senza flag e senza codice la coppia è scartata")
    void numberWithAndWithoutCode() {
        // positions 1-6: author numbers 1, 2, 3, 4, 5, 5 with code A
        ChainReference ref = syntheticReference(new int[] { 1, 2, 3, 4, 5, 5 }, new String[] { null, null, null, null, null, "A" });
        ExtendedRNASecondaryStructure reported = ReferenceReindexer.reindex(
            structureWithCodes(true, pairWithCodes(0, 1, 5, null, 2, null), pairWithCodes(2, 3, 5, "A", 3, null)),
            ToolType.X3DNA,
            ref
        );
        assertEquals(2, reported.getPairs().size());
        assertPositions(reported.getPairs().get(0), 4, 1);
        assertPositions(reported.getPairs().get(1), 5, 2);

        ExtendedRNASecondaryStructure unknown = ReferenceReindexer.reindex(
            structureWithCodes(false, pairWithCodes(0, 1, 5, null, 2, null), pairWithCodes(2, 3, 2, null, 3, null)),
            ToolType.FR3D,
            ref
        );
        assertEquals(1, unknown.getPairs().size(), "number 5 is ambiguous");
        assertPositions(unknown.getPairs().get(0), 1, 2);
    }

    @Test
    @DisplayName("12h. Cinque tool su 2K95 catena A: la struttura letta non dichiara di riportare i codici di inserzione")
    void toolsThatDoNotReportInsertionCodes() throws IOException {
        for (Case c : CASES_2K95_A) {
            if (c.tool() == ToolType.MCANNOTATE) {
                // the format declares it: mc-annotate writes the code of every residue that has one
                assertTrue(parse(c).reportsInsertionCodes(), c.toString());
            } else if (c.tool() != ToolType.X3DNA) {
                assertFalse(parse(c).reportsInsertionCodes(), c.toString());
            }
        }
        assertEquals(7, CASES_2K95_A.size());
    }

    @Test
    @DisplayName("12i. SINTETICO, identificativi DSSR su 5LZA catena v: v.C17 e v.U17^A vanno alle posizioni 16 e 17")
    void dssrIdentifiersOnTheReference() throws Exception {
        // Synthetic input built from real DSSR identifier forms; the residues and their names are those of the fixture
        String json =
            "{\"num_pairs\": 3, \"pairs\": [" +
            "{\"index\": 1, \"nt1\": \"v.C17\", \"nt2\": \"v.G2\", \"LW\": \"cWW\"}, " +
            "{\"index\": 2, \"nt1\": \"v.U17^A\", \"nt2\": \"v.G4\", \"LW\": \"cWW\"}, " +
            "{\"index\": 3, \"nt1\": \"v.G18\", \"nt2\": \"v.C3\", \"LW\": \"cWW\"}], \"program\": \"synthetic\"}";
        ExtendedRNASecondaryStructure parsed = ParserFactory
            .getParser(ToolType.X3DNA)
            .parse(new java.io.ByteArrayInputStream(json.getBytes(StandardCharsets.UTF_8)));
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(parsed, ToolType.X3DNA, reference(F_5LZA_V, "v"));

        assertEquals(3, out.getPairs().size());
        assertPositions(out.getPairs().get(0), 16, 1);
        assertPositions(out.getPairs().get(1), 17, 3);
        assertEquals("A", out.getPairs().get(1).getResidue1().getInsertionCode());
        assertPositions(out.getPairs().get(2), 18, 2);
    }

    // ------------------------------------------------------------------ //
    //  13. The letters of the tool against the ones of the reference      //
    // ------------------------------------------------------------------ //
    //
    // SYNTHETIC: a reference of N residues A with author number = position, and pairs built by hand. A residue is
    // written as its position and the letter of the tool, such as 3G.

    private static ChainReference referenceOfA(int length) {
        List<ReferenceResidue> residues = new ArrayList<>();
        for (int i = 1; i <= length; i++) {
            residues.add(new ReferenceResidue(i, "A", 'A', true, i, null));
        }
        return new ChainReference("X", 1, ReferenceSource.PDB, residues);
    }

    /** A structure whose pairs are written {@code 1A-2G}: position and letter of the tool, for the two sides. */
    private static ExtendedRNASecondaryStructure letters(int length, String... pairs) {
        ExtendedRNASecondaryStructure.Builder b = new ExtendedRNASecondaryStructure.Builder().setSequence("A".repeat(length));
        for (String pair : pairs) {
            String[] sides = pair.split("-");
            int n1 = Integer.parseInt(sides[0].replaceAll("\\D", ""));
            int n2 = Integer.parseInt(sides[1].replaceAll("\\D", ""));
            b.addPair(
                new Pair.Builder()
                    .setPos1(n1 - 1)
                    .setPos2(n2 - 1)
                    .setType(BondType.LEONTIS_WESTHOF_cWW)
                    .setNucleotide1(sides[0].replaceAll("\\d", ""))
                    .setNucleotide2(sides[1].replaceAll("\\d", ""))
                    .setResidue1(new ResidueId.Builder().setAuthSeqId(n1).build())
                    .setResidue2(new ResidueId.Builder().setAuthSeqId(n2).build())
                    .build()
            );
        }
        return b.build();
    }

    private record Run(ExtendedRNASecondaryStructure out, List<String> warnings) {}

    /** Reindexes and collects the {@code WARN} messages of the reindexer. */
    private static Run run(ExtendedRNASecondaryStructure in, ToolType tool, ChainReference ref) {
        Logger logger = (Logger) LoggerFactory.getLogger(ReferenceReindexer.class);
        ListAppender<ILoggingEvent> appender = new ListAppender<>();
        appender.start();
        logger.addAppender(appender);
        try {
            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, tool, ref);
            return new Run(
                out,
                appender.list.stream().filter(e -> e.getLevel() == Level.WARN).map(ILoggingEvent::getFormattedMessage).toList()
            );
        } finally {
            logger.detachAppender(appender);
        }
    }

    private static void assertOneLetterWarning(Run run, int pairs, String counts, String positions) {
        assertEquals(pairs, run.out().getPairs().size(), "the pairs are kept");
        assertEquals(1, run.warnings().size(), run.warnings().toString());
        String warning = run.warnings().get(0);
        assertTrue(warning.contains(counts + " compared residues have a letter different"), warning);
        assertTrue(warning.endsWith("Positions: " + positions), warning);
    }

    @Test
    @DisplayName("13a. SINTETICO, lettere: 10 residui confrontati e 2 discordi (20%) → IllegalArgumentException con strumento, catena e numeri; la causa della residue map solo per Barnaba")
    void lettersAtTheThresholdAreRejected() {
        ExtendedRNASecondaryStructure in = letters(10, "1A-2A", "3G-4A", "5A-6A", "7A-8C", "9A-10A");
        for (ToolType tool : List.of(ToolType.FR3D, ToolType.X3DNA, ToolType.MCANNOTATE, ToolType.BARNABA)) {
            IllegalArgumentException e = assertThrows(IllegalArgumentException.class, () -> ReferenceReindexer.reindex(in, tool, referenceOfA(10)));
            assertTrue(e.getMessage().startsWith(tool + " on chain X: 2 of the 10 compared residues"), e.getMessage());
            assertEquals(tool == ToolType.BARNABA, e.getMessage().contains("residue map"), e.getMessage());
        }
    }

    @Test
    @DisplayName("13b. SINTETICO, lettere: 10 confrontati e 1 discorde → un WARN e coppie tenute; nessun discorde → nessun WARN")
    void lettersBelowThePercentageAreReported() {
        Run one = run(letters(10, "1A-2A", "3G-4A", "5A-6A", "7A-8A", "9A-10A"), ToolType.FR3D, referenceOfA(10));
        assertOneLetterWarning(one, 5, "1 of the 10", "3 (tool G, reference A)");
        assertTrue(one.warnings().get(0).startsWith("FR3D on chain X: "), one.warnings().get(0));

        Run none = run(letters(10, "1A-2A", "3A-4A", "5A-6A", "7A-8A", "9A-10A"), ToolType.FR3D, referenceOfA(10));
        assertEquals(5, none.out().getPairs().size());
        assertEquals(List.of(), none.warnings());
    }

    @Test
    @DisplayName("13c. SINTETICO, lettere: 9 confrontati e 9 discordi → un WARN, sono troppo pochi per rifiutare")
    void fewLettersAreNeverRejected() {
        Run run = run(letters(9, "1G-2G", "3G-4G", "5C-6C", "7U-8U", "9G-1G"), ToolType.FR3D, referenceOfA(9));
        assertOneLetterWarning(
            run,
            5,
            "9 of the 9",
            "1 (tool G, reference A), 2 (tool G, reference A), 3 (tool G, reference A), 4 (tool G, reference A), " +
                "5 (tool C, reference A), 6 (tool C, reference A), 7 (tool U, reference A), 8 (tool U, reference A), 9 (tool G, reference A)"
        );
    }

    @Test
    @DisplayName("13d. SINTETICO, lettere: un residuo discorde in più coppie conta una volta, anche se in un'altra coppia ha la lettera giusta")
    void aResidueInMorePairsCountsOnce() {
        // counted by side they would be 8 of 18
        Run run = run(
            letters(10, "1G-2A", "1G-3A", "1G-4A", "5A-1G", "6A-1G", "1G-7A", "1G-8A", "1G-9A", "1A-10A"),
            ToolType.FR3D,
            referenceOfA(10)
        );
        assertOneLetterWarning(run, 9, "1 of the 10", "1 (tool G, reference A)");
    }

    @Test
    @DisplayName("13e. SINTETICO, lettere: N, una lettera minuscola o assente nello strumento e N nel riferimento non si confrontano")
    void nonStandardLettersAreNotCompared() {
        // without the exclusion 10 residues would be compared and 2 would differ: an error
        Run run = run(letters(10, "1A-2A", "3G-4A", "5A-6A", "7A-8C", "9A-10N"), ToolType.FR3D, referenceOfA(10));
        assertOneLetterWarning(run, 5, "2 of the 9", "3 (tool G, reference A), 8 (tool C, reference A)");
        assertEquals(List.of(), run(letters(4, "1A-2N", "3a-4g", "1A-3GTP"), ToolType.FR3D, referenceOfA(4)).warnings());

        ChainReference refN = new ChainReference(
            "X",
            1,
            ReferenceSource.PDB,
            List.of(new ReferenceResidue(1, "PSU", 'N', true, 1, null), new ReferenceResidue(2, "A", 'A', true, 2, null))
        );
        assertEquals(List.of(), run(letters(2, "1U-2A"), ToolType.FR3D, refN).warnings());
        // no letter at all
        Pair noLetters = new Pair.Builder()
            .setPos1(0)
            .setPos2(1)
            .setType(BondType.LEONTIS_WESTHOF_cWW)
            .setResidue1(new ResidueId.Builder().setAuthSeqId(1).build())
            .setResidue2(new ResidueId.Builder().setAuthSeqId(2).build())
            .build();
        assertEquals(List.of(), run(structureOf(noLetters), ToolType.FR3D, referenceOfA(4)).warnings());
    }

    @Test
    @DisplayName("13f. SINTETICO, lettere: con 11 discordi su 60 il WARN elenca le prime 10 posizioni e dice quante altre ce ne sono")
    void theListOfPositionsIsCut() {
        String[] pairs = new String[30];
        for (int k = 0; k < 30; k++) {
            pairs[k] = (2 * k + 1) + (k < 11 ? "G" : "A") + "-" + (2 * k + 2) + "A";
        }
        Run run = run(letters(60, pairs), ToolType.FR3D, referenceOfA(60));
        StringBuilder positions = new StringBuilder();
        for (int k = 0; k < 10; k++) {
            positions.append(k == 0 ? "" : ", ").append(2 * k + 1).append(" (tool G, reference A)");
        }
        assertOneLetterWarning(run, 30, "11 of the 60", positions + " and 1 more");
    }

    @Test
    @DisplayName("13g. SINTETICO, lettere: contano solo le coppie tenute, una coppia scartata non entra nel confronto")
    void discardedPairsAreNotCompared() {
        // number 99 is not in the reference: the pairs with 3G and 7G are discarded, 8 residues are left, none different
        Run run = run(letters(10, "1A-2A", "3G-99A", "5A-6A", "7G-99A", "9A-10A", "4A-8A"), ToolType.FR3D, referenceOfA(10));
        assertEquals(4, run.out().getPairs().size());
        assertEquals(2, run.warnings().size(), run.warnings().toString());
        assertTrue(run.warnings().stream().allMatch(w -> w.contains("discarded")), run.warnings().toString());
    }

    @Test
    @DisplayName("13h. SINTETICO, lettere: la regola vale anche per RNApolis (errore con 2 su 10, WARN con 1 su 10)")
    void lettersOfRnapolis() {
        IllegalArgumentException e = assertThrows(
            IllegalArgumentException.class,
            () -> ReferenceReindexer.reindex(letters(10, "1A-2A", "3G-4A", "5A-6A", "7A-8C", "9A-10A"), ToolType.RNAPOLIS, referenceOfA(10))
        );
        assertTrue(e.getMessage().startsWith("RNAPOLIS on chain X: 2 of the 10 compared residues"), e.getMessage());

        Run run = run(letters(10, "1A-2A", "3G-4A", "5A-6A", "7A-8A", "9A-10A"), ToolType.RNAPOLIS, referenceOfA(10));
        assertOneLetterWarning(run, 5, "1 of the 10", "3 (tool G, reference A)");
    }

    // ------------------------------------------------------------------ //
    //  14. cis/trans orientation                                          //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("14. 1FJG, x3dna-DSSR e RNAview: l'orientamento letto dallo strumento sopravvive al riallineamento, anche nelle coppie UNKNOWN")
    void cisTransOrientationSurvivesTheAlignment() throws IOException {
        // Counted on the files: 36 LW that are not a family, 7 with 'c' and 13 with 't'; 50 edge pairs with '.' or '?', 28 cis, 22 tran
        assertOrientationsOf(new Case(ToolType.X3DNA, "x3dna-dssr/1FJG_A_1_dssr.json"), 36, 7, 13);
        assertOrientationsOf(new Case(ToolType.RNAVIEW, "rnaview/1FJG_A_1.pdb.out"), 50, 28, 22);
    }

    private static void assertOrientationsOf(Case c, int unknown, int cis, int trans) throws IOException {
        ExtendedRNASecondaryStructure in = parse(c);
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, c.tool(), reference(F_1FJG, "A"));
        assertEquals(in.getPairs().size(), out.getPairs().size(), c + ": every pair is kept");
        for (int k = 0; k < in.getPairs().size(); k++) {
            assertEquals(in.getPairs().get(k).getCisTransOrientation(), out.getPairs().get(k).getCisTransOrientation(), c.toString());
        }
        List<Pair> left = out.getPairs().stream().filter(p -> p.getType() == BondType.UNKNOWN).toList();
        assertEquals(unknown, left.size(), c.toString());
        assertEquals(cis, left.stream().filter(p -> "cis".equals(p.getCisTransOrientation())).count(), c.toString());
        assertEquals(trans, left.stream().filter(p -> "trans".equals(p.getCisTransOrientation())).count(), c.toString());
    }
}
