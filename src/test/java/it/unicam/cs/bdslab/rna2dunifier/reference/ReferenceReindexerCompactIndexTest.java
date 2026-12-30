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
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import java.util.TreeMap;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.CsvSource;
import org.slf4j.LoggerFactory;

/**
 * Tests of {@link ReferenceReindexer} for RNAview and bpnet, whose indices (the assigned numbers of RNAview, the serial
 * number of bpnet) are the ordinal of the residue among the modelled residues of the chain: a pair is identified by
 * that index, and the author chain and number printed by the tool are checked against the ones of the reference. The
 * chain of bpnet must be the one of the reference; the one of RNAview can also be the end of it.
 *
 * <p>The expected values come from the text of the fixtures, read by the small readers of this class (no parser of the
 * project and no BioJava): the base-pair lines of the tool files and the {@code _atom_site} rows of the reduced mmCIF
 * files, which have one {@code C1'} atom for each modelled residue.
 */
@DisplayName("ReferenceReindexer, indice compatto con controllo (RNAview, bpnet)")
class ReferenceReindexerCompactIndexTest {

    private static final String F_1FJG = "mmcif/1FJG_chain_A_C1prime.cif";
    private static final String F_4V9D = "mmcif/4V9D_chain_AV_C1prime.cif";
    private static final String F_5LZA_V = "mmcif/5LZA_chain_v_C1prime.cif";
    private static final String F_4PLX = "mmcif/4PLX.cif";

    private static final String RNAVIEW_1FJG = "rnaview/1FJG_A_1.pdb.out";
    private static final String RNAVIEW_4V9D = "rnaview/4V9D_AV_1.pdb.out";
    private static final String BPNET_5LZA_V = "bpnet/5LZA_v_1-lower.5LZA_v_1-lower.out";
    private static final String BPNET_4PLX_B = "bpnet/4PLX_B.4PLX_B.out";

    /** The numbers of chain A of 1FJG that exist both without and with an insertion code. */
    private static final Set<Integer> NUMBERS_ALSO_WITH_CODE_1FJG = Set.of(129, 190, 1003, 1030, 1361);

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static File resourceFile(String resource) {
        URL url = ReferenceReindexerCompactIndexTest.class.getClassLoader().getResource(resource);
        assertNotNull(url, "Resource not found: " + resource);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static String resourceText(String resource) throws IOException {
        return Files.readString(resourceFile(resource).toPath(), StandardCharsets.UTF_8);
    }

    private static ChainReference reference(String resource, String authChain) throws IOException {
        return ChainReferenceReader.read(resourceFile(resource), authChain);
    }

    private static ExtendedRNASecondaryStructure parse(ToolType tool, InputStream is) throws IOException {
        try (is) {
            return ParserFactory.getParser(tool).parse(is);
        } catch (java.text.ParseException e) {
            throw new IOException(e);
        }
    }

    private static ExtendedRNASecondaryStructure parse(ToolType tool, String path) throws IOException {
        return parse(tool, Files.newInputStream(resourceFile("rna-output/" + path).toPath()));
    }

    private record Run(ExtendedRNASecondaryStructure out, List<String> warnings) {}

    /** Reindexes and collects the {@code WARN} messages of the reindexer. */
    private static Run reindex(ExtendedRNASecondaryStructure in, ToolType tool, ChainReference ref) {
        Logger logger = (Logger) LoggerFactory.getLogger(ReferenceReindexer.class);
        ListAppender<ILoggingEvent> appender = new ListAppender<>();
        appender.start();
        logger.addAppender(appender);
        try {
            ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, tool, ref);
            List<String> warnings = appender.list
                .stream()
                .filter(e -> e.getLevel() == Level.WARN)
                .map(ILoggingEvent::getFormattedMessage)
                .toList();
            return new Run(out, warnings);
        } finally {
            logger.detachAppender(appender);
        }
    }

    /** A modelled residue as the {@code _atom_site} rows of a reduced mmCIF file give it. */
    private record Modelled(int seqId, int number, String code, String residueName) {}

    /** The modelled residues of an author chain, model 1, in sequence order: index = ordinal - 1. */
    private static List<Modelled> modelledResidues(String resource, String authChain) throws IOException {
        List<String> tags = new ArrayList<>();
        TreeMap<Integer, Modelled> bySeqId = new TreeMap<>();
        for (String line : resourceText(resource).lines().toList()) {
            if (line.startsWith("_atom_site.")) {
                tags.add(line.strip().substring("_atom_site.".length()));
            } else if (line.startsWith("ATOM") || line.startsWith("HETATM")) {
                String[] f = line.strip().split("\\s+");
                assertEquals(tags.size(), f.length, line);
                if (!f[tags.indexOf("auth_asym_id")].equals(authChain) || !f[tags.indexOf("pdbx_PDB_model_num")].equals("1")) {
                    continue;
                }
                String code = f[tags.indexOf("pdbx_PDB_ins_code")];
                int seqId = Integer.parseInt(f[tags.indexOf("label_seq_id")]);
                bySeqId.putIfAbsent(
                    seqId,
                    new Modelled(
                        seqId,
                        Integer.parseInt(f[tags.indexOf("auth_seq_id")]),
                        "?".equals(code) || ".".equals(code) ? null : code,
                        f[tags.indexOf("label_comp_id")]
                    )
                );
            }
        }
        return List.copyOf(bySeqId.values());
    }

    /** A base-pair line of RNAview: the two assigned numbers and the two author numbers. */
    private record Row(int index1, int index2, int number1, int number2) {}

    private static final Pattern RNAVIEW_ROW = Pattern.compile(
        "^\\s*(\\d+)_(\\d+),\\s+\\S*:\\s+(-?\\d+)\\s+\\S+-\\S+\\s+(-?\\d+)\\s+\\S*:.*$"
    );

    private static List<Row> rnaviewRows(String path) throws IOException {
        String text = resourceText("rna-output/" + path);
        String block = text.substring(text.indexOf("BEGIN_base-pair") + "BEGIN_base-pair".length(), text.indexOf("END_base-pair"));
        List<Row> rows = new ArrayList<>();
        for (String line : block.lines().filter(l -> !l.isBlank()).toList()) {
            Matcher m = RNAVIEW_ROW.matcher(line);
            assertTrue(m.matches(), line);
            rows.add(
                new Row(Integer.parseInt(m.group(1)), Integer.parseInt(m.group(2)), Integer.parseInt(m.group(3)), Integer.parseInt(m.group(4)))
            );
        }
        return rows;
    }

    /** The index, in the parsed structure, of the pair with these 1-based tool indices. */
    private static int indexOfPair(ExtendedRNASecondaryStructure parsed, int index1, int index2) {
        for (int k = 0; k < parsed.getPairs().size(); k++) {
            Pair p = parsed.getPairs().get(k);
            if (p.getPos1() == index1 - 1 && p.getPos2() == index2 - 1) {
                return k;
            }
        }
        return fail("pair " + index1 + "_" + index2 + " not parsed");
    }

    /**
     * One side of a pair that was identified: its position, the author data of the reference residue, the residue name
     * of the tool, the chain of the reference and the label fields of an mmCIF file with the full sequence.
     */
    private static void assertSide(
        Pair out,
        Pair in,
        int side,
        int seqId,
        int number,
        String code,
        ChainReference ref,
        String message
    ) {
        int position = side == 1 ? out.getPos1() : out.getPos2();
        ResidueId id = side == 1 ? out.getResidue1() : out.getResidue2();
        ResidueId original = side == 1 ? in.getResidue1() : in.getResidue2();
        assertEquals(seqId - 1, position, message);
        assertEquals(number, id.getAuthSeqId(), message);
        assertEquals(code, id.getInsertionCode(), message);
        assertEquals(ref.authChainId(), id.getAuthAsymId(), message);
        assertEquals(original.getResidueName(), id.getResidueName(), message);
        assertEquals(seqId, id.getLabelSeqId(), message);
        assertEquals(ref.labelAsymId(), id.getLabelAsymId(), message);
        assertEquals(ref.modelNumber(), id.getModelId(), message);
    }

    private static Pair pair(int pos1, int pos2, Integer number1, Integer number2, String chain) {
        return pairWithChains(pos1, pos2, number1, number2, chain, chain);
    }

    private static Pair pairWithChains(int pos1, int pos2, Integer number1, Integer number2, String chain1, String chain2) {
        return new Pair.Builder()
            .setPos1(pos1)
            .setPos2(pos2)
            .setType(BondType.LEONTIS_WESTHOF_cWW)
            .setResidue1(new ResidueId.Builder().setAuthAsymId(chain1).setAuthSeqId(number1).build())
            .setResidue2(new ResidueId.Builder().setAuthAsymId(chain2).setAuthSeqId(number2).build())
            .build();
    }

    /** The only warning is the one of a chain accepted because it is shortened. */
    private static void assertOneShortenedChainWarning(Run run, String read, String referenceChain) {
        assertEquals(1, run.warnings().size(), run.warnings().toString());
        String warning = run.warnings().get(0);
        assertTrue(warning.contains("the tool output has chain " + read + " and the reference chain is " + referenceChain + ":"), warning);
        assertTrue(warning.contains("cannot be told apart with certainty"), warning);
    }

    /** The same pair with no author chain in its two {@link ResidueId}. */
    private static Pair withoutChain(Pair p) {
        return pairWithChains(p.getPos1(), p.getPos2(), p.getResidue1().getAuthSeqId(), p.getResidue2().getAuthSeqId(), null, null);
    }

    private static ExtendedRNASecondaryStructure structureOf(Pair... pairs) {
        ExtendedRNASecondaryStructure.Builder b = new ExtendedRNASecondaryStructure.Builder().setSequence("AAAA");
        for (Pair p : pairs) {
            b.addPair(p);
        }
        return b.build();
    }

    // ------------------------------------------------------------------ //
    //  RNAview 1FJG                                                       //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("RNAview 1FJG catena A: tutte le 1080 coppie tenute, ogni lato sul residuo modellato di quel numero assegnato, codice compreso")
    void rnaview1fjgEveryPairKept() throws IOException {
        List<Modelled> modelled = modelledResidues(F_1FJG, "A");
        assertEquals(1507, modelled.size());
        assertEquals(19, modelled.stream().filter(m -> m.code() != null).count());
        List<Row> rows = rnaviewRows(RNAVIEW_1FJG);
        assertEquals(1080, rows.size());

        ChainReference ref = reference(F_1FJG, "A");
        assertEquals(1522, ref.length());
        ExtendedRNASecondaryStructure in = parse(ToolType.RNAVIEW, RNAVIEW_1FJG);
        assertEquals(1080, in.getPairs().size());
        Run run = reindex(in, ToolType.RNAVIEW, ref);

        assertEquals(1080, run.out().getPairs().size(), "no pair is discarded");
        assertEquals(List.of(), run.warnings());
        assertEquals(ref.sequence(), run.out().getSequence());
        int rowsWithCode = 0;
        for (int k = 0; k < rows.size(); k++) {
            Row row = rows.get(k);
            Modelled first = modelled.get(row.index1() - 1);
            Modelled second = modelled.get(row.index2() - 1);
            assertEquals(row.number1(), first.number(), "the printed number is the one of that modelled residue");
            assertEquals(row.number2(), second.number(), "the printed number is the one of that modelled residue");
            Pair out = run.out().getPairs().get(k);
            String message = row.toString();
            assertSide(out, in.getPairs().get(k), 1, first.seqId(), row.number1(), first.code(), ref, message);
            assertSide(out, in.getPairs().get(k), 2, second.seqId(), row.number2(), second.code(), ref, message);
            if (first.code() != null || second.code() != null) {
                rowsWithCode++;
            }
        }
        assertEquals(16, rowsWithCode);
    }

    @Test
    @DisplayName("RNAview 1FJG: righe 181_188, 179_190, 177_192, 119_183 e 180_189, lato per lato numero, codice e posizione")
    void rnaview1fjgInsertionCodeExamples() throws IOException {
        // raw lines: "181_188, A:   190 C-G   190 A: +/+ cis", "179_190, A:   189 G-U   190 A: W/W cis",
        // "177_192, A:   187 C-U   190 A: W/W cis", "119_183, A:   129 G-C   190 A: W/S tran",
        // "180_189, A:   190 C-G   190 A: +/+ cis"; the tool prints 190 for 190 and for 190A ... 190L
        ChainReference ref = reference(F_1FJG, "A");
        ExtendedRNASecondaryStructure in = parse(ToolType.RNAVIEW, RNAVIEW_1FJG);
        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(in, ToolType.RNAVIEW, ref);
        assertEquals(in.getPairs().size(), out.getPairs().size());

        Object[][] expected = {
            // index1, index2, number1, code1, seq_id1, number2, code2, seq_id2
            { 181, 188, 190, "A", 186, 190, "H", 193 },
            { 179, 190, 189, null, 184, 190, "J", 195 },
            { 177, 192, 187, null, 182, 190, "L", 197 },
            { 119, 183, 129, "A", 124, 190, "C", 188 },
            { 180, 189, 190, null, 185, 190, "I", 194 }
        };
        for (Object[] e : expected) {
            int k = indexOfPair(in, (int) e[0], (int) e[1]);
            Pair o = out.getPairs().get(k);
            String message = e[0] + "_" + e[1];
            assertSide(o, in.getPairs().get(k), 1, (int) e[4], (int) e[2], (String) e[3], ref, message);
            assertSide(o, in.getPairs().get(k), 2, (int) e[7], (int) e[5], (String) e[6], ref, message);
        }
    }

    @Test
    @DisplayName("RNAview 1FJG: le 21 righe che toccano i numeri 129, 190, 1003, 1030, 1361 sono tutte tenute")
    void rnaview1fjgNumbersAlsoWithCodeKept() throws IOException {
        List<Modelled> modelled = modelledResidues(F_1FJG, "A");
        List<Row> touching = rnaviewRows(RNAVIEW_1FJG)
            .stream()
            .filter(r -> NUMBERS_ALSO_WITH_CODE_1FJG.contains(r.number1()) || NUMBERS_ALSO_WITH_CODE_1FJG.contains(r.number2()))
            .toList();
        assertEquals(21, touching.size());

        ExtendedRNASecondaryStructure out = ReferenceReindexer.reindex(
            parse(ToolType.RNAVIEW, RNAVIEW_1FJG),
            ToolType.RNAVIEW,
            reference(F_1FJG, "A")
        );
        for (Row row : touching) {
            int pos1 = modelled.get(row.index1() - 1).seqId() - 1;
            int pos2 = modelled.get(row.index2() - 1).seqId() - 1;
            assertTrue(
                out
                    .getPairs()
                    .stream()
                    .anyMatch(p ->
                        p.getPos1() == pos1 &&
                        p.getPos2() == pos2 &&
                        p.getResidue1().getAuthSeqId() == row.number1() &&
                        p.getResidue2().getAuthSeqId() == row.number2()
                    ),
                "not kept: " + row
            );
        }
    }

    // ------------------------------------------------------------------ //
    //  RNAview 4V9D                                                       //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("RNAview 4V9D catena AV: il tool scrive V, le 44 coppie sono tenute, la catena è quella del riferimento e un solo WARN dice che è abbreviata")
    void rnaview4v9dChainTakenFromTheReference() throws IOException {
        List<Modelled> modelled = modelledResidues(F_4V9D, "AV");
        assertEquals(76, modelled.size());
        assertTrue(modelled.stream().allMatch(m -> m.code() == null && m.number() == m.seqId()));
        List<Row> rows = rnaviewRows(RNAVIEW_4V9D);
        assertEquals(44, rows.size());

        // the chain RNAview writes, V, is the end of the author chain AV
        ChainReference ref = reference(F_4V9D, "AV");
        assertEquals("V", ref.labelAsymId());
        ExtendedRNASecondaryStructure in = parse(ToolType.RNAVIEW, RNAVIEW_4V9D);
        assertTrue(in.getPairs().stream().allMatch(p -> "V".equals(p.getResidue1().getAuthAsymId())));
        assertTrue(in.getPairs().stream().allMatch(p -> "V".equals(p.getResidue2().getAuthAsymId())));
        Run run = reindex(in, ToolType.RNAVIEW, ref);

        assertEquals(44, run.out().getPairs().size(), "no pair is discarded");
        assertOneShortenedChainWarning(run, "V", "AV");
        for (int k = 0; k < rows.size(); k++) {
            Row row = rows.get(k);
            Pair out = run.out().getPairs().get(k);
            assertEquals("AV", out.getResidue1().getAuthAsymId());
            assertEquals("AV", out.getResidue2().getAuthAsymId());
            assertSide(out, in.getPairs().get(k), 1, row.index1(), row.number1(), null, ref, row.toString());
            assertSide(out, in.getPairs().get(k), 2, row.index2(), row.number2(), null, ref, row.toString());
        }
    }

    // ------------------------------------------------------------------ //
    //  bpnet 5LZA chain v                                                 //
    // ------------------------------------------------------------------ //

    // Non-regression test: it holds also when these residues are looked up by author number, by construction. The only
    // residues of the chain that need the index, 17 and 17A, are in no real pair; every other number is unambiguous.
    // The behaviour on 17 and 17A is tested on the synthetic file below.
    @Test
    @DisplayName("Non regressione (stesso esito anche con la ricerca per numero d'autore), bpnet 5LZA catena v: tutte le 26 coppie lette sono tenute; 17 e 17A (seriali 17 e 18) non sono in nessuna coppia reale")
    void bpnet5lzaEveryPairKept() throws IOException {
        List<Modelled> modelled = modelledResidues(F_5LZA_V, "v");
        assertEquals(77, modelled.size());
        // raw lines of the two residues numbered 17: no partner on the line and no line names them as partner
        String raw = resourceText("rna-output/" + BPNET_5LZA_V);
        assertTrue(Pattern.compile("^\\s*17\\s+17\\s+C \\? v\\s*$", Pattern.MULTILINE).matcher(raw).find());
        assertTrue(Pattern.compile("^\\s*18\\s+17\\s+U \\? v\\s*$", Pattern.MULTILINE).matcher(raw).find());
        assertFalse(Pattern.compile("\\s1[78]\\s+17\\s+[CU] \\? v\\s+\\S:\\S\\S").matcher(raw).find());
        assertEquals("A", modelled.get(17).code());

        ChainReference ref = reference(F_5LZA_V, "v");
        ExtendedRNASecondaryStructure in = parse(ToolType.BPNET, BPNET_5LZA_V);
        assertEquals(26, in.getPairs().size());
        Run run = reindex(in, ToolType.BPNET, ref);

        assertEquals(26, run.out().getPairs().size(), "no pair is discarded");
        assertEquals(List.of(), run.warnings());
        for (int k = 0; k < in.getPairs().size(); k++) {
            Pair i = in.getPairs().get(k);
            Pair o = run.out().getPairs().get(k);
            Modelled first = modelled.get(i.getPos1());
            Modelled second = modelled.get(i.getPos2());
            String message = "serials " + (i.getPos1() + 1) + " and " + (i.getPos2() + 1);
            assertSide(o, i, 1, first.seqId(), i.getResidue1().getAuthSeqId(), first.code(), ref, message);
            assertSide(o, i, 2, second.seqId(), i.getResidue2().getAuthSeqId(), second.code(), ref, message);
            assertFalse(List.of(16, 17).contains(o.getPos1()) || List.of(16, 17).contains(o.getPos2()), message);
        }
    }

    // ------------------------------------------------------------------ //
    //  No regression                                                      //
    // ------------------------------------------------------------------ //

    // Non-regression tests: they hold also when these residues are looked up by author number, by construction. These
    // chains have no insertion code and the tool writes the chain of the reference, so index and number agree.
    @ParameterizedTest(name = "{0} {1}")
    @DisplayName("Non regressione (stesso esito anche con la ricerca per numero d'autore), catene senza codici di inserzione: tutte le coppie tenute, posizione coerente col numero d'autore, stessa catena e stessi nomi")
    @CsvSource(
        {
            "BPNET,   bpnet/4PLX_A.4PLX_A.out, mmcif/4PLX.cif,        A, 36",
            "BPNET,   bpnet/4PLX_B.4PLX_B.out, mmcif/4PLX.cif,        B, 33",
            "BPNET,   bpnet/4PLX_C.4PLX_C.out, mmcif/4PLX.cif,        C, 32",
            "RNAVIEW, rnaview/4PLX_A.pdb.out,  mmcif/4PLX.cif,        A, 44",
            "RNAVIEW, rnaview/2K95_A.pdb.out,  mmcif/2K95_model1.cif, A, 38",
            "BPNET,   bpnet/2K95_A.2K95_A.out, mmcif/2K95_model1.cif, A, 24"
        }
    )
    void chainsWithoutInsertionCodes(ToolType tool, String path, String cif, String chain, int pairs) throws IOException {
        ChainReference ref = reference(cif, chain);
        ExtendedRNASecondaryStructure in = parse(tool, path);
        assertEquals(pairs, in.getPairs().size());
        Run run = reindex(in, tool, ref);

        assertEquals(pairs, run.out().getPairs().size(), "no pair is discarded");
        assertEquals(List.of(), run.warnings());
        for (int k = 0; k < pairs; k++) {
            Pair i = in.getPairs().get(k);
            Pair o = run.out().getPairs().get(k);
            for (int side = 1; side <= 2; side++) {
                ResidueId original = side == 1 ? i.getResidue1() : i.getResidue2();
                int number = original.getAuthSeqId();
                // 4PLX: author number = seq_id; 2K95: numbers 93-121 are seq_id 1-29 and 166-184 are 30-48
                int seqId = F_4PLX.equals(cif) ? number : (number <= 121 ? number - 92 : number - 136);
                assertEquals(chain, original.getAuthAsymId());
                assertSide(o, i, side, seqId, number, null, ref, path + " pair " + k);
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  Constructed cases                                                  //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("SINTETICO, bpnet su 5LZA catena v: il seriale 18 va a 17A (seq_id 18) e il seriale 17 a 17 senza codice (seq_id 17)")
    void syntheticBpnetResidueWithCode() throws IOException {
        // Synthetic file. Its two bond lines are built from the real lines of the fixture
        //   "    29      28   C ? v       43    42   G ? v    W:WC BP 0.17"
        //   "    28      27   U ? v       44    43   A ? v    W:WC BP 0.16"
        // replacing the residue of the line with the serials 17 (real line "17 17 C ? v") and 18 ("18 17 U ? v"),
        // which have no partner in the real file; the partners keep their real serial, number and name.
        // A bpnet file lists every residue, so the file also has the residue lines of the serials 1 to 44 that the
        // two bond lines do not replace, as in the real file but without their bonds: the sequence has the 44
        // residues that the serials of the partners (43 and 44) need.
        String text =
            "     1       1   C ? v\n" +
            "     2       2   G ? v\n" +
            "     3       3   C ? v\n" +
            "     4       4   G ? v\n" +
            "     5       5   G ? v\n" +
            "     6       6   G ? v\n" +
            "     7       7   G ? v\n" +
            "     8       8 4SU ? v\n" +
            "     9       9   G ? v\n" +
            "    10      10   G ? v\n" +
            "    11      11   A ? v\n" +
            "    12      12   G ? v\n" +
            "    13      13   C ? v\n" +
            "    14      14   A ? v\n" +
            "    15      15   G ? v\n" +
            "    16      16   C ? v\n" +
            "    17      17   C ? v       43    42   G ? v    W:WC BP 0.17\n" +
            "    18      17   U ? v       44    43   A ? v    W:WC BP 0.16\n" +
            "    19      18   G ? v\n" +
            "    20      19   G ? v\n" +
            "    21      20 H2U ? v\n" +
            "    22      21   A ? v\n" +
            "    23      22   G ? v\n" +
            "    24      23   C ? v\n" +
            "    25      24   U ? v\n" +
            "    26      25   C ? v\n" +
            "    27      26   G ? v\n" +
            "    28      27   U ? v\n" +
            "    29      28   C ? v\n" +
            "    30      29   G ? v\n" +
            "    31      30   G ? v\n" +
            "    32      31   G ? v\n" +
            "    33      32   C ? v\n" +
            "    34      33   U ? v\n" +
            "    35      34   C ? v\n" +
            "    36      35   A ? v\n" +
            "    37      36   U ? v\n" +
            "    38      37   A ? v\n" +
            "    39      38   A ? v\n" +
            "    40      39   C ? v\n" +
            "    41      40   C ? v\n" +
            "    42      41   C ? v\n" +
            "    43      42   G ? v\n" +
            "    44      43   A ? v\n";
        ExtendedRNASecondaryStructure in = parse(ToolType.BPNET, new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)));
        assertEquals(2, in.getPairs().size());
        ChainReference ref = reference(F_5LZA_V, "v");
        Run run = reindex(in, ToolType.BPNET, ref);

        assertEquals(2, run.out().getPairs().size());
        assertEquals(List.of(), run.warnings());
        Pair noCode = run.out().getPairs().get(0);
        assertSide(noCode, in.getPairs().get(0), 1, 17, 17, null, ref, "serial 17");
        assertSide(noCode, in.getPairs().get(0), 2, 43, 42, null, ref, "serial 43");
        Pair withCode = run.out().getPairs().get(1);
        assertSide(withCode, in.getPairs().get(1), 1, 18, 17, "A", ref, "serial 18");
        assertSide(withCode, in.getPairs().get(1), 2, 44, 43, null, ref, "serial 44");
    }

    @Test
    @DisplayName("SINTETICO (file reale RNAview 1FJG, riferimento 4V9D di proposito): nessuna coppia tenuta, un WARN di catena per riga, nessuna eccezione")
    void wrongReferenceOfAnotherMolecule() throws IOException {
        // RNAview writes the chain A and the reference chain is AV: A is neither AV nor its end, so the chain discards
        // all the 1080 rows, before their index and number are looked at.
        ExtendedRNASecondaryStructure in = parse(ToolType.RNAVIEW, RNAVIEW_1FJG);
        Run run = reindex(in, ToolType.RNAVIEW, reference(F_4V9D, "AV"));

        assertTrue(run.out().getPairs().isEmpty());
        assertEquals(1080, run.warnings().size());
        for (String warning : run.warnings()) {
            assertTrue(warning.contains("discarded: chain A is neither the reference chain AV nor its ending"), warning);
        }
    }

    @Test
    @DisplayName("SINTETICO (file reale bpnet 4PLX B, riferimento della catena A di proposito): le 33 coppie sono scartate per la catena, anche le 12 in cui i numeri coincidono")
    void wrongReferenceOfATwinChain() throws IOException {
        // 4PLX chains A and B have the same sequence and numbering, and B has no coordinates for positions 56-58: up
        // to serial 55 the number of B equals the one of A at that ordinal, so for those 12 pairs only the chain tells
        // the two apart. bpnet writes the chain in full, so it must be the one of the reference.
        ChainReference refA = reference(F_4PLX, "A");
        ExtendedRNASecondaryStructure in = parse(ToolType.BPNET, BPNET_4PLX_B);
        assertEquals(33, in.getPairs().size());
        assertEquals(12, in.getPairs().stream().filter(p -> p.getPos1() < 55 && p.getPos2() < 55).count());
        Run run = reindex(in, ToolType.BPNET, refA);

        assertEquals(0, run.out().getPairs().size());
        assertEquals(33, run.warnings().size());
        for (String warning : run.warnings()) {
            assertTrue(warning.contains("discarded: chain B is not the reference chain A"), warning);
        }
    }

    // ------------------------------------------------------------------ //
    //  Author chain                                                       //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("SINTETICO, RNAview con catena letta B e riferimento della catena A: scartata per la catena, anche con un solo lato sbagliato; la catena è detta prima del numero")
    void syntheticRnaviewOtherChain() throws IOException {
        // Hand-built structure from the real line of RNAview 4PLX A "2_54, A:     2 G-U    54 A: W/W cis": assigned
        // numbers 2 and 54, author numbers 2 and 54. The chain of one or both sides is changed to B; in the fourth pair
        // the number of that side is wrong too. The last pair is the real line.
        Run run = reindex(
            structureOf(
                pairWithChains(1, 53, 2, 54, "B", "B"),
                pairWithChains(1, 53, 2, 54, "A", "B"),
                pairWithChains(1, 53, 2, 54, "B", "A"),
                pairWithChains(1, 53, 99, 54, "B", "A"),
                pairWithChains(1, 53, 2, 54, "A", "A")
            ),
            ToolType.RNAVIEW,
            reference(F_4PLX, "A")
        );

        assertEquals(1, run.out().getPairs().size(), "only the real line is kept");
        assertEquals(4, run.warnings().size());
        for (String warning : run.warnings()) {
            assertTrue(warning.contains("discarded: chain B is neither the reference chain A nor its ending"), warning);
        }
    }

    @Test
    @DisplayName("SINTETICO, RNAview con catena letta A e riferimento di una catena AA: tenuta, perché il nome della catena del riferimento termina con quello letto, con il WARN di catena abbreviata")
    void syntheticRnaviewEndOfTheChainName() throws IOException {
        // Not an observed case: it is a consequence of the rule by ending, which is inferred from V written for AV.
        // Hand-built structure from the real line of RNAview 4PLX A "2_54, A:     2 G-U    54 A: W/W cis"; the
        // reference is chain A of 4PLX renamed AA.
        ChainReference refA = reference(F_4PLX, "A");
        ChainReference refAA = new ChainReference("AA", refA.modelNumber(), refA.source(), refA.residues(), refA.labelAsymId());
        Run run = reindex(structureOf(pair(1, 53, 2, 54, "A")), ToolType.RNAVIEW, refAA);

        assertEquals(1, run.out().getPairs().size());
        assertOneShortenedChainWarning(run, "A", "AA");
        assertEquals("AA", run.out().getPairs().get(0).getResidue1().getAuthAsymId(), "the chain is the one of the reference");
        assertEquals("AA", run.out().getPairs().get(0).getResidue2().getAuthAsymId(), "the chain is the one of the reference");
    }

    @Test
    @DisplayName("SINTETICO, bpnet con catena letta V e riferimento AV: scartata, per bpnet la catena deve essere uguale; la stessa struttura è tenuta per RNAview, con il WARN di catena abbreviata")
    void syntheticBpnetChainMustBeEqual() throws IOException {
        // Hand-built structure from the real line of RNAview 4V9D "1_72, V:     1 G-C    72 V: +/+ cis" (there is no
        // bpnet file of this chain): residues 1 and 72 of chain AV, chain written V.
        ChainReference ref = reference(F_4V9D, "AV");
        ExtendedRNASecondaryStructure in = structureOf(pair(0, 71, 1, 72, "V"));

        Run bpnet = reindex(in, ToolType.BPNET, ref);
        assertTrue(bpnet.out().getPairs().isEmpty());
        assertEquals(1, bpnet.warnings().size());
        assertTrue(bpnet.warnings().get(0).contains("discarded: chain V is not the reference chain AV"), bpnet.warnings().get(0));

        Run rnaview = reindex(in, ToolType.RNAVIEW, ref);
        assertEquals(1, rnaview.out().getPairs().size());
        assertOneShortenedChainWarning(rnaview, "V", "AV");
    }

    @Test
    @DisplayName("SINTETICO, catena nulla nel ResidueId: non è confrontata; la coppia è tenuta se il numero coincide e scartata per il numero se non coincide")
    void syntheticNoChainIsNotCompared() throws IOException {
        // Hand-built structure from the real line of RNAview 4PLX A "2_54, A:     2 G-U    54 A: W/W cis", without the
        // chain; in the second pair the number of the first residue is wrong.
        ChainReference ref = reference(F_4PLX, "A");
        for (ToolType tool : List.of(ToolType.BPNET, ToolType.RNAVIEW)) {
            Run run = reindex(structureOf(pair(1, 53, 2, 54, null), pair(1, 53, 99, 54, null)), tool, ref);

            assertEquals(1, run.out().getPairs().size(), tool.toString());
            assertEquals("A", run.out().getPairs().get(0).getResidue1().getAuthAsymId(), "the chain is the one of the reference");
            assertEquals(1, run.warnings().size(), tool.toString());
            assertTrue(
                run.warnings().get(0).contains("modelled residue 2: the tool gives author number 99, the reference has 2"),
                run.warnings().get(0)
            );
        }
    }

    @Test
    @DisplayName("SINTETICO (file reale RNAview 1FJG senza la catena, riferimento 4V9D di proposito): resta il controllo del numero, 101 scartate per numero e 979 per indice")
    void wrongReferenceWithoutChainIsCaughtByTheNumbers() throws IOException {
        // The pairs of the real file with the chain removed. 76 modelled residues in 4V9D; up to there no number of
        // 1FJG equals the ordinal (the offset is 4, then 6), so no pair can pass the check. The first side that fails
        // gives the reason: its index is within 76 (101 rows, different number) or beyond (979 rows). Counted with a
        // script on the files.
        ExtendedRNASecondaryStructure parsed = parse(ToolType.RNAVIEW, RNAVIEW_1FJG);
        ExtendedRNASecondaryStructure in = structureOf(parsed.getPairs().stream().map(p -> withoutChain(p)).toArray(Pair[]::new));
        assertEquals(1080, in.getPairs().size());
        Run run = reindex(in, ToolType.RNAVIEW, reference(F_4V9D, "AV"));

        assertTrue(run.out().getPairs().isEmpty());
        assertEquals(1080, run.warnings().size());
        assertEquals(101, run.warnings().stream().filter(w -> w.contains("wrong numbering or chain")).count());
        assertEquals(979, run.warnings().stream().filter(w -> w.contains("out of the 76 modelled residues")).count());
    }

    @Test
    @DisplayName("SINTETICO, indice oltre i residui modellati del riferimento: coppia scartata con WARN, la valida resta")
    void syntheticIndexOutOfTheReference() throws IOException {
        // Hand-built structure from the real line of bpnet 4PLX B "61 64 A ? B 51 51 C ? B s:sC": the valid pair has
        // its serials 61 and 51; the other one has serial 74, one more than the 73 modelled residues of chain B,
        // with the same numbers (64 exists in the reference, so only the index is wrong).
        ChainReference ref = reference(F_4PLX, "B");
        Run run = reindex(structureOf(pair(73, 50, 64, 51, "B"), pair(60, 50, 64, 51, "B")), ToolType.BPNET, ref);

        assertEquals(1, run.out().getPairs().size());
        assertEquals(63, run.out().getPairs().get(0).getPos1());
        assertEquals(50, run.out().getPairs().get(0).getPos2());
        assertEquals(1, run.warnings().size());
        String warning = run.warnings().get(0);
        assertTrue(warning.contains("discarded"), warning);
        assertTrue(warning.contains("position 74 is out of the 73 modelled residues"), warning);
    }

    @Test
    @DisplayName("SINTETICO, numero d'autore mancante: coppia scartata con un WARN che dice posizione e numero del riferimento")
    void syntheticMissingAuthorNumber() throws IOException {
        // Hand-built structure from the real line of bpnet 4PLX B "61 64 A ? B 51 51 C ? B s:sC", without the number
        // of the first residue: serial 61 of chain B is number 64.
        ChainReference ref = reference(F_4PLX, "B");
        for (ToolType tool : List.of(ToolType.BPNET, ToolType.RNAVIEW)) {
            Run run = reindex(structureOf(pair(60, 50, null, 51, "B"), pair(50, 60, 51, null, "B")), tool, ref);

            assertTrue(run.out().getPairs().isEmpty(), tool.toString());
            assertEquals(2, run.warnings().size(), tool.toString());
            for (String warning : run.warnings()) {
                assertTrue(warning.contains("discarded"), warning);
                assertTrue(warning.contains("modelled residue 61: the tool gives no author number, the reference has 64"), warning);
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  Case of the author chain that RNAview writes                       //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("SINTETICO, RNAview con catena letta V e riferimento v (5LZA): tenuta, perché RNAview scrive la catena in maiuscolo; la catena è quella del riferimento")
    void syntheticRnaviewUpperCaseChainForLowerCaseReference() throws IOException {
        // Hand-built structure from the real line of RNAview 5LZA v "1_73, V:     1 C-A    72 V: W/W cis         n/a":
        // assigned numbers 1 and 73, author numbers 1 and 72, chain written V while the author chain is v.
        Run run = reindex(structureOf(pair(0, 72, 1, 72, "V")), ToolType.RNAVIEW, reference(F_5LZA_V, "v"));

        assertEquals(1, run.out().getPairs().size());
        assertEquals(List.of(), run.warnings());
        assertEquals("v", run.out().getPairs().get(0).getResidue1().getAuthAsymId(), "the chain is the one of the reference");
        assertEquals("v", run.out().getPairs().get(0).getResidue2().getAuthAsymId(), "the chain is the one of the reference");
    }

    @Test
    @DisplayName("SINTETICO, RNAview con catena letta v e riferimento V: tenuta, il confronto ignora le maiuscole in entrambi i versi")
    void syntheticRnaviewLowerCaseChainForUpperCaseReference() throws IOException {
        // The same hand-built structure of the real line "1_73, V: 1 C-A 72 V: W/W cis n/a", with the chain written v;
        // the reference is chain v of 5LZA renamed V.
        ChainReference refV = reference(F_5LZA_V, "v");
        ChainReference refUpper = new ChainReference("V", refV.modelNumber(), refV.source(), refV.residues(), refV.labelAsymId());
        Run run = reindex(structureOf(pair(0, 72, 1, 72, "v")), ToolType.RNAVIEW, refUpper);

        assertEquals(1, run.out().getPairs().size());
        assertEquals(List.of(), run.warnings());
        assertEquals("V", run.out().getPairs().get(0).getResidue1().getAuthAsymId(), "the chain is the one of the reference");
    }

    @Test
    @DisplayName("SINTETICO, RNAview con catena letta B e riferimento A: scartata, con il messaggio di sempre")
    void syntheticRnaviewOtherLetterIsStillDiscarded() throws IOException {
        // The same hand-built structure of the real line "1_73, V: 1 C-A 72 V: W/W cis n/a", with the chain written B;
        // the reference is chain v of 5LZA renamed A: B is neither A nor its ending, whatever the case.
        ChainReference refV = reference(F_5LZA_V, "v");
        ChainReference refA = new ChainReference("A", refV.modelNumber(), refV.source(), refV.residues(), refV.labelAsymId());
        Run run = reindex(structureOf(pair(0, 72, 1, 72, "B")), ToolType.RNAVIEW, refA);

        assertTrue(run.out().getPairs().isEmpty());
        assertEquals(1, run.warnings().size());
        assertTrue(run.warnings().get(0).contains("discarded: chain B is neither the reference chain A nor its ending"), run.warnings().get(0));
    }

    @Test
    @DisplayName("SINTETICO, bpnet con catena letta V e riferimento v: scartata, per bpnet la catena resta confrontata in modo esatto")
    void syntheticBpnetChainCaseIsExact() throws IOException {
        // The same hand-built structure of the real line of RNAview 5LZA v "1_73, V: 1 C-A 72 V: W/W cis n/a" (there is
        // no bpnet file with a chain that differs only by the case): chain written V, author chain v.
        Run run = reindex(structureOf(pair(0, 72, 1, 72, "V")), ToolType.BPNET, reference(F_5LZA_V, "v"));

        assertTrue(run.out().getPairs().isEmpty());
        assertEquals(1, run.warnings().size());
        assertTrue(run.warnings().get(0).contains("discarded: chain V is not the reference chain v"), run.warnings().get(0));
    }

    // ------------------------------------------------------------------ //
    //  Shortened chain and letters                                        //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("RNAview 5LZA catena v: il tool scrive V, che è uguale a v a meno delle maiuscole: 38 coppie tenute e nessun WARN")
    void rnaview5lzaChainIsNotShortened() throws IOException {
        // 38 rows in the base-pair block, counted on the text of the file
        ExtendedRNASecondaryStructure in = parse(
            ToolType.RNAVIEW,
            Files.newInputStream(resourceFile("extrarnas-reference/all-tools/tool-output/5LZA_1-lower_v.pdb.out").toPath())
        );
        assertTrue(in.getPairs().stream().allMatch(p -> "V".equals(p.getResidue1().getAuthAsymId())));
        Run run = reindex(in, ToolType.RNAVIEW, reference(F_5LZA_V, "v"));

        assertEquals(38, run.out().getPairs().size());
        assertEquals(List.of(), run.warnings());
    }

    @Test
    @DisplayName("SINTETICO (file reale RNAview 4V9D AV, riferimento rinominato BV): le coppie sono tenute, e il WARN è il solo segnale che la catena può essere un'altra")
    void anotherChainWithTheSameEndingIsReported() throws IOException {
        ChainReference refAv = reference(F_4V9D, "AV");
        ChainReference refBv = new ChainReference("BV", refAv.modelNumber(), refAv.source(), refAv.residues(), refAv.labelAsymId());
        Run run = reindex(parse(ToolType.RNAVIEW, RNAVIEW_4V9D), ToolType.RNAVIEW, refBv);

        assertEquals(44, run.out().getPairs().size());
        assertOneShortenedChainWarning(run, "V", "BV");
    }

    @Test
    @DisplayName("SINTETICO, lettere: la regola vale anche per bpnet e RNAview (errore con 2 discordi su 10 confrontati, un WARN con 1 su 10)")
    void lettersOfTheCompactIndexTools() {
        // A reference of ten residues A with author number = position; the five pairs 1-2, 3-4, ... have the letter A,
        // except the residues given as different, which have G.
        List<ReferenceResidue> residues = new ArrayList<>();
        for (int i = 1; i <= 10; i++) {
            residues.add(new ReferenceResidue(i, "A", 'A', true, i, null));
        }
        ChainReference ref = new ChainReference("A", 1, ReferenceSource.PDB, residues);
        for (ToolType tool : List.of(ToolType.BPNET, ToolType.RNAVIEW)) {
            IllegalArgumentException e = assertThrows(
                IllegalArgumentException.class,
                () -> ReferenceReindexer.reindex(tenResidues(Set.of(3, 8)), tool, ref)
            );
            assertTrue(e.getMessage().startsWith(tool + " on chain A: 2 of the 10 compared residues"), e.getMessage());

            Run run = reindex(tenResidues(Set.of(3)), tool, ref);
            assertEquals(5, run.out().getPairs().size(), tool.toString());
            assertEquals(1, run.warnings().size(), tool.toString());
            assertTrue(run.warnings().get(0).contains("1 of the 10 compared residues"), run.warnings().get(0));
            assertTrue(run.warnings().get(0).endsWith("Positions: 3 (tool G, reference A)"), run.warnings().get(0));
        }
    }

    private static ExtendedRNASecondaryStructure tenResidues(Set<Integer> different) {
        Pair[] pairs = new Pair[5];
        for (int k = 0; k < 5; k++) {
            int first = 2 * k + 1;
            pairs[k] = new Pair.Builder()
                .setPos1(first - 1)
                .setPos2(first)
                .setType(BondType.LEONTIS_WESTHOF_cWW)
                .setNucleotide1(different.contains(first) ? "G" : "A")
                .setNucleotide2(different.contains(first + 1) ? "G" : "A")
                .setResidue1(new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(first).build())
                .setResidue2(new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(first + 1).build())
                .build();
        }
        return structureOf(pairs);
    }
}
