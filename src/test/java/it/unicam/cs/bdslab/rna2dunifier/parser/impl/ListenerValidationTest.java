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

package it.unicam.cs.bdslab.rna2dunifier.parser.impl;

import static org.junit.jupiter.api.Assertions.*;

import ch.qos.logback.classic.Level;
import ch.qos.logback.classic.Logger;
import ch.qos.logback.classic.spi.ILoggingEvent;
import ch.qos.logback.core.read.ListAppender;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.BufferedInputStream;
import java.io.ByteArrayInputStream;
import java.nio.charset.StandardCharsets;
import java.util.List;
import java.util.stream.Stream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.Arguments;
import org.junit.jupiter.params.provider.MethodSource;
import org.slf4j.LoggerFactory;

/**
 * Validation of the pairs in the listeners of FR3D (JSON), x3dna, RNAView and bpnet, and detection of the format of a
 * file that starts with a byte order mark.
 *
 * <p>A pair that cannot be trusted (a position that was not read or is out of the range of the sequence, a bond type
 * that was not read) is discarded with a warning, as the other listeners already do: the rest of the file is read and
 * no exception is thrown. The inputs are minimal and SYNTHETIC, declared in each test.
 */
@DisplayName("Listeners: validation of the pairs, detection with a BOM")
class ListenerValidationTest {

    private static final String BOM = "\uFEFF";

    /** The structure that a parser gives and the warnings of the listeners logged while it was reading the input. */
    private record Result(ExtendedRNASecondaryStructure structure, List<String> warnings) {
        /** The positions of the pairs, in order: {@code "pos1,pos2"}. */
        List<String> positions() {
            return structure.getPairs().stream().map(p -> p.getPos1() + "," + p.getPos2()).toList();
        }

        long warningsWith(String text) {
            return warnings.stream().filter(w -> w.contains(text)).count();
        }
    }

    private static Result parse(ToolType tool, String text) {
        Logger root = (Logger) LoggerFactory.getLogger(org.slf4j.Logger.ROOT_LOGGER_NAME);
        ListAppender<ILoggingEvent> appender = new ListAppender<>();
        appender.start();
        root.addAppender(appender);
        try {
            ExtendedRNASecondaryStructure structure = assertDoesNotThrow(() ->
                ParserFactory.getParser(tool).parse(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)))
            );
            List<String> warnings = appender.list
                .stream()
                .filter(e -> e.getLevel() == Level.WARN && e.getLoggerName().contains(".listeners."))
                .map(ILoggingEvent::getFormattedMessage)
                .toList();
            return new Result(structure, warnings);
        } finally {
            root.detachAppender(appender);
        }
    }

    // ------------------------------------------------------------------ //
    //  FR3D, JSON                                                          //
    // ------------------------------------------------------------------ //

    private static final String FR3D_VALID = "{\"seq_id1\":\"1\",\"nt1\":\"A\",\"bp\":\"cWW\",\"seq_id2\":\"4\",\"nt2\":\"U\"}";

    private static String fr3d(String... annotations) {
        return "{\"pdb_id\":\"X\",\"chain_id\":\"A\",\"modified\":[],\"annotations\":[" + String.join(",", annotations) + "]}";
    }

    @Test
    @DisplayName("FR3D JSON: a pair without seq_id1 is discarded with a warning; the valid pair next to it stays")
    void fr3dPairWithoutFirstPositionIsDiscarded() {
        Result r = parse(ToolType.FR3D, fr3d("{\"nt1\":\"A\",\"bp\":\"cWW\",\"seq_id2\":\"4\",\"nt2\":\"U\"}", FR3D_VALID));
        assertEquals(List.of("0,1"), r.positions());
        assertEquals(1, r.warningsWith("seq_id1"), r.warnings().toString());
    }

    @Test
    @DisplayName("FR3D JSON: a pair without seq_id2 is discarded with a warning; the valid pair next to it stays")
    void fr3dPairWithoutSecondPositionIsDiscarded() {
        Result r = parse(ToolType.FR3D, fr3d("{\"seq_id1\":\"1\",\"nt1\":\"A\",\"bp\":\"cWW\",\"nt2\":\"U\"}", FR3D_VALID));
        assertEquals(List.of("0,1"), r.positions());
        assertEquals(1, r.warningsWith("seq_id2"), r.warnings().toString());
    }

    @Test
    @DisplayName("FR3D JSON: a pair without seq_id1 and seq_id2 is discarded with a warning that names both; the valid pair stays")
    void fr3dPairWithoutBothPositionsIsDiscarded() {
        Result r = parse(ToolType.FR3D, fr3d("{\"nt1\":\"A\",\"bp\":\"cWW\",\"nt2\":\"U\"}", FR3D_VALID));
        assertEquals(List.of("0,1"), r.positions());
        assertEquals(1, r.warningsWith("seq_id1"), r.warnings().toString());
        assertEquals(1, r.warningsWith("seq_id2"), r.warnings().toString());
    }

    @Test
    @DisplayName("FR3D JSON: a pair without bp is discarded with a warning, no NullPointerException; the valid pair stays")
    void fr3dPairWithoutBondTypeIsDiscarded() {
        Result r = parse(ToolType.FR3D, fr3d("{\"seq_id1\":\"1\",\"nt1\":\"A\",\"seq_id2\":\"4\",\"nt2\":\"U\"}", FR3D_VALID));
        assertEquals(List.of("0,1"), r.positions());
        assertEquals(1, r.warningsWith("bp"), r.warnings().toString());
    }

    @Test
    @DisplayName("FR3D JSON: a negative seq_id is a legitimate author number: the pair is kept, with the dense rank of its numbers (green by construction)")
    void fr3dNegativeSeqIdIsKept() {
        Result r = parse(
            ToolType.FR3D,
            fr3d("{\"seq_id1\":\"-3\",\"nt1\":\"A\",\"bp\":\"cWW\",\"seq_id2\":\"4\",\"nt2\":\"U\"}", FR3D_VALID)
        );
        // the numbers -3, 1 and 4 have the ranks 0, 1 and 2
        assertEquals(List.of("0,2", "1,2"), r.positions());
        assertEquals(0, r.warnings().size(), r.warnings().toString());
    }

    // ------------------------------------------------------------------ //
    //  x3dna (DSSR), JSON                                                  //
    // ------------------------------------------------------------------ //

    private static final String DSSR_VALID = "{\"nt1\":\"A.G1\",\"nt2\":\"A.C4\",\"LW\":\"cWW\"}";

    private static String dssr(String... pairs) {
        return "{\"pairs\":[" + String.join(",", pairs) + "]}";
    }

    @Test
    @DisplayName("x3dna JSON: a pair without LW is discarded with a warning that says the bond type is missing, no NullPointerException; the valid pair stays")
    void dssrPairWithoutBondTypeIsDiscarded() {
        Result r = parse(ToolType.X3DNA, dssr("{\"nt1\":\"A.G1\",\"nt2\":\"A.C4\"}", DSSR_VALID));
        assertEquals(List.of("0,1"), r.positions());
        assertEquals(1, r.warningsWith("bond type"), r.warnings().toString());
    }

    @Test
    @DisplayName("x3dna JSON: a pair with \"LW\": null is discarded with a warning that says the bond type is missing; the valid pair stays")
    void dssrPairWithNullBondTypeIsDiscarded() {
        Result r = parse(ToolType.X3DNA, dssr("{\"nt1\":\"A.G1\",\"nt2\":\"A.C4\",\"LW\":null}", DSSR_VALID));
        assertEquals(List.of("0,1"), r.positions());
        assertEquals(1, r.warningsWith("bond type"), r.warnings().toString());
    }

    // ------------------------------------------------------------------ //
    //  RNAView                                                             //
    // ------------------------------------------------------------------ //

    private static final String RNAVIEW_VALID = "     1_4, A:     1 G-C     4 A: +/+ cis         XIX\n";

    private static String rnaview(String... lines) {
        return "BEGIN_base-pair\n" + String.join("", lines) + "END_base-pair\n";
    }

    @Test
    @DisplayName("RNAView: a pair whose first number is 0 (position -1) is discarded with a warning; the valid pair stays")
    void rnaviewFirstNumberZeroIsDiscarded() {
        Result r = parse(ToolType.RNAVIEW, rnaview("     0_4, A:     0 G-C     4 A: +/+ cis         XIX\n", RNAVIEW_VALID));
        assertEquals(List.of("0,3"), r.positions());
        assertEquals(1, r.warningsWith("out of range"), r.warnings().toString());
    }

    @Test
    @DisplayName("RNAView: a pair whose second number is 0 (position -1) is discarded with a warning; the valid pair stays")
    void rnaviewSecondNumberZeroIsDiscarded() {
        Result r = parse(ToolType.RNAVIEW, rnaview("     1_0, A:     1 G-C     0 A: +/+ cis         XIX\n", RNAVIEW_VALID));
        assertEquals(List.of("0,3"), r.positions());
        assertEquals(1, r.warningsWith("out of range"), r.warnings().toString());
    }

    // ------------------------------------------------------------------ //
    //  bpnet                                                               //
    // ------------------------------------------------------------------ //

    private static final String BPNET_FIRST = "     1       1   G ? v\n";
    private static final String BPNET_VALID = "     2       2   C ? v       1     1   G ? v    W:WC BP 0.65\n";

    @Test
    @DisplayName("bpnet: a partner with serial number 0 (position -1) is discarded with a warning; the valid pair stays")
    void bpnetPartnerSerialZeroIsDiscarded() {
        Result r = parse(
            ToolType.BPNET,
            BPNET_FIRST + BPNET_VALID + "     3       3   A ? v       0     1   G ? v    W:WC BP 0.65\n"
        );
        assertEquals(List.of("1,0"), r.positions());
        assertEquals(1, r.warningsWith("outside the sequence"), r.warnings().toString());
    }

    @Test
    @DisplayName("bpnet: a partner with a serial number beyond the sequence (3 residues, serial 99) is discarded with a warning; the valid pair stays")
    void bpnetPartnerSerialBeyondTheSequenceIsDiscarded() {
        Result r = parse(
            ToolType.BPNET,
            BPNET_FIRST + BPNET_VALID + "     3       3   A ? v       99     1   G ? v    W:WC BP 0.65\n"
        );
        assertEquals(List.of("1,0"), r.positions());
        assertEquals(1, r.warningsWith("outside the sequence"), r.warnings().toString());
    }

    @Test
    @DisplayName("bpnet: a residue with serial number 0 (position -1) that has a bond is discarded with a warning; the valid pair stays")
    void bpnetOwnSerialZeroIsDiscarded() {
        Result r = parse(
            ToolType.BPNET,
            BPNET_FIRST + BPNET_VALID + "     0       3   A ? v       1     1   G ? v    W:WC BP 0.65\n"
        );
        assertEquals(List.of("1,0"), r.positions());
        assertEquals(1, r.warningsWith("outside the sequence"), r.warnings().toString());
    }

    @Test
    @DisplayName("bpnet: a residue with a serial number beyond the sequence that has a bond is discarded with a warning; the valid pair stays")
    void bpnetOwnSerialBeyondTheSequenceIsDiscarded() {
        Result r = parse(
            ToolType.BPNET,
            BPNET_FIRST + BPNET_VALID + "     7       3   A ? v       1     1   G ? v    W:WC BP 0.65\n"
        );
        assertEquals(List.of("1,0"), r.positions());
        assertEquals(1, r.warningsWith("outside the sequence"), r.warnings().toString());
    }

    // ------------------------------------------------------------------ //
    //  detectTool with a BOM                                               //
    // ------------------------------------------------------------------ //

    private static final String RESIDUES = "A1 : G C3p_endo anti\nA2 : C C3p_endo anti\n";

    private static ToolType detect(String text) throws Exception {
        return ParserFactory.detectTool(new BufferedInputStream(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8))));
    }

    private static Stream<Arguments> jsonFormats() {
        return Stream.of(
            Arguments.of("FR3D JSON", ToolType.FR3D, "{\n  \"pdb_id\": \"X\",\n  \"annotations\": []\n}\n"),
            Arguments.of("x3dna JSON", ToolType.X3DNA, "{\n  \"num_pairs\": 1,\n  \"pairs\": []\n}\n")
        );
    }

    private static Stream<Arguments> otherFormats() {
        return Stream.of(
            Arguments.of("FR3D text", ToolType.FR3D, "UNKNOWN|1|B|A|4\tcWW\tUNKNOWN|1|B|U|52\t10\n"),
            Arguments.of("RNAView", ToolType.RNAVIEW, rnaview(RNAVIEW_VALID)),
            Arguments.of(
                "MC-Annotate",
                ToolType.MCANNOTATE,
                "Residue conformations -------------------------------------------\n" + RESIDUES
            ),
            Arguments.of("RNApolis", ToolType.RNAPOLIS, ">s\nseq GGGCCC\ncWW (((.))\n"),
            Arguments.of("Barnaba, # sequence", ToolType.BARNABA, "# sequence G_1_0-C_4_0\nG_1_0 C_4_0 WCc\n"),
            Arguments.of("Barnaba, # residue-map", ToolType.BARNABA, "# residue-map 1 1\n# residue-map 4 4\nG_1_0 C_4_0 WCc\n"),
            Arguments.of("bpnet", ToolType.BPNET, BPNET_FIRST + BPNET_VALID)
        );
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("jsonFormats")
    @DisplayName("detectTool: a JSON format preceded by a BOM is recognised as the same format as without it")
    void jsonFormatWithBomIsRecognised(String format, ToolType expected, String text) throws Exception {
        assertEquals(expected, detect(text), "without BOM");
        assertEquals(expected, detect(BOM + text), "with BOM");
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("otherFormats")
    @DisplayName("detectTool: the other formats preceded by a BOM are recognised as without it (green by construction)")
    void otherFormatWithBomIsRecognised(String format, ToolType expected, String text) throws Exception {
        assertEquals(expected, detect(text), "without BOM");
        assertEquals(expected, detect(BOM + text), "with BOM");
    }
}
