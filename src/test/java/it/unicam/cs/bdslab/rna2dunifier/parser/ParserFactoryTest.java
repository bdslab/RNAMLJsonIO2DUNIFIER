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

package it.unicam.cs.bdslab.rna2dunifier.parser;

import static org.junit.jupiter.api.Assertions.*;

import java.io.BufferedInputStream;
import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.List;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.EnumSource;
import org.junit.jupiter.params.provider.ValueSource;

/**
 * Test for {@link ParserFactory}.
 */
@DisplayName("ParserFactory")
class ParserFactoryTest {

    // ------------------------------------------------------------------ //
    //  getParser                                                         //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "getParser({0}) return non-null parser")
    @EnumSource(ToolType.class)
    @DisplayName("getParser – every ToolType has an implementation")
    void getParserNotNull(ToolType type) {
        RnaStructureParser parser = ParserFactory.getParser(type);
        assertNotNull(parser, "getParser should not return null for " + type);
    }

    @Test
    @DisplayName("getParser – different types return different instances")
    void getParserReturnsDifferentInstances() {
        List<RnaStructureParser> parsers = new ArrayList<>();
        for (ToolType type : ToolType.values()) {
            parsers.add(ParserFactory.getParser(type));
        }

        for (int i = 0; i < parsers.size(); i++) {
            RnaStructureParser parser = parsers.get(i);
            for (int j = i + 1; j < parsers.size(); j++) {
                RnaStructureParser parser2 = parsers.get(j);
                assertNotSame(parser, parser2);
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  detectTool                                                        //
    // ------------------------------------------------------------------ //

    private static InputStream toBuffered(String text) {
        byte[] bytes = text.getBytes(StandardCharsets.UTF_8);
        return new BufferedInputStream(new ByteArrayInputStream(bytes));
    }

    @Test
    @DisplayName("detectTool – signature RNAview (BEGIN_base-pair)")
    void detectRnaview() throws IOException {
        String content =
            "PDB data file name: test.pdb\n" + "BEGIN_base-pair\n" + "1_2 A 1 G A 10 C cWW +/+\n" + "END_base-pair\n";
        assertEquals(ToolType.RNAVIEW, ParserFactory.detectTool(toBuffered(content)));
    }

    @Test
    @DisplayName("detectTool – Signature McAnnotate (Residue conformations)")
    void detectMcAnnotate() throws IOException {
        String content = "Residue conformations ---\n" + "A1 : G C3p_endo anti\n";
        assertEquals(ToolType.MCANNOTATE, ParserFactory.detectTool(toBuffered(content)));
    }

    @Test
    @DisplayName("detectTool – Signature RNApolis (>strand + seq)")
    void detectRnapolis() throws IOException {
        String content = ">strand_A\n" + "seq GCAUGCAU\n" + "cWW [[[....]]]\n";
        assertEquals(ToolType.RNAPOLIS, ParserFactory.detectTool(toBuffered(content)));
    }

    @Test
    @DisplayName("detectTool – Signature FR3D (JSON with key \"annotations\")")
    void detectFr3d() throws IOException {
        String content = "{\n" + "  \"pdb_id\": \"1YMO\",\n" + "  \"annotations\": []\n" + "}\n";
        assertEquals(ToolType.FR3D, ParserFactory.detectTool(toBuffered(content)));
    }

    @Test
    @DisplayName("detectTool – Signature X3DNA (JSON with key \"pairs\")")
    void detectX3dna() throws IOException {
        String content = "{\n" + "  \"num_pairs\": 5,\n" + "  \"pairs\": []\n" + "}\n";
        assertEquals(ToolType.X3DNA, ParserFactory.detectTool(toBuffered(content)));
    }

    @Test
    @DisplayName("detectTool – Signature Barnaba (nucleotide_INT_INT + annotazione LW)")
    void detectBarnaba() throws IOException {
        String content =
                """
            # Loading /data/preprocessed/1YMO_A.pdb
            # ./barnaba/bin/barnaba ANNOTATE --pdb /data/preprocessed/1YMO_A.pdb
            #RES1       RES2       ANNO
            # PDB 1YMO_A.pdb
            # sequence G_1_0-G_2_0-G_3_0-C_4_0-U_5_0-G_6_0-U_7_0-U_8_0-U_9_0-U_10_0-U_11_0-C_12_0-U_13_0-C_14_0-G_15_0-C_16_0-U_17_0-G_18_0-A_19_0-C_20_0-U_21_0-U_22_0-U_23_0-C_24_0-A_25_0-G_26_0-C_27_0-C_28_0-C_29_0-C_30_0-A_31_0-A_32_0-A_33_0-C_34_0-A_35_0-A_36_0-A_37_0-A_38_0-A_39_0-A_40_0-G_41_0-U_42_0-C_43_0-A_44_0-G_45_0-C_46_0-A_47_0
            G_1_0      C_29_0      WCc
            G_2_0      C_28_0      WCc
            G_2_0      A_32_0      XXX
            """;
            assertEquals(ToolType.BARNABA, ParserFactory.detectTool(toBuffered(content)));
        }

        @Test
        @DisplayName("detectTool – Signature Bpnet (? separator + W:WC bond)")
        void detectBpnet() throws IOException {
            String content = "#HEADER info\n" + "     1       1   G ? A       29    29   C ? A    W:WC BP 0.37\n";
            assertEquals(ToolType.BPNET, ParserFactory.detectTool(toBuffered(content)));
        }

        @Test
        @DisplayName("detectTool – unknown stream throws IllegalArgumentException")
        void detectUnknownThrows() {
            String garbage = "not supported format\nrow2\nrow3\n";
            assertThrows(IllegalArgumentException.class, () -> ParserFactory.detectTool(toBuffered(garbage)));
        }

        @Test
        @DisplayName("detectTool – the stream get resetted after the read (positions not changed)")
        void detectToolResetsStream() throws IOException {
            String content = "BEGIN_base-pair\nsome data\nEND_base-pair\n";
            InputStream stream = toBuffered(content);

            ParserFactory.detectTool(stream);

            // Dopo la detect, lo stream deve poter essere letto dall'inizio
            byte[] remaining = stream.readAllBytes();
            String reconstituted = new String(remaining, StandardCharsets.UTF_8);
            assertTrue(reconstituted.contains("BEGIN_base-pair"), "The stream should be resetted after detectTool");
        }

    // ------------------------------------------------------------------ //
    //  detectTool on the FR3D text format and on the known fixtures       //
    // ------------------------------------------------------------------ //

    private static ToolType detectResource(String path) throws IOException {
        try (InputStream is = ParserFactoryTest.class.getClassLoader().getResourceAsStream(path)) {
            assertNotNull(is, "Resource not found: " + path);
            return ParserFactory.detectTool(new BufferedInputStream(is));
        }
    }

    @ParameterizedTest(name = "detectTool({0}) is FR3D")
    @ValueSource(
        strings = {
            "rna-output/fr3d/4plx_B_1_basepair.txt",
            "rna-output/fr3d/5LZA_v_1-lower_basepair.txt",
            "rna-output/fr3d/1FJG_A_1_basepair.txt",
        }
    )
    @DisplayName("detectTool – FR3D text outputs")
    void detectFr3dTextOutputs(String path) throws IOException {
        assertEquals(ToolType.FR3D, detectResource(path));
    }

    @Test
    @DisplayName("detectTool – FR3D text: first data line with a unit id (also with insertion code, CRLF, empty lines)")
    void detectFr3dTextShapes() throws IOException {
        for (String content : List.of(
            "UNKNOWN|1|B|A|4\tcWW\tUNKNOWN|1|B|U|52\t10\n",
            "UNKNOWN|1|A|C|190|||A\tcWW\tUNKNOWN|1|A|G|190|||L\t0\r\n",
            "\r\n\nUNKNOWN|1|v|4SU|8\tcWW\tUNKNOWN|1|v|A|21\t0\r\n",
            "UNKNOWN|1|A|G|-1\tcWW\tUNKNOWN|1|A|C|25\t0"
        )) {
            assertEquals(ToolType.FR3D, ParserFactory.detectTool(toBuffered(content)), content);
        }
    }

    @Test
    @DisplayName("detectTool – lines that only look like the FR3D text format are not recognised")
    void detectAlmostFr3dTextThrows() {
        for (String content : List.of(
            "UNKNOWN|1|B|A\tcWW\tUNKNOWN|1|B|U\t10\n",
            "UNKNOWN|1|B|A|four\tcWW\tUNKNOWN|1|B|U|52\t10\n",
            "UNKNOWN|1|B|A|4 cWW UNKNOWN|1|B|U|52 10\n",
            "UNKNOWN|1|B|A|4\n",
            "a title\nUNKNOWN|1|B|A|4\tcWW\tUNKNOWN|1|B|U|52\t10\n"
        )) {
            assertThrows(IllegalArgumentException.class, () -> ParserFactory.detectTool(toBuffered(content)), content);
        }
    }

    @Test
    @DisplayName("detectTool – synthetic input: Barnaba with a residue map longer than the inspected bytes")
    void detectBarnabaLongResidueMap() throws IOException {
        // Synthetic: 400 lines of the shape of the real line "# residue-map 19 18  " of 5LZA_v, so that the
        // "# sequence " line is beyond the first 4096 bytes
        StringBuilder content = new StringBuilder();
        for (int i = 1; i <= 400; i++) {
            content.append("# residue-map ").append(i).append(' ').append(i).append("  \n");
        }
        content.append("# sequence G_1_0-A_2_0-C_3_0\nG_1_0 C_3_0 WCc\n");
        assertTrue(content.indexOf("# sequence ") > 4096);

        assertEquals(ToolType.BARNABA, ParserFactory.detectTool(toBuffered(content.toString())));
        assertEquals(ToolType.BARNABA, ParserFactory.detectTool(toBuffered(content.toString().replace("\n", "\r\n"))));
    }

    @ParameterizedTest(name = "detectTool of the {0} outputs")
    @EnumSource(ToolType.class)
    @DisplayName("detectTool – the known outputs of every tool are recognised")
    void detectKnownOutputs(ToolType tool) throws IOException {
        List<String> paths = switch (tool) {
            case BARNABA -> named(
                "rna-output/barnaba/%s.out",
                "1YMO_A.pdb.ANNOTATE.pairing", "1YMO_A.pdb.ANNOTATE.stacking", "2K95_A.pdb.ANNOTATE.pairing",
                "2K95_A.pdb.ANNOTATE.stacking", "2M8K_A.pdb.ANNOTATE.pairing", "2M8K_A.pdb.ANNOTATE.stacking",
                "3J6B_A_A.pdb.ANNOTATE.pairing", "3J6B_A_A.pdb.ANNOTATE.stacking", "4PLX_A.pdb.ANNOTATE.pairing",
                "4PLX_A.pdb.ANNOTATE.stacking", "4PLX_B.pdb.ANNOTATE.pairing", "4PLX_B.pdb.ANNOTATE.stacking",
                "4PLX_C.pdb.ANNOTATE.pairing", "4PLX_C.pdb.ANNOTATE.stacking",
                "extrarnas-compact/4PLX_A_1.compact.pdb.ANNOTATE.pairing",
                "extrarnas-compact/4PLX_A_1.compact.pdb.ANNOTATE.stacking",
                "extrarnas-compact/4PLX_B_1.compact.pdb.ANNOTATE.pairing",
                "extrarnas-compact/4PLX_B_1.compact.pdb.ANNOTATE.stacking",
                "extrarnas-compact/4PLX_C_1.compact.pdb.ANNOTATE.pairing",
                "extrarnas-compact/4PLX_C_1.compact.pdb.ANNOTATE.stacking",
                "extrarnas-compact/5LZA_v_1-lower.compact.pdb.ANNOTATE.pairing",
                "extrarnas-compact/5LZA_v_1-lower.compact.pdb.ANNOTATE.stacking"
            );
            case BPNET -> named(
                "rna-output/bpnet/%s.out",
                "1YMO_A.1YMO_A", "2K95_A.2K95_A", "2M8K_A.2M8K_A", "4PLX_A.4PLX_A", "4PLX_B.4PLX_B", "4PLX_C.4PLX_C"
            );
            case FR3D -> named(
                "rna-output/fr3d/%s_basepair.json",
                "1YMO_A_A", "2K95_A_A", "2M8K_A_A", "4PLX_A_A", "4PLX_B_B", "4PLX_C_C"
            );
            case MCANNOTATE -> named(
                "rna-output/mc-annotate/txt/%s.txt",
                "1YMO_A", "2K95_A", "2M8K_A", "4PLX_A", "4PLX_B", "4PLX_C", "PAN2.mc-annotate"
            );
            case RNAPOLIS -> {
                List<String> all = new ArrayList<>(named(
                    "rna-output/rnapolis/%s.3db",
                    "1YMO_A", "2K95_A", "2M8K_A", "4PLX_A", "4PLX_B", "4PLX_C"
                ));
                all.addAll(named("test/rnapolis/%s.3db", "rnapolis_complete", "rnapolis_only_sequence", "rnapolis_simple_pairs"));
                yield all;
            }
            case RNAVIEW -> named(
                "rna-output/rnaview/%s.out",
                "1FJG_A_1.pdb", "1YMO_A.pdb", "1YMO_A.pdb_sort", "2K95_A.pdb", "2K95_A.pdb_sort", "2M8K_A.pdb",
                "2M8K_A.pdb_sort", "4PLX_A.pdb", "4PLX_A.pdb_sort", "4V9D_AV_1.pdb"
            );
            case X3DNA -> named(
                "rna-output/x3dna-dssr/%s.json",
                "1FJG_A_1_dssr", "1YMO_A", "1YMO_A_dssr", "2K95_A_dssr", "2M8K_A_dssr", "3J6B_A_A_dssr", "4PLX_A_dssr",
                "4PLX_B_dssr", "4PLX_C_dssr", "5LZA_a_1_dssr"
            );
        };
        for (String path : paths) {
            assertEquals(tool, detectResource(path), path);
        }
    }

    private static List<String> named(String pattern, String... names) {
        return Arrays.stream(names).map(pattern::formatted).toList();
    }
    }
