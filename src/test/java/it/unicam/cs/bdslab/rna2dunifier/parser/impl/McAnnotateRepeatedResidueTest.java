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

import it.unicam.cs.bdslab.rna2dunifier.OutputFormat;
import it.unicam.cs.bdslab.rna2dunifier.RnaUnifier;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.ByteArrayInputStream;
import java.io.File;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.text.ParseException;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/**
 * A residue that is listed twice in the residue section of an mc-annotate output is rejected, with the line and the
 * column of its second occurrence; a residue is the chain, the number and the insertion code together, so the same
 * number with another insertion code, or in another chain, is another residue.
 *
 * <p>Every input is SYNTHETIC. The residue lines are copied from the real output of 1FJG chain A
 * ({@code 1FJG_A_1_MC_ANNOTATE.txt}: {@code A5 : U C4p_exo anti}, {@code A6 : G C3p_endo syn}, {@code A190 : C C3p_endo anti},
 * {@code A190.A : C C3p_endo anti}), the section lines from the other sections of the same file, and the base-pair line has
 * the form of the real ones ({@code A9-A25 : G-C Ww/Ww pairing antiparallel cis XIX}). In each text the residue
 * section starts at line 1 and every line begins at column 0, so the lines and columns that the tests expect are the ones
 * counted on the text as written here.
 */
@DisplayName("McAnnotateParser – residue lines that are repeated")
class McAnnotateRepeatedResidueTest {

    private static final String RESIDUES = "Residue conformations -------------------------------------------\n";

    private static final String SECTIONS =
        "Adjacent stackings ----------------------------------------------\n" +
        "Non-Adjacent stackings ------------------------------------------\n" +
        "Number of stackings = 0\n" +
        "Number of adjacent stackings = 0\n" +
        "Number of non adjacent stackings = 0\n" +
        "Base-pairs ------------------------------------------------------\n";

    private static String text(String residueLines, String basePairLines) {
        return RESIDUES + residueLines + SECTIONS + basePairLines;
    }

    private static ExtendedRNASecondaryStructure parse(String text) throws Exception {
        return new McAnnotateParser().parse(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)));
    }

    @Test
    @DisplayName("two identical residue lines: ParseException with the line, the column and the residue of the second one")
    void adjacentRepetitionIsRejected() {
        // line 1: header; 2: A5; 3: A5 again
        String text = text("A5 : U C4p_exo anti\nA5 : U C4p_exo anti\nA6 : G C3p_endo syn\n", "");

        ParseException e = assertThrows(ParseException.class, () -> parse(text));

        assertEquals("line 3:0 the residue 'A5' appears twice in the residue list", e.getMessage());
        assertEquals(0, e.getErrorOffset());
    }

    @Test
    @DisplayName("a repetition that is not adjacent is rejected, and the message names the line of the second occurrence")
    void repetitionThatIsNotAdjacentIsRejected() {
        // line 1: header; 2: A5, 3: A6, 4: A190, 5: A190.A, 6: A5 again
        String text = text(
            "A5 : U C4p_exo anti\nA6 : G C3p_endo syn\nA190 : C C3p_endo anti\nA190.A : C C3p_endo anti\nA5 : U C4p_exo anti\n",
            ""
        );

        ParseException e = assertThrows(ParseException.class, () -> parse(text));

        assertEquals("line 6:0 the residue 'A5' appears twice in the residue list", e.getMessage());
        assertEquals(0, e.getErrorOffset());
    }

    @Test
    @DisplayName("a residue with an insertion code repeated: the message has the residue as it is written, with the code")
    void repeatedResidueWithInsertionCodeIsRejected() {
        // line 1: header; 2: A190, 3: A190.A, 4: A190.A again
        String text = text("A190 : C C3p_endo anti\nA190.A : C C3p_endo anti\nA190.A : C C3p_endo anti\n", "");

        ParseException e = assertThrows(ParseException.class, () -> parse(text));

        assertEquals("line 4:0 the residue 'A190.A' appears twice in the residue list", e.getMessage());
    }

    @Test
    @DisplayName("the same number with and without an insertion code are two residues: no error, two positions")
    void sameNumberWithAnotherInsertionCodeIsValid() throws Exception {
        String text = text(
            "A190 : C C3p_endo anti\nA190.A : C C3p_endo anti\nA6 : G C3p_endo syn\n",
            "A190-A190.A : C-C Ww/Ww pairing antiparallel cis XIX\n"
        );

        ExtendedRNASecondaryStructure s = parse(text);

        assertEquals("CCG", s.getSequence());
        assertEquals(1, s.getPairs().size());
        Pair p = s.getPairs().get(0);
        assertEquals(0, p.getPos1());
        assertEquals(1, p.getPos2());
        assertEquals(190, p.getResidue1().getAuthSeqId());
        assertNull(p.getResidue1().getInsertionCode());
        assertEquals("A", p.getResidue2().getInsertionCode());
    }

    @Test
    @DisplayName("the same number in two chains are two residues: no error, two positions")
    void sameNumberInAnotherChainIsValid() throws Exception {
        String text = text("A5 : U C4p_exo anti\nB5 : G C3p_endo syn\n", "A5-B5 : U-G Ww/Ww pairing antiparallel cis XIX\n");

        ExtendedRNASecondaryStructure s = parse(text);

        assertEquals("UG", s.getSequence());
        assertEquals(1, s.getPairs().size());
        Pair p = s.getPairs().get(0);
        assertEquals(0, p.getPos1());
        assertEquals(1, p.getPos2());
        assertEquals("A", p.getResidue1().getAuthAsymId());
        assertEquals("B", p.getResidue2().getAuthAsymId());
    }

    @Test
    @DisplayName("through RnaUnifier the caller gets the ParseException: with the tool given, detected, and with a reference")
    void theCallerGetsTheException(@TempDir Path dir) throws Exception {
        String text = text("A5 : U C4p_exo anti\nA6 : G C3p_endo syn\nA5 : U C4p_exo anti\n", "");
        RnaUnifier unifier = new RnaUnifier();
        String expected = "line 4:0 the residue 'A5' appears twice in the residue list";

        ParseException typed = assertThrows(
            ParseException.class,
            () -> unifier.process(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)), ToolType.MCANNOTATE, OutputFormat.BPSEQ)
        );
        assertEquals(expected, typed.getMessage());

        ParseException detected = assertThrows(
            ParseException.class,
            () -> unifier.process(new ByteArrayInputStream(text.getBytes(StandardCharsets.UTF_8)), OutputFormat.BPSEQ)
        );
        assertEquals(expected, detected.getMessage());

        File toolOutput = dir.resolve("repeated.txt").toFile();
        Files.writeString(toolOutput.toPath(), text);
        URL url = McAnnotateRepeatedResidueTest.class.getClassLoader().getResource("mmcif/4PLX.cif");
        assertNotNull(url);
        File reference = toUri(url);
        ParseException withReference = assertThrows(
            ParseException.class,
            () -> unifier.parseLocal(toolOutput, ToolType.MCANNOTATE, reference, "B")
        );
        assertEquals(expected, withReference.getMessage());
    }

    private static File toUri(URL url) {
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }
}
