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
import java.io.File;
import java.io.IOException;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.slf4j.LoggerFactory;

/**
 * The letter of the modified residues of a chain with the full sequence comes from the canonical sequence of its entity
 * ({@code _entity_poly.pdbx_seq_one_letter_code_can}), where every modified residue has the letter of its parent. The
 * parent given by {@code _pdbx_struct_mod_residue} is the fallback.
 *
 * <p>Facts on the fixtures, read from the CIF files with the typed schema of the CIF library: for the chains with the full
 * sequence the canonical sequence, without its blanks and line ends, has as many letters as the entity has rows in
 * {@code _entity_poly_seq}, and only the letters A, C, G, U. 4PLX has one entity for the chains A, B and C; position 1
 * is {@code GTP} (canonical letter G) and position 76 is {@code A23} (canonical letter A); the file has no
 * {@code _pdbx_struct_mod_residue}. In 5LZA {@code v} the residues 8, 21, 55 and 56 ({@code 4SU}, {@code H2U},
 * {@code 5MU}, {@code PSU}) have the canonical letter U, and in 5LZA {@code a} eleven residues have the canonical letter
 * of their parent: in all these 15 positions the canonical letter and the parent of {@code _pdbx_struct_mod_residue}
 * are the same.
 *
 * <p>The variants of the fixtures (a changed canonical sequence) are SYNTHETIC: copies in a temporary directory with
 * exactly one change.
 */
@DisplayName("ChainReferenceReader: letter of the modified residues from the canonical sequence")
class ChainReferenceReaderCanonicalLetterTest {

    private static final String F_4PLX = "mmcif/4PLX.cif";
    private static final String F_NO_SEQRES = "mmcif/4PLX_no_seqres.cif";
    private static final String F_5LZA_V = "mmcif/5LZA_chain_v_C1prime.cif";
    private static final String F_5LZA_A = "mmcif/5LZA_chain_a_C1prime.cif";

    /** The canonical sequence of 4PLX, read from the file in {@link #canonical4plx()} and checked here. */
    private static final int LENGTH_4PLX = 76;

    /** The canonical sequence of 5LZA {@code v}: one line in the file. */
    private static final String CAN_5LZA_V = "CGCGGGGUGGAGCAGCCUGGUAGCUCGUCGGGCUCAUAACCCGAAGAUCGUCGGUUCAAAUCCGGCCCCCGCAACCA";

    /** 5LZA {@code a}: position, residue name and letter of the 11 modified residues. */
    private static final Object[][] MODIFIED_5LZA_A = {
        { 515, "PSU", 'U' },
        { 526, "G7M", 'G' },
        { 965, "2MG", 'G' },
        { 966, "5MC", 'C' },
        { 1206, "2MG", 'G' },
        { 1401, "4OC", 'C' },
        { 1406, "5MC", 'C' },
        { 1497, "UR3", 'U' },
        { 1515, "2MG", 'G' },
        { 1517, "MA6", 'A' },
        { 1518, "MA6", 'A' }
    };

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static File resource(String path) {
        URL url = ChainReferenceReaderCanonicalLetterTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static String text(String path) throws IOException {
        return Files.readString(resource(path).toPath(), StandardCharsets.UTF_8).replace("\r\n", "\n");
    }

    /** The canonical sequence of 4PLX, from the line of the file (a single line, a single entity). */
    private static String canonical4plx() throws IOException {
        Matcher m = Pattern.compile("^_entity_poly\\.pdbx_seq_one_letter_code_can\\s+(\\S+)", Pattern.MULTILINE).matcher(text(F_4PLX));
        assertTrue(m.find());
        assertEquals(LENGTH_4PLX, m.group(1).length());
        return m.group(1);
    }

    /** A copy of a fixture in {@code dir} where {@code from} (found exactly once) is replaced by {@code to}. */
    private static File variant(Path dir, String path, String name, String from, String to) throws IOException {
        String original = text(path);
        int first = original.indexOf(from);
        assertTrue(first >= 0, "not in the file: " + from);
        assertEquals(first, original.lastIndexOf(from), "more than once in the file: " + from);
        Path target = dir.resolve(name);
        Files.writeString(target, original.replace(from, to), StandardCharsets.UTF_8);
        return target.toFile();
    }

    private static ChainReference read(File file, String chain) throws IOException {
        return ChainReferenceReader.read(file, chain);
    }

    private static ChainReference read(String path, String chain) throws IOException {
        return read(resource(path), chain);
    }

    private static String sequenceOf(ChainReference ref) {
        return ref.sequence();
    }

    private record Logged(ChainReference reference, List<String> warnings) {}

    /** Reads a chain and collects the WARN messages of the reader. */
    private static Logged readLogged(File file, String chain) throws IOException {
        Logger logger = (Logger) LoggerFactory.getLogger(ChainReferenceReader.class);
        ListAppender<ILoggingEvent> appender = new ListAppender<>();
        appender.start();
        logger.addAppender(appender);
        try {
            ChainReference ref = read(file, chain);
            List<String> warnings = appender.list
                .stream()
                .filter(e -> e.getLevel() == Level.WARN)
                .map(ILoggingEvent::getFormattedMessage)
                .toList();
            return new Logged(ref, warnings);
        } finally {
            logger.detachAppender(appender);
        }
    }

    /** The residues named exactly A, C, G or U keep their name as letter, whatever the rest says. */
    private static void assertStandardNamesKeepTheirLetter(ChainReference ref) {
        for (ReferenceResidue r : ref.residues()) {
            if (List.of("A", "C", "G", "U").contains(r.residueName())) {
                assertEquals(r.residueName().charAt(0), r.letter(), "position " + r.position());
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  1. 4PLX                                                            //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "chain {0}")
    @ValueSource(strings = { "A", "B", "C" })
    @DisplayName("1. 4PLX: GTP (position 1) has the letter G and A23 (position 76) the letter A; every other position is as before")
    void modifiedResiduesOf4plxTakeTheCanonicalLetter(String chain) throws IOException {
        ChainReference ref = read(F_4PLX, chain);
        String can = canonical4plx();
        assertEquals(LENGTH_4PLX, ref.length());

        assertEquals("GTP", ref.residueAt(1).residueName());
        assertEquals('G', ref.residueAt(1).letter());
        assertEquals("A23", ref.residueAt(76).residueName());
        assertEquals('A', ref.residueAt(76).letter());
        // the residue names are not changed, and the letters of the others are the ones of their names
        assertStandardNamesKeepTheirLetter(ref);
        assertEquals(2, ref.residues().stream().filter(r -> !List.of("A", "C", "G", "U").contains(r.residueName())).count());
        // the whole sequence of the reference is the canonical sequence
        assertEquals(can, sequenceOf(ref));
    }

    // ------------------------------------------------------------------ //
    //  2. 5LZA (the parent of _pdbx_struct_mod_residue and the canonical letter agree)
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("2. Non regressione, 5LZA v: 4SU, H2U, 5MU and PSU (positions 8, 21, 55, 56) have the letter U, as the parent says")
    void modifiedResiduesOf5lzaVKeepTheirLetter() throws IOException {
        ChainReference ref = read(F_5LZA_V, "v");
        assertEquals(CAN_5LZA_V, sequenceOf(ref));
        Map<Integer, String> modified = Map.of(8, "4SU", 21, "H2U", 55, "5MU", 56, "PSU");
        modified.forEach((position, name) -> {
            assertEquals(name, ref.residueAt(position).residueName());
            assertEquals('U', ref.residueAt(position).letter(), name);
        });
        assertStandardNamesKeepTheirLetter(ref);
        assertEquals(4, ref.residues().stream().filter(r -> r.residueName().length() > 1).count());
    }

    @Test
    @DisplayName("2. Non regressione, 5LZA a: the 11 modified residues have the letter of their parent")
    void modifiedResiduesOf5lzaAKeepTheirLetter() throws IOException {
        ChainReference ref = read(F_5LZA_A, "a");
        assertEquals(1539, ref.length());
        for (Object[] m : MODIFIED_5LZA_A) {
            int position = (int) m[0];
            assertEquals(m[1], ref.residueAt(position).residueName(), "position " + position);
            assertEquals((char) (Character) m[2], ref.residueAt(position).letter(), "position " + position);
        }
        assertStandardNamesKeepTheirLetter(ref);
        assertEquals(MODIFIED_5LZA_A.length, ref.residues().stream().filter(r -> r.residueName().length() > 1).count());
        assertTrue(sequenceOf(ref).chars().allMatch(c -> "ACGU".indexOf(c) >= 0), "no N in the sequence");
    }

    // ------------------------------------------------------------------ //
    //  3. Fallback (SYNTHETIC variants)                                   //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("3a. SYNTHETIC, 4PLX with the canonical sequence '?': GTP and A23 go back to N (there is no _pdbx_struct_mod_residue)")
    void withoutCanonicalSequenceThe4plxResiduesAreN(@TempDir Path dir) throws IOException {
        File file = variant(dir, F_4PLX, "4PLX_can_unknown.cif", canonical4plx(), "?");
        Logged logged = readLogged(file, "A");
        assertEquals('N', logged.reference().residueAt(1).letter());
        assertEquals('N', logged.reference().residueAt(76).letter());
        assertStandardNamesKeepTheirLetter(logged.reference());
        assertEquals(List.of(), logged.warnings(), "a missing canonical sequence is not a warning");
    }

    @Test
    @DisplayName("3b. SYNTHETIC, 5LZA v with the canonical sequence '?': the four modified residues keep U from _pdbx_struct_mod_residue")
    void withoutCanonicalSequenceThe5lzaResiduesKeepTheParent(@TempDir Path dir) throws IOException {
        File file = variant(dir, F_5LZA_V, "5LZA_v_can_unknown.cif", CAN_5LZA_V, "?");
        Logged logged = readLogged(file, "v");
        for (int position : List.of(8, 21, 55, 56)) {
            assertEquals('U', logged.reference().residueAt(position).letter(), "position " + position);
        }
        assertEquals(List.of(), logged.warnings());
    }

    @Test
    @DisplayName("3c. SYNTHETIC, 4PLX with a canonical sequence of 75 letters: it is not used (N) and one warning for the chain says why")
    void canonicalSequenceOfTheWrongLengthIsNotUsed(@TempDir Path dir) throws IOException {
        String can = canonical4plx();
        File file = variant(dir, F_4PLX, "4PLX_can_short.cif", can, can.substring(0, can.length() - 1));
        Logged logged = readLogged(file, "A");
        assertEquals('N', logged.reference().residueAt(1).letter());
        assertEquals('N', logged.reference().residueAt(76).letter());
        assertEquals(1, logged.warnings().size(), logged.warnings().toString());
        String warning = logged.warnings().get(0);
        assertTrue(warning.contains("Chain A"), warning);
        assertTrue(warning.contains("canonical sequence"), warning);
        assertTrue(warning.contains("75 letters") && warning.contains("76 positions"), warning);
    }

    @Test
    @DisplayName("3d. SYNTHETIC, 5LZA v with the letter 8 of the canonical sequence changed from U to C: the canonical sequence wins for 4SU, with a warning; the others are unchanged")
    void canonicalSequenceWinsOverTheParent(@TempDir Path dir) throws IOException {
        // position 8 is the letter after the seven of "CGCGGGG"
        String changed = CAN_5LZA_V.substring(0, 7) + "C" + CAN_5LZA_V.substring(8);
        assertEquals(CAN_5LZA_V.length(), changed.length());
        File file = variant(dir, F_5LZA_V, "5LZA_v_can_conflict.cif", CAN_5LZA_V, changed);
        Logged logged = readLogged(file, "v");
        assertEquals('C', logged.reference().residueAt(8).letter());
        assertEquals("4SU", logged.reference().residueAt(8).residueName());
        for (int position : List.of(21, 55, 56)) {
            assertEquals('U', logged.reference().residueAt(position).letter(), "position " + position);
        }
        assertEquals(1, logged.warnings().size(), logged.warnings().toString());
        String warning = logged.warnings().get(0);
        assertTrue(warning.contains("Chain v"), warning);
        assertTrue(warning.contains("position 8") && warning.contains("4SU"), warning);
        assertTrue(warning.contains("says C") && warning.contains("says U"), warning);
    }

    @Test
    @DisplayName("3e. SYNTHETIC, 4PLX with the letter N at position 1 of the canonical sequence: GTP falls back to N; A23 keeps A")
    void canonicalLetterThatIsNotARnaLetterFallsBack(@TempDir Path dir) throws IOException {
        String can = canonical4plx();
        File file = variant(dir, F_4PLX, "4PLX_can_n.cif", can, "N" + can.substring(1));
        Logged logged = readLogged(file, "A");
        assertEquals('N', logged.reference().residueAt(1).letter());
        assertEquals('A', logged.reference().residueAt(76).letter());
        assertEquals(List.of(), logged.warnings());
    }

    // ------------------------------------------------------------------ //
    //  4. Chain without the full sequence                                 //
    // ------------------------------------------------------------------ //

    @ParameterizedTest(name = "chain {0}")
    @ValueSource(strings = { "A", "B", "C" })
    @DisplayName("4. Non regressione, 4PLX without _entity_poly_seq: the position is not the one of the canonical sequence, so GTP and A23 stay N")
    void withoutTheFullSequenceTheLettersAreAsBefore(String chain) throws IOException {
        ChainReference ref = read(F_NO_SEQRES, chain);
        assertEquals(ReferenceSource.MMCIF_WITHOUT_SEQRES, ref.source());
        List<ReferenceResidue> modified = ref.residues().stream().filter(r -> !List.of("A", "C", "G", "U").contains(r.residueName())).toList();
        assertEquals(List.of("GTP", "A23"), modified.stream().map(ReferenceResidue::residueName).toList());
        assertEquals(List.of('N', 'N'), modified.stream().map(ReferenceResidue::letter).toList());
        assertStandardNamesKeepTheirLetter(ref);
    }

    // ------------------------------------------------------------------ //
    //  5. The letter depends on the position in the canonical sequence    //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("5. SYNTHETIC, 4PLX with the letters 1 and 76 of the canonical sequence changed to U and C: the three chains of the entity get them")
    void theLetterDependsOnThePositionNotOnTheChain(@TempDir Path dir) throws IOException {
        String can = canonical4plx();
        String changed = "U" + can.substring(1, can.length() - 1) + "C";
        File file = variant(dir, F_4PLX, "4PLX_can_changed.cif", can, changed);
        for (String chain : List.of("A", "B", "C")) {
            ChainReference ref = read(file, chain);
            assertEquals('U', ref.residueAt(1).letter(), "chain " + chain);
            assertEquals('C', ref.residueAt(76).letter(), "chain " + chain);
            assertEquals("GTP", ref.residueAt(1).residueName());
            assertEquals("A23", ref.residueAt(76).residueName());
            assertStandardNamesKeepTheirLetter(ref);
        }
    }

    @Test
    @DisplayName("5. SYNTHETIC, 4PLX with the letter 2 of the canonical sequence changed from G to C: the residue G at position 2 keeps its own letter")
    void aResidueWithAStandardNameDoesNotLookAtTheCanonicalSequence(@TempDir Path dir) throws IOException {
        String can = canonical4plx();
        assertEquals('G', can.charAt(1));
        File file = variant(dir, F_4PLX, "4PLX_can_second.cif", can, can.charAt(0) + "C" + can.substring(2));
        ChainReference ref = read(file, "A");
        assertEquals("G", ref.residueAt(2).residueName());
        assertEquals('G', ref.residueAt(2).letter());
        assertEquals('G', ref.residueAt(1).letter(), "GTP: the canonical letter at position 1 is unchanged");
    }

    // ------------------------------------------------------------------ //
    //  Conflicts in the fixtures of the repository                        //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("No fixture of the repository has a canonical letter that differs from the parent of _pdbx_struct_mod_residue, and no one has a canonical sequence of the wrong length")
    void noWarningOnTheFixtures() throws IOException {
        String[][] chains = {
            { F_4PLX, "A" }, { F_4PLX, "B" }, { F_4PLX, "C" }, { F_5LZA_V, "v" }, { F_5LZA_A, "a" }, { "mmcif/1FJG_chain_A_C1prime.cif", "A" },
            { "mmcif/4V9D_chain_AV_C1prime.cif", "AV" }, { "mmcif/2K95_model1.cif", "A" }, { "mmcif/2K95_models1-2.cif", "A" }
        };
        int warnings = 0;
        for (String[] c : chains) {
            warnings += (int) readLogged(resource(c[0]), c[1]).warnings().stream().filter(w -> w.contains("canonical")).count();
        }
        assertEquals(0, warnings);
    }
}
