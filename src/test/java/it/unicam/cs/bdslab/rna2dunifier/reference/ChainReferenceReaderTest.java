/*
 * Copyright 2026 Francesco Palozzi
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

import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.net.Proxy;
import java.net.ProxySelector;
import java.net.SocketAddress;
import java.net.URI;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.concurrent.CopyOnWriteArrayList;
import org.biojava.nbio.structure.chem.ChemCompGroupFactory;
import org.biojava.nbio.structure.chem.ChemCompProvider;
import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/**
 * Tests of {@link ChainReferenceReader} on the fixtures in {@code src/test/resources/mmcif}.
 *
 * <p>Every expected value was checked on the text of the fixtures, independently of BioJava: either
 * hard-coded after a check with a script (the comment says which), or recomputed here by {@link MiniCif}
 * (a minimal reader of the {@code .cif} text, no BioJava) or by reading the columns of the PDB file.
 */
@DisplayName("ChainReferenceReader")
class ChainReferenceReaderTest {

    private static final String F_4PLX = "mmcif/4PLX.cif";
    private static final String F_NO_SEQRES = "mmcif/4PLX_no_seqres.cif";
    private static final String F_PDB = "mmcif/4PLX_chain_B.pdb";
    private static final String F_2K95 = "mmcif/2K95_model1.cif";
    private static final String F_5LZA_A = "mmcif/5LZA_chain_a_C1prime.cif";
    private static final String F_5LZA_V = "mmcif/5LZA_chain_v_C1prime.cif";

    private static final List<String> NETWORK_ATTEMPTS = new CopyOnWriteArrayList<>();
    private static ProxySelector originalSelector;

    @BeforeAll
    static void recordNetworkAttempts() {
        originalSelector = ProxySelector.getDefault();
        ProxySelector.setDefault(
            new ProxySelector() {
                @Override
                public List<Proxy> select(URI uri) {
                    NETWORK_ATTEMPTS.add(String.valueOf(uri));
                    throw new IllegalStateException("Network access attempted by a test: " + uri);
                }

                @Override
                public void connectFailed(URI uri, SocketAddress sa, IOException ioe) {}
            }
        );
    }

    @AfterAll
    static void restoreSelector() {
        ProxySelector.setDefault(originalSelector);
    }

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static InputStream open(String resource) {
        InputStream is = ChainReferenceReaderTest.class.getClassLoader().getResourceAsStream(resource);
        assertNotNull(is, "Resource not found: " + resource);
        return is;
    }

    private static File file(String resource) {
        URL url = ChainReferenceReaderTest.class.getClassLoader().getResource(resource);
        assertNotNull(url, "Resource not found: " + resource);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static char letterOf(String name) {
        return List.of("A", "C", "G", "U").contains(name) ? name.charAt(0) : 'N';
    }

    /** mon_id list of an entity ordered by num, from _entity_poly_seq (num must be exactly 1..N). */
    private static List<String> entityPolySeq(MiniCif cif, String entityId) {
        List<String> monIds = new ArrayList<>();
        for (Map<String, String> r : cif.rows("_entity_poly_seq")) {
            if (r.get("entity_id").equals(entityId)) {
                assertEquals(monIds.size() + 1, Integer.parseInt(r.get("num")), "num must be 1..N, in order");
                monIds.add(r.get("mon_id"));
            }
        }
        return monIds;
    }

    /** seq_id -> auth_seq_num for the residues observed in _pdbx_poly_seq_scheme of a label_asym_id. */
    private static Map<Integer, Integer> authBySeqId(MiniCif cif, String labelAsymId) {
        Map<Integer, Integer> map = new TreeMap<>();
        for (Map<String, String> r : cif.rows("_pdbx_poly_seq_scheme")) {
            if (r.get("asym_id").equals(labelAsymId) && !r.get("auth_seq_num").equals("?")) {
                map.put(Integer.parseInt(r.get("seq_id")), Integer.parseInt(r.get("auth_seq_num")));
            }
        }
        return map;
    }

    /** The invariants every reference with SEQRES must meet, checked against the text of the file. */
    private static void assertMatchesFile(ChainReference ref, MiniCif cif, String labelAsymId, String entityId) {
        List<String> monIds = entityPolySeq(cif, entityId);
        Map<Integer, Integer> auth = authBySeqId(cif, labelAsymId);
        assertEquals(monIds.size(), ref.length());
        StringBuilder letters = new StringBuilder();
        for (int pos = 1; pos <= monIds.size(); pos++) {
            ReferenceResidue r = ref.residueAt(pos);
            assertEquals(pos, r.position());
            assertEquals(monIds.get(pos - 1), r.residueName(), "name at " + pos);
            assertEquals(letterOf(monIds.get(pos - 1)), r.letter(), "letter at " + pos);
            letters.append(letterOf(monIds.get(pos - 1)));
            if (auth.containsKey(pos)) {
                assertTrue(r.modelled(), "modelled at " + pos);
                assertEquals(auth.get(pos), r.authSeqId(), "auth at " + pos);
            } else {
                assertFalse(r.modelled(), "unmodelled at " + pos);
                assertNull(r.authSeqId());
                assertNull(r.insertionCode());
            }
        }
        assertEquals(letters.toString(), ref.sequence());
    }

    private static List<Integer> unmodelledPositions(ChainReference ref) {
        return ref.residues().stream().filter(r -> !r.modelled()).map(ReferenceResidue::position).toList();
    }

    // ------------------------------------------------------------------ //
    //  1-2. mmCIF with SEQRES: 4PLX                                       //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("1. 4PLX catena B (con SEQRES): 76 posizioni, non modellati 56-58, GTP in 1 e A23 in 76")
    void mmcifWithSeqres4plxChainB() throws IOException {
        ChainReference ref = ChainReferenceReader.read(file(F_4PLX), "B");
        assertEquals(ReferenceSource.MMCIF_WITH_SEQRES, ref.source());
        assertEquals("B", ref.authChainId());
        assertEquals(1, ref.modelNumber());
        // Checked with a script on the downloaded 4PLX.cif: _entity_poly_seq entity 1 has 76 rows (num 1..76),
        // GTP at 1 and A23 at 76; chain B (label B, entity 1) has no _atom_site row for seq_id 56, 57, 58 (their
        // auth_seq_num in _pdbx_poly_seq_scheme is "?"), every other position has atoms and auth_seq_num == seq_id.
        assertEquals(76, ref.length());
        assertEquals(List.of(56, 57, 58), unmodelledPositions(ref));
        // names, letters and author numbers recomputed from the text of the file
        assertMatchesFile(ref, new MiniCif(F_4PLX), "B", "1");

        ReferenceResidue gtp = ref.residueAt(1);
        assertEquals("GTP", gtp.residueName());
        assertEquals('N', gtp.letter());
        assertTrue(gtp.modelled());
        assertEquals(1, gtp.authSeqId());
        ReferenceResidue a23 = ref.residueAt(76);
        assertEquals("A23", a23.residueName());
        assertEquals('N', a23.letter());
        assertEquals(76, a23.authSeqId());

        for (int pos : List.of(56, 57, 58)) {
            ReferenceResidue r = ref.residueAt(pos);
            assertFalse(r.modelled());
            assertNull(r.authSeqId());
            assertNull(r.insertionCode());
        }
        assertEquals(73, ref.residues().stream().filter(ReferenceResidue::modelled).count());
    }

    @Test
    @DisplayName("2. 4PLX catena A (tutti modellati) e catena C (non modellati 55-59)")
    void mmcifWithSeqres4plxChainsAandC() throws IOException {
        MiniCif cif = new MiniCif(F_4PLX);
        // Checked with a script on the downloaded file: chain A has atoms for all 76 positions; chain C has none
        // for seq_id 55, 56, 57, 58, 59.
        ChainReference a = ChainReferenceReader.read(file(F_4PLX), "A");
        assertEquals(76, a.length());
        assertEquals(List.of(), unmodelledPositions(a));
        assertMatchesFile(a, cif, "A", "1");

        ChainReference c = ChainReferenceReader.read(file(F_4PLX), "C");
        assertEquals(76, c.length());
        assertEquals(List.of(55, 56, 57, 58, 59), unmodelledPositions(c));
        assertMatchesFile(c, cif, "C", "1");
        // the three chains share entity 1: same sequence
        assertEquals(a.sequence(), c.sequence());
        assertEquals(a.sequence(), ChainReferenceReader.read(file(F_4PLX), "B").sequence());
    }

    // ------------------------------------------------------------------ //
    //  3-5. mmCIF with SEQRES: 2K95, 5LZA a and v                         //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("3. 2K95 catena A: 48 posizioni, numeri d'autore 93-121 e 166-184 (salto), findByAuthor prima e dopo il salto")
    void mmcif2k95() throws IOException {
        ChainReference ref = ChainReferenceReader.read(file(F_2K95), "A");
        assertEquals(ReferenceSource.MMCIF_WITH_SEQRES, ref.source());
        // Checked with a script on the downloaded 2K95.cif: 48 residues, all modelled; auth_seq_num - seq_id is 92
        // for seq_id 1-29 (auth 93-121) and 136 for seq_id 30-48 (auth 166-184): auth 122-165 do not exist.
        assertEquals(48, ref.length());
        assertEquals(List.of(), unmodelledPositions(ref));
        assertMatchesFile(ref, new MiniCif(F_2K95), "A", "1");
        for (int pos = 1; pos <= 48; pos++) {
            assertEquals(pos + (pos <= 29 ? 92 : 136), ref.residueAt(pos).authSeqId(), "auth at " + pos);
        }
        assertEquals(1, ref.findByAuthor(93, null).orElseThrow().position());
        assertEquals(29, ref.findByAuthor(121, null).orElseThrow().position());
        assertEquals(30, ref.findByAuthor(166, null).orElseThrow().position());
        assertEquals(48, ref.findByAuthor(184, null).orElseThrow().position());
        assertTrue(ref.findByAuthor(122, null).isEmpty());
        assertTrue(ref.findByAuthor(30, null).isEmpty(), "30 is a position, not an author number, here");
    }

    @Test
    @DisplayName("4. 5LZA catena a (16S): 1539 posizioni, numero d'autore = posizione + 1, 11 residui modificati con lettera N")
    void mmcif5lzaChainA() throws IOException {
        ChainReference ref = ChainReferenceReader.read(file(F_5LZA_A), "a");
        assertEquals(ReferenceSource.MMCIF_WITH_SEQRES, ref.source());
        // Checked with a script on the downloaded 5LZA.cif: entity 1 has 1539 residues, all modelled, and
        // auth_seq_num - seq_id is 1 for every one (the 16S numbering starts at 2: first 1->2, last 1539->1540).
        assertEquals(1539, ref.length());
        assertEquals(List.of(), unmodelledPositions(ref));
        MiniCif cif = new MiniCif(F_5LZA_A);
        assertMatchesFile(ref, cif, "A", "1");
        for (ReferenceResidue r : ref.residues()) {
            assertEquals(r.position() + 1, r.authSeqId());
        }
        assertEquals(2, ref.residueAt(1).authSeqId());
        assertEquals(1540, ref.residueAt(1539).authSeqId());
        assertEquals("A", ref.residueAt(1).residueName());
        assertEquals('A', ref.residueAt(1).letter());
        assertEquals("U", ref.residueAt(1539).residueName());

        // The modified residues are those of _pdbx_struct_mod_residue (script on the downloaded file: PSU 515->516,
        // G7M 526->527, 2MG 965->966 ...): name as in the file, letter N, author number as in the file.
        List<Map<String, String>> mods = cif.rows("_pdbx_struct_mod_residue");
        assertEquals(11, mods.size());
        for (Map<String, String> m : mods) {
            ReferenceResidue r = ref.residueAt(Integer.parseInt(m.get("label_seq_id")));
            assertEquals(m.get("label_comp_id"), r.residueName());
            assertEquals('N', r.letter());
            assertEquals(Integer.parseInt(m.get("auth_seq_id")), r.authSeqId());
            assertTrue(r.modelled());
        }
        assertEquals("PSU", ref.residueAt(515).residueName());
        assertEquals(516, ref.residueAt(515).authSeqId());
        assertEquals("G7M", ref.residueAt(526).residueName());
        assertEquals(527, ref.residueAt(526).authSeqId());
        assertEquals(11, ref.residues().stream().filter(r -> r.letter() == 'N').count());
    }

    @Test
    @DisplayName("5. 5LZA catena v (tRNA): la posizione 18 è il numero 17 con codice d'inserzione A; findByAuthor e findAllByAuthSeqId")
    void mmcif5lzaChainVInsertionCode() throws IOException {
        ChainReference ref = ChainReferenceReader.read(file(F_5LZA_V), "v");
        assertEquals(ReferenceSource.MMCIF_WITH_SEQRES, ref.source());
        MiniCif cif = new MiniCif(F_5LZA_V);
        // Checked with a script on the downloaded 5LZA.cif: entity 22 has 77 residues, all modelled. In
        // _pdbx_poly_seq_scheme seq_id 17 has auth_seq_num 17 (no code), seq_id 18 has auth_seq_num 17 with
        // pdb_ins_code A, seq_id 19 has 18: auth - seq_id is 0 for seq_id 1-17 and -1 for 18-77. It is the only
        // insertion code in the scheme.
        assertEquals(77, ref.length());
        assertEquals(List.of(), unmodelledPositions(ref));
        assertMatchesFile(ref, cif, "V", "22");

        ReferenceResidue p17 = ref.residueAt(17);
        assertEquals(17, p17.authSeqId());
        assertNull(p17.insertionCode());
        assertEquals("C", p17.residueName());
        ReferenceResidue p18 = ref.residueAt(18);
        assertEquals(17, p18.authSeqId());
        assertEquals("A", p18.insertionCode());
        assertEquals("U", p18.residueName());
        assertEquals(18, ref.residueAt(19).authSeqId());
        assertEquals(1, ref.residues().stream().filter(r -> r.insertionCode() != null).count());

        // exact key: with the code A it is position 18; without code it is position 17 (also author number 17)
        assertEquals(18, ref.findByAuthor(17, "A").orElseThrow().position());
        assertEquals(17, ref.findByAuthor(17, null).orElseThrow().position());
        assertTrue(ref.findByAuthor(17, "B").isEmpty());
        assertTrue(ref.findByAuthor(18, "A").isEmpty());
        // findAllByAuthSeqId: every modelled residue with number 17, whatever the code, in position order
        assertEquals(List.of(17, 18), ref.findAllByAuthSeqId(17).stream().map(ReferenceResidue::position).toList());
        assertEquals(List.of(19), ref.findAllByAuthSeqId(18).stream().map(ReferenceResidue::position).toList());
        assertEquals(List.of(), ref.findAllByAuthSeqId(500));

        // the modified residues of the chain (_pdbx_struct_mod_residue: 4SU 8, H2U 21, 5MU 55, PSU 56) are N
        assertEquals("4SU", ref.residueAt(8).residueName());
        assertEquals('N', ref.residueAt(8).letter());
        assertEquals(4, ref.residues().stream().filter(r -> r.letter() == 'N').count());
    }

    // ------------------------------------------------------------------ //
    //  6-7. Without SEQRES: mmCIF without _entity_poly_seq, and PDB       //
    // ------------------------------------------------------------------ //

    /** Author numbers of the polymer residues of chain B in the order of the _atom_site rows. */
    private static List<Integer> authNumbersInFileOrder(MiniCif cif) {
        List<Integer> numbers = new ArrayList<>();
        for (Map<String, String> r : cif.rows("_atom_site")) {
            if (r.get("label_asym_id").equals("B")) {
                int n = Integer.parseInt(r.get("auth_seq_id"));
                if (numbers.isEmpty() || numbers.get(numbers.size() - 1) != n) {
                    numbers.add(n);
                }
            }
        }
        return numbers;
    }

    @Test
    @DisplayName("6. 4PLX senza _entity_poly_seq, catena B: posizioni ordinali 1..73, numeri d'autore originali, tutti modellati")
    void mmcifWithoutSeqres() throws IOException {
        ChainReference ref = ChainReferenceReader.read(file(F_NO_SEQRES), "B");
        assertEquals(ReferenceSource.MMCIF_WITHOUT_SEQRES, ref.source());
        // Checked with a script: the fixture has no _entity_poly_seq; chain B has atoms for 73 residues (no atoms for
        // 56, 57, 58), author numbers 1-55 and 59-76 in that order, GTP first and A23 last (the ordinal skips 56-58).
        List<Integer> expected = new ArrayList<>();
        for (int n = 1; n <= 76; n++) {
            if (n < 56 || n > 58) expected.add(n);
        }
        assertEquals(expected, authNumbersInFileOrder(new MiniCif(F_NO_SEQRES)), "independent: _atom_site order");
        assertEquals(73, ref.length());
        for (int pos = 1; pos <= 73; pos++) {
            ReferenceResidue r = ref.residueAt(pos);
            assertEquals(pos, r.position());
            assertTrue(r.modelled());
            assertEquals(expected.get(pos - 1), r.authSeqId(), "auth at " + pos);
            assertNull(r.insertionCode());
        }
        assertEquals("GTP", ref.residueAt(1).residueName());
        assertEquals('N', ref.residueAt(1).letter());
        assertEquals("A23", ref.residueAt(73).residueName());
        assertEquals('N', ref.residueAt(73).letter());
        assertEquals(76, ref.residueAt(73).authSeqId());
        // positions after the gap are shifted by 3 with respect to the SEQRES numbering of the same chain
        assertEquals(59, ref.residueAt(56).authSeqId());
        // letters of the 73 observed residues, from _pdbx_poly_seq_scheme (still in the fixture): mon_id of the
        // rows of asym B whose auth_seq_num is not "?"
        StringBuilder letters = new StringBuilder();
        for (Map<String, String> r : new MiniCif(F_NO_SEQRES).rows("_pdbx_poly_seq_scheme")) {
            if (r.get("asym_id").equals("B") && !r.get("auth_seq_num").equals("?")) {
                letters.append(letterOf(r.get("mon_id")));
            }
        }
        assertEquals(73, letters.length());
        assertEquals(letters.toString(), ref.sequence());
    }

    @Test
    @DisplayName("7. 4PLX in formato PDB, catena B: 73 residui, acque escluse, stesse coppie (posizione, numero) del CIF senza SEQRES")
    void pdbChain() throws IOException {
        ChainReference pdb = ChainReferenceReader.read(file(F_PDB), "B");
        assertEquals(ReferenceSource.PDB, pdb.source());
        assertEquals("B", pdb.authChainId());

        // Independent of BioJava: the residues of the PDB file, from the fixed columns (resName 18-20, resSeq 23-26,
        // iCode 27), HOH left out. Checked: 17 waters (HOH 101-117) and 73 residues, GTP first, A23 last.
        List<String> fileResidues = new ArrayList<>();
        int waters = 0;
        String last = null;
        try (var lines = Files.lines(file(F_PDB).toPath(), StandardCharsets.US_ASCII)) {
            for (String line : (Iterable<String>) lines::iterator) {
                if (!line.startsWith("ATOM") && !line.startsWith("HETATM")) continue;
                String key = line.substring(17, 20).trim() + ":" + line.substring(22, 26).trim() + line.substring(26, 27).trim();
                if (line.substring(17, 20).equals("HOH")) {
                    if (!key.equals(last)) waters++;
                } else if (!key.equals(last)) {
                    fileResidues.add(key);
                }
                last = key;
            }
        }
        assertEquals(17, waters);
        assertEquals(73, fileResidues.size());
        assertEquals("GTP:1", fileResidues.get(0));
        assertEquals("A23:76", fileResidues.get(72));

        assertEquals(73, pdb.length());
        for (int pos = 1; pos <= 73; pos++) {
            ReferenceResidue r = pdb.residueAt(pos);
            assertEquals(fileResidues.get(pos - 1), r.residueName() + ":" + r.authSeqId(), "residue at " + pos);
            assertTrue(r.modelled());
            assertNull(r.insertionCode());
        }
        assertTrue(pdb.residues().stream().noneMatch(r -> r.residueName().equals("HOH")));

        // same (position, authSeqId) pairs and same names as the mmCIF without SEQRES
        ChainReference cif = ChainReferenceReader.read(file(F_NO_SEQRES), "B");
        assertEquals(cif.length(), pdb.length());
        for (int pos = 1; pos <= 73; pos++) {
            assertEquals(cif.residueAt(pos).authSeqId(), pdb.residueAt(pos).authSeqId());
            assertEquals(cif.residueAt(pos).residueName(), pdb.residueAt(pos).residueName());
            assertEquals(cif.residueAt(pos).letter(), pdb.residueAt(pos).letter());
        }
        assertEquals(cif.sequence(), pdb.sequence());
    }

    // ------------------------------------------------------------------ //
    //  8. Errors                                                          //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("8. Errori: estensione sconosciuta, catena inesistente, modello fuori intervallo, file inesistente o illeggibile")
    void errors(@TempDir Path tempDir) throws IOException {
        // unknown extension: checked before the file is even opened
        IllegalArgumentException ext = assertThrows(
            IllegalArgumentException.class,
            () -> ChainReferenceReader.read(new File("structure.txt"), "A")
        );
        assertTrue(ext.getMessage().contains("structure.txt"), ext.getMessage());
        // the extension is case-insensitive: a missing .CIF is a missing file, not a wrong type
        assertThrows(IOException.class, () -> ChainReferenceReader.read(tempDir.resolve("MISSING.CIF").toFile(), "A"));

        // 4PLX has the polymer author chains A, B, C (water chains D, E, F are not polymer chains)
        // (checked on the file: _struct_asym A,B,C entity 1 polymer, D,E,F entity 2 water)
        for (String chain : List.of("Z", "D", "")) {
            IllegalArgumentException e = assertThrows(
                IllegalArgumentException.class,
                () -> ChainReferenceReader.read(file(F_4PLX), chain)
            );
            assertTrue(e.getMessage().contains("[A, B, C]"), e.getMessage());
        }
        // chain names are case-sensitive: in 5LZA the fixture holds the chain "a", not "A"
        assertThrows(IllegalArgumentException.class, () -> ChainReferenceReader.read(file(F_5LZA_A), "A"));

        // model out of range: 4PLX has one model
        IllegalArgumentException model = assertThrows(
            IllegalArgumentException.class,
            () -> ChainReferenceReader.read(file(F_4PLX), "B", 2)
        );
        assertTrue(model.getMessage().contains("1 model"), model.getMessage());
        assertThrows(IllegalArgumentException.class, () -> ChainReferenceReader.read(file(F_4PLX), "B", 0));
        assertEquals(1, ChainReferenceReader.read(file(F_4PLX), "B", 1).modelNumber());

        // missing file
        assertThrows(IOException.class, () -> ChainReferenceReader.read(tempDir.resolve("missing.cif").toFile(), "A"));
        assertThrows(IOException.class, () -> ChainReferenceReader.read(tempDir.resolve("missing.pdb").toFile(), "A"));

        // unreadable content: BioJava's parsing error is wrapped in an IOException
        Path bad = tempDir.resolve("bad.cif");
        Files.writeString(bad, "this is not a cif file\nloop_\n_foo.bar\n1 2 3\n");
        assertThrows(IOException.class, () -> ChainReferenceReader.read(bad.toFile(), "A"));
        Path empty = tempDir.resolve("empty.cif");
        Files.writeString(empty, "");
        assertThrows(IOException.class, () -> ChainReferenceReader.read(empty.toFile(), "A"));
        // a PDB with no usable record gives no model: also an IOException
        Path badPdb = tempDir.resolve("bad.pdb");
        Files.writeString(badPdb, "garbage line\nATOM  broken\n");
        assertThrows(IOException.class, () -> ChainReferenceReader.read(badPdb.toFile(), "A"));
    }

    @Test
    @DisplayName("8b. Più modelli: 2K95 completo non è nelle fixture, ma il modello 2 di un file a un modello è rifiutato con il numero di modelli")
    void modelNumberIsOneBased() throws IOException {
        // 2K95_model1.cif keeps the first of the 20 NMR models only (1,525 atom rows, checked with a script)
        assertEquals(1, ChainReferenceReader.read(file(F_2K95), "A", 1).modelNumber());
        IllegalArgumentException e = assertThrows(
            IllegalArgumentException.class,
            () -> ChainReferenceReader.read(file(F_2K95), "A", 2)
        );
        assertTrue(e.getMessage().contains("1 model"), e.getMessage());
    }

    // ------------------------------------------------------------------ //
    //  9. Invariants and immutability                                     //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("9. ReferenceResidue verifica le invarianti; ChainReference è immutabile e controlla le posizioni")
    void invariantsAndImmutability() throws IOException {
        // valid
        assertDoesNotThrow(() -> new ReferenceResidue(1, "G", 'G', true, 5, null));
        assertDoesNotThrow(() -> new ReferenceResidue(1, "G", 'G', true, 5, "A"));
        assertDoesNotThrow(() -> new ReferenceResidue(2, "U", 'U', false, null, null));
        // invalid
        assertThrows(IllegalArgumentException.class, () -> new ReferenceResidue(0, "G", 'G', true, 5, null));
        assertThrows(IllegalArgumentException.class, () -> new ReferenceResidue(-3, "G", 'G', false, null, null));
        assertThrows(IllegalArgumentException.class, () -> new ReferenceResidue(1, "G", 'G', false, 5, null));
        assertThrows(IllegalArgumentException.class, () -> new ReferenceResidue(1, "G", 'G', false, null, "A"));
        assertThrows(IllegalArgumentException.class, () -> new ReferenceResidue(1, "G", 'G', true, null, null));

        ChainReference ref = ChainReferenceReader.read(file(F_4PLX), "B");
        assertThrows(UnsupportedOperationException.class, () -> ref.residues().add(ref.residueAt(1)));
        assertThrows(UnsupportedOperationException.class, () -> ref.residues().remove(0));
        assertThrows(UnsupportedOperationException.class, () -> ref.residues().clear());
        assertEquals(76, ref.length());
        assertThrows(IndexOutOfBoundsException.class, () -> ref.residueAt(0));
        assertThrows(IndexOutOfBoundsException.class, () -> ref.residueAt(77));
        assertEquals(ref.residues().get(0), ref.residueAt(1));

        // the list given to the constructor is copied; positions must be index + 1
        List<ReferenceResidue> mutable = new ArrayList<>(List.of(new ReferenceResidue(1, "G", 'G', true, 1, null)));
        ChainReference copy = new ChainReference("A", 1, ReferenceSource.PDB, mutable);
        mutable.add(new ReferenceResidue(2, "C", 'C', true, 2, null));
        assertEquals(1, copy.length());
        assertEquals("G", copy.sequence());
        assertThrows(
            IllegalArgumentException.class,
            () -> new ChainReference("A", 1, ReferenceSource.PDB, List.of(new ReferenceResidue(2, "G", 'G', true, 1, null)))
        );
        assertThrows(
            IllegalArgumentException.class,
            () -> new ChainReference("A", 0, ReferenceSource.PDB, List.of())
        );
    }

    // ------------------------------------------------------------------ //
    //  10. Provider restored, 11. no network                              //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("10. Il provider dei componenti chimici di BioJava è ripristinato dopo la lettura, anche dopo un'eccezione")
    void chemCompProviderIsRestored(@TempDir Path tempDir) throws IOException {
        ChemCompProvider before = ChemCompGroupFactory.getChemCompProvider();

        ChainReferenceReader.read(file(F_4PLX), "B");
        assertSame(before, ChemCompGroupFactory.getChemCompProvider(), "after a successful read");
        ChainReferenceReader.read(file(F_PDB), "B");
        assertSame(before, ChemCompGroupFactory.getChemCompProvider(), "after a successful PDB read");

        // exceptions raised after the provider swap: unknown chain, bad model, missing file, unparseable file
        assertThrows(IllegalArgumentException.class, () -> ChainReferenceReader.read(file(F_4PLX), "Z"));
        assertSame(before, ChemCompGroupFactory.getChemCompProvider(), "after an unknown chain");
        assertThrows(IllegalArgumentException.class, () -> ChainReferenceReader.read(file(F_4PLX), "B", 9));
        assertSame(before, ChemCompGroupFactory.getChemCompProvider(), "after a bad model");
        assertThrows(IOException.class, () -> ChainReferenceReader.read(tempDir.resolve("missing.cif").toFile(), "A"));
        assertSame(before, ChemCompGroupFactory.getChemCompProvider(), "after a missing file");
        Path bad = tempDir.resolve("bad.cif");
        Files.writeString(bad, "not a cif");
        assertThrows(IOException.class, () -> ChainReferenceReader.read(bad.toFile(), "A"));
        assertSame(before, ChemCompGroupFactory.getChemCompProvider(), "after a parse error");
        // an unknown extension fails before any swap
        assertThrows(IllegalArgumentException.class, () -> ChainReferenceReader.read(new File("x.txt"), "A"));
        assertSame(before, ChemCompGroupFactory.getChemCompProvider(), "after an unknown extension");
    }

    @Test
    @DisplayName("11. Nessun accesso di rete durante la lettura di tutte le fixture (con il provider di default che invece scaricherebbe)")
    void noNetworkAccess() throws IOException {
        int before = NETWORK_ATTEMPTS.size();
        ChainReferenceReader.read(file(F_4PLX), "A");
        ChainReferenceReader.read(file(F_4PLX), "B");
        ChainReferenceReader.read(file(F_4PLX), "C");
        ChainReferenceReader.read(file(F_NO_SEQRES), "B");
        ChainReferenceReader.read(file(F_PDB), "B");
        ChainReferenceReader.read(file(F_2K95), "A");
        ChainReferenceReader.read(file(F_5LZA_A), "a");
        ChainReferenceReader.read(file(F_5LZA_V), "v");
        // The ProxySelector installed in @BeforeAll sees every URL a java.net client is asked to open (BioJava's
        // default provider would have requested https://files.rcsb.org/ligands/download/<ID>.cif, see task #34).
        assertEquals(before, NETWORK_ATTEMPTS.size());
        assertTrue(NETWORK_ATTEMPTS.isEmpty(), "Network access attempted: " + NETWORK_ATTEMPTS);
    }

    @Test
    @DisplayName("12. Codici d'inserzione nelle fixture: 0 in 4PLX, 2K95 e 5LZA catena a; 1 in 5LZA catena v")
    void insertionCodeCounts() throws IOException {
        // Counted with a script on the files (pdb_ins_code in _pdbx_poly_seq_scheme): 4PLX 0, 2K95 0, 5LZA a 0, 5LZA v 1
        Map<String, Long> counts = new TreeMap<>();
        counts.put("4PLX B", countInsertionCodes(ChainReferenceReader.read(file(F_4PLX), "B")));
        counts.put("4PLX A", countInsertionCodes(ChainReferenceReader.read(file(F_4PLX), "A")));
        counts.put("4PLX C", countInsertionCodes(ChainReferenceReader.read(file(F_4PLX), "C")));
        counts.put("2K95 A", countInsertionCodes(ChainReferenceReader.read(file(F_2K95), "A")));
        counts.put("5LZA a", countInsertionCodes(ChainReferenceReader.read(file(F_5LZA_A), "a")));
        counts.put("5LZA v", countInsertionCodes(ChainReferenceReader.read(file(F_5LZA_V), "v")));
        Map<String, Long> expected = new TreeMap<>(
            Map.of("4PLX A", 0L, "4PLX B", 0L, "4PLX C", 0L, "2K95 A", 0L, "5LZA a", 0L, "5LZA v", 1L)
        );
        assertEquals(expected, counts);
        for (String resource : List.of(F_4PLX, F_2K95, F_5LZA_A, F_5LZA_V)) {
            long inFile = new MiniCif(resource)
                .rows("_pdbx_poly_seq_scheme")
                .stream()
                .filter(r -> !r.get("pdb_ins_code").equals("."))
                .count();
            assertEquals(resource.endsWith("v_C1prime.cif") ? 1 : 0, inFile, resource);
        }
    }

    private static long countInsertionCodes(ChainReference ref) {
        return ref.residues().stream().filter(r -> r.insertionCode() != null).count();
    }

    // ------------------------------------------------------------------ //
    //  Minimal mmCIF text reader, independent of BioJava                  //
    // ------------------------------------------------------------------ //

    /** A token of the CIF text; {@code raw} is false when it was quoted or a ';' text field. */
    private record Tok(String text, boolean raw) {}

    /**
     * Reads the categories of a mmCIF file (loops and single-value categories) as rows of
     * {@code item -> value}. Only meant to check the fixtures: no BioJava involved.
     */
    private static final class MiniCif {

        private final Map<String, List<Map<String, String>>> categories = new HashMap<>();

        MiniCif(String resource) throws IOException {
            String content;
            try (InputStream is = open(resource)) {
                content = new String(is.readAllBytes(), StandardCharsets.UTF_8);
            }
            parse(tokenize(content.split("\r?\n", -1)));
        }

        List<Map<String, String>> rows(String category) {
            return categories.getOrDefault(category, List.of());
        }

        boolean has(String category) {
            return categories.containsKey(category);
        }

        private static List<Tok> tokenize(String[] lines) {
            List<Tok> tokens = new ArrayList<>();
            int i = 0;
            while (i < lines.length) {
                String line = lines[i];
                if (line.startsWith(";")) {
                    StringBuilder sb = new StringBuilder(line.substring(1));
                    i++;
                    while (i < lines.length && !lines[i].startsWith(";")) {
                        sb.append('\n').append(lines[i]);
                        i++;
                    }
                    i++;
                    tokens.add(new Tok(sb.toString(), false));
                    continue;
                }
                int pos = 0;
                int len = line.length();
                while (pos < len) {
                    char ch = line.charAt(pos);
                    if (ch == ' ' || ch == '\t') {
                        pos++;
                    } else if (ch == '#') {
                        break;
                    } else if (ch == '\'' || ch == '"') {
                        int end = pos + 1;
                        while (end < len && !(line.charAt(end) == ch && (end + 1 == len || line.charAt(end + 1) == ' ' || line.charAt(end + 1) == '\t'))) {
                            end++;
                        }
                        tokens.add(new Tok(line.substring(pos + 1, end), false));
                        pos = end + 1;
                    } else {
                        int end = pos;
                        while (end < len && line.charAt(end) != ' ' && line.charAt(end) != '\t') {
                            end++;
                        }
                        tokens.add(new Tok(line.substring(pos, end), true));
                        pos = end;
                    }
                }
                i++;
            }
            return tokens;
        }

        private static boolean isItem(Tok t) {
            return t.raw() && t.text().startsWith("_");
        }

        private static boolean isKeyword(Tok t) {
            return t.raw() && (t.text().equals("loop_") || t.text().startsWith("data_") || t.text().startsWith("_"));
        }

        private void parse(List<Tok> tokens) {
            int i = 0;
            int n = tokens.size();
            while (i < n) {
                Tok t = tokens.get(i);
                if (t.raw() && t.text().equals("loop_")) {
                    i++;
                    List<String> items = new ArrayList<>();
                    while (i < n && isItem(tokens.get(i))) {
                        items.add(tokens.get(i++).text());
                    }
                    String category = items.get(0).substring(0, items.get(0).indexOf('.'));
                    List<Map<String, String>> rows = categories.computeIfAbsent(category, k -> new ArrayList<>());
                    while (i < n && !isKeyword(tokens.get(i))) {
                        Map<String, String> row = new HashMap<>();
                        for (String item : items) {
                            row.put(item.substring(item.indexOf('.') + 1), tokens.get(i++).text());
                        }
                        rows.add(row);
                    }
                } else if (isItem(t)) {
                    String category = t.text().substring(0, t.text().indexOf('.'));
                    List<Map<String, String>> rows = categories.computeIfAbsent(category, k -> {
                        List<Map<String, String>> single = new ArrayList<>();
                        single.add(new HashMap<>());
                        return single;
                    });
                    rows.get(0).put(t.text().substring(t.text().indexOf('.') + 1), tokens.get(i + 1).text());
                    i += 2;
                } else {
                    i++;
                }
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  13. labelAsymId (task #37)                                         //
    // ------------------------------------------------------------------ //

    /** label_asym_id of the polymer atoms of an author chain, from _atom_site of the file text (no BioJava). */
    private static String labelAsymIdInFile(String resource, String authChain) throws IOException {
        for (Map<String, String> r : new MiniCif(resource).rows("_atom_site")) {
            if (r.get("auth_asym_id").equals(authChain) && !r.get("label_seq_id").equals(".")) {
                return r.get("label_asym_id");
            }
        }
        throw new IllegalStateException("no polymer atom for chain " + authChain + " in " + resource);
    }

    @Test
    @DisplayName("13. labelAsymId(): label_asym_id per i CIF (5LZA a -> A, v -> V), null per il PDB e per un riferimento costruito a mano")
    void labelAsymId() throws IOException {
        // The expected values are read from _atom_site of each fixture (polymer atoms of the author chain), and are
        // also those of the checks on _struct_asym done with a script on the downloaded files: 4PLX A,B,C are label
        // A,B,C; 2K95 A is label A; 5LZA author "a" is label "A" and author "v" is label "V".
        assertEquals("B", labelAsymIdInFile(F_4PLX, "B"));
        assertEquals("B", ChainReferenceReader.read(file(F_4PLX), "B").labelAsymId());
        assertEquals("A", labelAsymIdInFile(F_4PLX, "A"));
        assertEquals("A", ChainReferenceReader.read(file(F_4PLX), "A").labelAsymId());
        assertEquals("C", labelAsymIdInFile(F_4PLX, "C"));
        assertEquals("C", ChainReferenceReader.read(file(F_4PLX), "C").labelAsymId());
        assertEquals("A", labelAsymIdInFile(F_2K95, "A"));
        assertEquals("A", ChainReferenceReader.read(file(F_2K95), "A").labelAsymId());
        assertEquals("A", labelAsymIdInFile(F_5LZA_A, "a"));
        assertEquals("A", ChainReferenceReader.read(file(F_5LZA_A), "a").labelAsymId());
        assertEquals("V", labelAsymIdInFile(F_5LZA_V, "v"));
        assertEquals("V", ChainReferenceReader.read(file(F_5LZA_V), "v").labelAsymId());
        // the author name and the label id differ in 5LZA
        assertNotEquals("a", ChainReferenceReader.read(file(F_5LZA_A), "a").labelAsymId());

        // mmCIF without SEQRES: the label id is there too
        assertEquals("B", labelAsymIdInFile(F_NO_SEQRES, "B"));
        ChainReference noSeqres = ChainReferenceReader.read(file(F_NO_SEQRES), "B");
        assertEquals(ReferenceSource.MMCIF_WITHOUT_SEQRES, noSeqres.source());
        assertEquals("B", noSeqres.labelAsymId());

        // PDB: no label id (the file has no such column)
        assertNull(ChainReferenceReader.read(file(F_PDB), "B").labelAsymId());

        // built by hand: the four-argument constructor has no label id, the five-argument one keeps it
        List<ReferenceResidue> one = List.of(new ReferenceResidue(1, "G", 'G', true, 1, null));
        assertNull(new ChainReference("A", 1, ReferenceSource.PDB, one).labelAsymId());
        assertEquals("X", new ChainReference("A", 1, ReferenceSource.MMCIF_WITH_SEQRES, one, "X").labelAsymId());
    }
}
