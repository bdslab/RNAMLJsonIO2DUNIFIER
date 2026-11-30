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

import java.io.IOException;
import java.io.InputStream;
import java.net.Proxy;
import java.net.ProxySelector;
import java.net.SocketAddress;
import java.net.URI;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.TreeMap;
import java.util.TreeSet;
import java.util.concurrent.CopyOnWriteArrayList;
import org.biojava.nbio.structure.Chain;
import org.biojava.nbio.structure.Group;
import org.biojava.nbio.structure.GroupType;
import org.biojava.nbio.structure.Structure;
import org.biojava.nbio.structure.chem.ChemComp;
import org.biojava.nbio.structure.chem.ChemCompGroupFactory;
import org.biojava.nbio.structure.chem.ChemCompProvider;
import org.biojava.nbio.structure.chem.DownloadChemCompProvider;
import org.biojava.nbio.structure.chem.ReducedChemCompProvider;
import org.biojava.nbio.structure.io.FileParsingParameters;
import org.biojava.nbio.structure.io.cif.CifStructureConverter;
import org.junit.jupiter.api.AfterAll;
import org.junit.jupiter.api.BeforeAll;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Documents how BioJava 6.0.0 really reads the mmCIF fixtures in {@code src/test/resources/mmcif}
 * (task #34). No production class is involved: these tests only fix the facts the future
 * {@code ChainReferenceReader} (task #35) will rely on.
 *
 * <p>Every expected value comes from the text of the fixture, checked independently of BioJava:
 * either hard-coded after a check with a script on the downloaded file (the comment says which),
 * or recomputed here by {@link MiniCif}, a minimal reader of the {@code .cif} text that does not
 * use BioJava.
 *
 * <p>Offline: BioJava's default {@link ChemCompProvider} downloads every chemical component from
 * RCSB while reading a structure, so the tests switch to {@link ReducedChemCompProvider} (restored
 * afterwards) and install a {@link ProxySelector} that records every network access attempt.
 */
@DisplayName("BioJava 6.0.0 – lettura offline delle fixture mmCIF")
class BioJavaMmcifReadingTest {

    private static final String F_4PLX = "mmcif/4PLX.cif";
    private static final String F_2K95 = "mmcif/2K95_model1.cif";
    private static final String F_5LZA = "mmcif/5LZA_chain_a_C1prime.cif";
    private static final String F_NO_SEQRES = "mmcif/4PLX_no_seqres.cif";

    private static final Map<String, Structure> STRUCTURES = new HashMap<>();
    private static final Map<String, MiniCif> TEXTS = new HashMap<>();
    private static final List<String> NETWORK_ATTEMPTS = new CopyOnWriteArrayList<>();

    private static ChemCompProvider originalProvider;
    private static ProxySelector originalSelector;

    @BeforeAll
    static void readFixturesOffline() throws IOException {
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
        originalProvider = ChemCompGroupFactory.getChemCompProvider();
        ChemCompGroupFactory.setChemCompProvider(new ReducedChemCompProvider());

        for (String resource : List.of(F_4PLX, F_2K95, F_5LZA, F_NO_SEQRES)) {
            try (InputStream is = open(resource)) {
                STRUCTURES.put(resource, CifStructureConverter.fromInputStream(is, new FileParsingParameters()));
            }
            TEXTS.put(resource, new MiniCif(resource));
        }
    }

    @AfterAll
    static void restoreGlobalState() {
        ChemCompGroupFactory.setChemCompProvider(originalProvider);
        ProxySelector.setDefault(originalSelector);
    }

    private static InputStream open(String resource) {
        InputStream is = BioJavaMmcifReadingTest.class.getClassLoader().getResourceAsStream(resource);
        assertNotNull(is, "Resource not found: " + resource);
        return is;
    }

    private static Structure structure(String resource) {
        return STRUCTURES.get(resource);
    }

    private static MiniCif text(String resource) {
        return TEXTS.get(resource);
    }

    // ------------------------------------------------------------------ //
    //  Helpers that read the fixture text (no BioJava)                    //
    // ------------------------------------------------------------------ //

    /** entity_id of a label_asym_id, from _struct_asym. */
    private static String entityOf(MiniCif cif, String labelAsymId) {
        return cif
            .rows("_struct_asym")
            .stream()
            .filter(r -> r.get("id").equals(labelAsymId))
            .map(r -> r.get("entity_id"))
            .findFirst()
            .orElseThrow();
    }

    /** mon_id list of an entity ordered by num, from _entity_poly_seq; num must be exactly 1..N. */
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

    /** SEQRES positions (1-based) that have at least one row in _atom_site, for a label_asym_id. */
    private static TreeSet<Integer> modelledPositions(MiniCif cif, String labelAsymId) {
        TreeSet<Integer> modelled = new TreeSet<>();
        for (Map<String, String> r : cif.rows("_atom_site")) {
            if (r.get("label_asym_id").equals(labelAsymId) && !r.get("label_seq_id").equals(".")) {
                modelled.add(Integer.parseInt(r.get("label_seq_id")));
            }
        }
        return modelled;
    }

    /** "auth_seq_num[ins_code]" -> seq_id, for the residues observed in _pdbx_poly_seq_scheme. */
    private static Map<String, Integer> authToSeqFromFile(MiniCif cif, String labelAsymId) {
        Map<String, Integer> map = new LinkedHashMap<>();
        for (Map<String, String> r : cif.rows("_pdbx_poly_seq_scheme")) {
            if (r.get("asym_id").equals(labelAsymId) && !r.get("auth_seq_num").equals("?")) {
                String ins = r.get("pdb_ins_code").equals(".") ? "" : r.get("pdb_ins_code");
                map.put(r.get("auth_seq_num") + ins, Integer.parseInt(r.get("seq_id")));
            }
        }
        return map;
    }

    /** Same map, as BioJava gives it: the modelled SEQRES groups, keyed by residue number and insertion code. */
    private static Map<String, Integer> authToSeqFromBioJava(Chain chain) {
        Map<String, Integer> map = new LinkedHashMap<>();
        List<Group> seqres = chain.getSeqResGroups();
        for (int i = 0; i < seqres.size(); i++) {
            Group g = seqres.get(i);
            if (g.has3D()) {
                Character ins = g.getResidueNumber().getInsCode();
                map.put(g.getResidueNumber().getSeqNum() + (ins == null ? "" : String.valueOf(ins)), i + 1);
            }
        }
        return map;
    }

    private static List<String> names(Chain chain) {
        return chain.getSeqResGroups().stream().map(g -> g.getPDBName().trim()).toList();
    }

    // ------------------------------------------------------------------ //
    //  1. Offline reading                                                 //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("1. Lettura offline: il provider di default scaricherebbe, quello ridotto no, e nessun accesso di rete avviene")
    void readsOffline() {
        // BioJava's default provider downloads https://files.rcsb.org/ligands/download/<ID>.cif for every
        // chemical component. Verified by reading 4PLX once with the default provider: it fetched A, A23, C, G,
        // GTP, HOH and U from RCSB and cached them under the system temp directory.
        assertInstanceOf(DownloadChemCompProvider.class, originalProvider);
        assertInstanceOf(ReducedChemCompProvider.class, ChemCompGroupFactory.getChemCompProvider());

        for (String resource : List.of(F_4PLX, F_2K95, F_5LZA, F_NO_SEQRES)) {
            assertNotNull(structure(resource), resource);
        }
        // The ProxySelector installed in @BeforeAll sees every URL a java.net client is asked to open.
        assertTrue(NETWORK_ATTEMPTS.isEmpty(), "Network access attempted: " + NETWORK_ATTEMPTS);
    }

    // ------------------------------------------------------------------ //
    //  2. Chains and entities                                             //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("2a. 4PLX: Chain.getId() è label_asym_id, Chain.getName() è auth_asym_id (le acque D,E,F hanno nome A,B,C)")
    void chains4plx() {
        Structure s = structure(F_4PLX);
        MiniCif cif = text(F_4PLX);

        // Checked on the file: _struct_asym has A,B,C (entity 1, polymer) and D,E,F (entity 2, water);
        // _atom_site has (label_asym_id, auth_asym_id) = (A,A) (B,B) (C,C) (D,A) (E,B) (F,C).
        assertEquals(
            List.of("A:1", "B:1", "C:1", "D:2", "E:2", "F:2"),
            cif.rows("_struct_asym").stream().map(r -> r.get("id") + ":" + r.get("entity_id")).toList()
        );
        Map<String, String> labelToAuth = new TreeMap<>();
        for (Map<String, String> r : cif.rows("_atom_site")) {
            labelToAuth.put(r.get("label_asym_id"), r.get("auth_asym_id"));
        }
        assertEquals(Map.of("A", "A", "B", "B", "C", "C", "D", "A", "E", "B", "F", "C"), labelToAuth);

        // BioJava: the id is the label one, the name is the author one.
        Map<String, String> bioJava = new TreeMap<>();
        for (Chain c : s.getChains(0)) {
            bioJava.put(c.getId(), c.getName());
        }
        assertEquals(labelToAuth, bioJava);

        assertEquals(3, s.getPolyChains().size());
        assertEquals(List.of("A", "B", "C"), s.getPolyChains().stream().map(Chain::getId).toList());
        // The water chains are not in getPolyChains() and not in getNonPolyChains() either: only getChains(0)
        assertEquals(0, s.getNonPolyChains().size());
        assertEquals(6, s.getChains(0).size());

        // Lookup by id (label) and by name (author): the same chain A, but D is found only by id
        assertEquals("D", s.getChain("D").getId());
        assertEquals("A", s.getChain("D").getName());
        assertEquals("A", s.getPolyChainByPDB("A").getId());
        assertTrue(s.hasChain("D"));
        assertFalse(s.hasPdbChain("D"));

        // Entities: polymer (entity 1: A,B,C) and water (entity 2): the same two rows as _entity
        assertEquals(2, s.getEntityInfos().size());
        assertEquals(2, cif.rows("_entity").size());
        assertEquals(List.of("A", "B", "C"), s.getPolyChainByPDB("A").getEntityInfo().getChainIds());
    }

    @Test
    @DisplayName("2b. 2K95 (modello 1) e 5LZA (catena a): un'entità, e in 5LZA l'id 'A' non è il nome 'A'")
    void chains2k95And5lza() {
        // 2K95: one entity, one chain A (label = auth). The fixture keeps model 1 only (the original has 20).
        Structure s2k95 = structure(F_2K95);
        assertEquals(1, s2k95.nrModels());
        assertEquals(1, s2k95.getEntityInfos().size());
        assertEquals(1, s2k95.getChains(0).size());
        assertEquals("A", s2k95.getChains(0).get(0).getId());
        assertEquals("A", s2k95.getChains(0).get(0).getName());

        // 5LZA: checked on the original download with a script: the 16S rRNA (entity 1) is label_asym_id "A"
        // with auth_asym_id "a"; the 23S rRNA (entity 24) is label "X" with auth "A". The fixture keeps the
        // 16S chain only, so id "A" is the chain whose author name is "a".
        Structure s5lza = structure(F_5LZA);
        assertEquals(1, s5lza.getEntityInfos().size());
        assertEquals(1, s5lza.getChains(0).size());
        Chain a = s5lza.getPolyChainByPDB("a");
        assertEquals("A", a.getId());
        assertEquals("a", a.getName());
        assertSame(a, s5lza.getChain("A"));
        // In the full 5LZA file the author name "A" would be a different chain (the 23S one): here it does not exist
        assertNull(s5lza.getPolyChainByPDB("A"));
        // _struct_asym and _atom_site of the fixture agree
        assertEquals(List.of("A"), text(F_5LZA).rows("_struct_asym").stream().map(r -> r.get("id")).toList());
        assertTrue(text(F_5LZA).rows("_atom_site").stream().allMatch(r -> r.get("auth_asym_id").equals("a")));
    }

    // ------------------------------------------------------------------ //
    //  3. Full sequence (getSeqResGroups)                                 //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("3a. 4PLX catene A, B, C: getSeqResGroups() ha 76 residui, uguali a _entity_poly_seq (posizione = num = indice + 1)")
    void seqResGroups4plx() {
        Structure s = structure(F_4PLX);
        MiniCif cif = text(F_4PLX);
        // Checked with a script on the downloaded file: entity 1 has 76 rows in _entity_poly_seq, num 1..76,
        // mon_id U:26 A:23 G:14 C:11 GTP:1 A23:1; chains A, B, C all belong to entity 1.
        List<String> expected = entityPolySeq(cif, "1");
        assertEquals(76, expected.size());
        assertEquals("GTP", expected.get(0));
        assertEquals("A23", expected.get(75));

        for (String name : List.of("A", "B", "C")) {
            Chain c = s.getPolyChainByPDB(name);
            assertEquals("1", entityOf(cif, c.getId()));
            assertEquals(76, c.getSeqResLength());
            assertEquals(76, c.getSeqResGroups().size());
            assertEquals(expected, names(c), "chain " + name);
        }
    }

    @Test
    @DisplayName("3b. 2K95 catena A (48) e 5LZA catena a (1539): getSeqResGroups() uguale a _entity_poly_seq")
    void seqResGroups2k95And5lza() {
        // 2K95: 48 rows, num 1..48, C:13 U:13 A:13 G:9 (script on the downloaded file)
        Chain a2k95 = structure(F_2K95).getPolyChainByPDB("A");
        List<String> expected2k95 = entityPolySeq(text(F_2K95), "1");
        assertEquals(48, expected2k95.size());
        assertEquals(48, a2k95.getSeqResGroups().size());
        assertEquals(expected2k95, names(a2k95));

        // 5LZA entity 1 (16S rRNA): 1539 rows, num 1..1539; G:483 A:385 C:349 U:311 2MG:3 5MC:2 MA6:2 PSU:1
        // G7M:1 4OC:1 UR3:1 (script on the downloaded file)
        Chain a5lza = structure(F_5LZA).getPolyChainByPDB("a");
        List<String> expected5lza = entityPolySeq(text(F_5LZA), "1");
        assertEquals(1539, expected5lza.size());
        Map<String, Long> composition = new TreeMap<>();
        expected5lza.forEach(m -> composition.merge(m, 1L, Long::sum));
        assertEquals(
            Map.ofEntries(
                Map.entry("G", 483L),
                Map.entry("A", 385L),
                Map.entry("C", 349L),
                Map.entry("U", 311L),
                Map.entry("2MG", 3L),
                Map.entry("5MC", 2L),
                Map.entry("MA6", 2L),
                Map.entry("PSU", 1L),
                Map.entry("G7M", 1L),
                Map.entry("4OC", 1L),
                Map.entry("UR3", 1L)
            ),
            composition
        );
        assertEquals(1539, a5lza.getSeqResGroups().size());
        assertEquals(expected5lza, names(a5lza));
    }

    // ------------------------------------------------------------------ //
    //  4. "Modelled" flag                                                 //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("4. 4PLX: Group.has3D() è falso solo per i residui senza righe in _atom_site (catena B: 56, 57, 58)")
    void modelledFlag4plx() {
        Structure s = structure(F_4PLX);
        MiniCif cif = text(F_4PLX);

        // Checked with a script on the downloaded file (no _atom_site row for the label_seq_id, and
        // auth_seq_num "?" in _pdbx_poly_seq_scheme): chain A none, chain B 56 57 58, chain C 55 56 57 58 59.
        Map<String, List<Integer>> unmodelled = Map.of("A", List.of(), "B", List.of(56, 57, 58), "C", List.of(55, 56, 57, 58, 59));

        for (String name : List.of("A", "B", "C")) {
            Chain c = s.getPolyChainByPDB(name);

            // independent of BioJava: SEQRES positions with no atom, from _atom_site and from the scheme
            TreeSet<Integer> modelled = modelledPositions(cif, c.getId());
            List<Integer> fromAtomSite = new ArrayList<>();
            List<Integer> fromScheme = new ArrayList<>();
            for (int pos = 1; pos <= 76; pos++) {
                if (!modelled.contains(pos)) fromAtomSite.add(pos);
            }
            for (Map<String, String> r : cif.rows("_pdbx_poly_seq_scheme")) {
                if (r.get("asym_id").equals(c.getId()) && r.get("auth_seq_num").equals("?")) {
                    fromScheme.add(Integer.parseInt(r.get("seq_id")));
                }
            }
            assertEquals(unmodelled.get(name), fromAtomSite, "_atom_site, chain " + name);
            assertEquals(unmodelled.get(name), fromScheme, "_pdbx_poly_seq_scheme, chain " + name);

            // BioJava: Group.has3D() on the SEQRES groups; the unmodelled ones also have no residue number
            List<Integer> noAtoms = new ArrayList<>();
            List<Group> seqres = c.getSeqResGroups();
            for (int i = 0; i < seqres.size(); i++) {
                Group g = seqres.get(i);
                if (!g.has3D()) {
                    noAtoms.add(i + 1);
                    assertNull(g.getResidueNumber(), "unmodelled group " + (i + 1) + " has no residue number");
                }
                // getAlignedResIndex() is NOT a "modelled" flag: it returns the SEQRES position of every group
                assertEquals(i + 1, c.getEntityInfo().getAlignedResIndex(g, c), "aligned index of position " + (i + 1));
            }
            assertEquals(unmodelled.get(name), noAtoms, "has3D, chain " + name);
        }
    }

    // ------------------------------------------------------------------ //
    //  5. Author number (+ insertion code) -> SEQRES position             //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("5a. 4PLX e 2K95: numero d'autore (+ codice di inserzione) -> posizione SEQRES, uguale a _pdbx_poly_seq_scheme")
    void authorNumberToSeqres4plxAnd2k95() {
        // 4PLX: auth_seq_num == seq_id for every residue (offset 0); 2K95: auth_seq_num - seq_id is 92 for the
        // first segment and 136 for the second (numbers 93... then a jump to 184 at SEQRES 48): script on the
        // downloaded files.
        for (String name : List.of("A", "B", "C")) {
            Chain c = structure(F_4PLX).getPolyChainByPDB(name);
            Map<String, Integer> fromFile = authToSeqFromFile(text(F_4PLX), c.getId());
            assertEquals(fromFile, authToSeqFromBioJava(c), "4PLX chain " + name);
            assertTrue(fromFile.entrySet().stream().allMatch(e -> Integer.parseInt(e.getKey()) == e.getValue()));
        }
        assertEquals(76 - 3, authToSeqFromFile(text(F_4PLX), "B").size());
        assertEquals(76 - 5, authToSeqFromFile(text(F_4PLX), "C").size());

        Chain a2k95 = structure(F_2K95).getPolyChainByPDB("A");
        Map<String, Integer> fromFile = authToSeqFromFile(text(F_2K95), "A");
        assertEquals(fromFile, authToSeqFromBioJava(a2k95));
        assertEquals(48, fromFile.size());
        assertEquals(1, fromFile.get("93"));
        assertEquals(48, fromFile.get("184"));
        TreeSet<Integer> offsets = new TreeSet<>();
        fromFile.forEach((auth, seq) -> offsets.add(Integer.parseInt(auth) - seq));
        assertEquals(new TreeSet<>(List.of(92, 136)), offsets);

        // BioJava exposes the author number as ResidueNumber.getSeqNum(): the first SEQRES group of 2K95 is 93
        assertEquals(93, a2k95.getSeqResGroups().get(0).getResidueNumber().getSeqNum());
        assertEquals(184, a2k95.getSeqResGroups().get(47).getResidueNumber().getSeqNum());
    }

    @Test
    @DisplayName("5b. 5LZA catena a: numero d'autore = posizione SEQRES + 1 e nessun codice di inserzione nelle fixture")
    void authorNumberToSeqres5lzaAndInsertionCodes() {
        Chain a = structure(F_5LZA).getPolyChainByPDB("a");
        Map<String, Integer> fromFile = authToSeqFromFile(text(F_5LZA), "A");
        assertEquals(fromFile, authToSeqFromBioJava(a));
        assertEquals(1539, fromFile.size());
        // script on the downloaded file: auth_seq_num - seq_id is 1 everywhere (the 16S numbering starts at 2)
        assertTrue(fromFile.entrySet().stream().allMatch(e -> Integer.parseInt(e.getKey()) - e.getValue() == 1));
        assertEquals(2, a.getSeqResGroups().get(0).getResidueNumber().getSeqNum());

        // Insertion codes: none in the committed fixtures, in the file text (pdb_ins_code "." and
        // pdbx_PDB_ins_code "?" everywhere) and as seen by BioJava (ResidueNumber.getInsCode() is null).
        for (String resource : List.of(F_4PLX, F_2K95, F_5LZA, F_NO_SEQRES)) {
            assertTrue(
                text(resource).rows("_pdbx_poly_seq_scheme").stream().allMatch(r -> r.get("pdb_ins_code").equals(".")),
                resource
            );
            assertTrue(text(resource).rows("_atom_site").stream().allMatch(r -> r.get("pdbx_PDB_ins_code").equals("?")), resource);
            for (Chain c : structure(resource).getPolyChains()) {
                for (Group g : c.getAtomGroups()) {
                    assertNull(g.getResidueNumber().getInsCode(), resource + " " + g.getResidueNumber());
                }
            }
        }
        // Not testable with the fixtures: the original 5LZA download has exactly one insertion code, in the
        // tRNA chain v (label asym V): seq_id 18 = auth 17 with pdb_ins_code A. Checked with a script on the
        // original file, and with BioJava read on it once: ResidueNumber.getSeqNum()=17, getInsCode()='A' at
        // SEQRES position 18. 4PLX and 2K95 have none.
    }

    // ------------------------------------------------------------------ //
    //  6. Modified residues                                               //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("6a. 4PLX: GTP (posizione 1) e A23 (posizione 76) sono HETATM; offline BioJava non indica il residuo padre")
    void modifiedResidues4plx() {
        MiniCif cif = text(F_4PLX);
        // Checked on the file: _entity_poly_seq has GTP at num 1 and A23 at num 76; _chem_comp lists both
        // (A23 as "RNA linking", GTP as "non-polymer") without any parent column, and the file has no
        // _pdbx_struct_mod_residue section at all.
        assertFalse(cif.has("_pdbx_struct_mod_residue"));
        assertTrue(cif.rows("_chem_comp").stream().noneMatch(r -> r.containsKey("mon_nstd_parent_comp_id")));

        for (String name : List.of("A", "B", "C")) {
            List<Group> seqres = structure(F_4PLX).getPolyChainByPDB(name).getSeqResGroups();
            for (int position : List.of(1, 76)) {
                Group g = seqres.get(position - 1);
                assertEquals(position == 1 ? "GTP" : "A23", g.getPDBName().trim());
                assertEquals(GroupType.HETATM, g.getType());
                ChemComp cc = g.getChemComp();
                assertNull(cc.getMonNstdParentCompId(), "no parent without the network");
                assertFalse(cc.isStandard());
            }
            // the standard residues are nucleotides, with the one-letter code
            assertEquals(GroupType.NUCLEOTIDE, seqres.get(1).getType());
            assertEquals("G", seqres.get(1).getChemComp().getOneLetterCode());
        }
    }

    @Test
    @DisplayName("6b. 5LZA: 11 residui modificati sono HETATM senza padre in BioJava; il padre è in _pdbx_struct_mod_residue")
    void modifiedResidues5lza() {
        MiniCif cif = text(F_5LZA);
        Chain a = structure(F_5LZA).getPolyChainByPDB("a");

        // Checked with a script on the downloaded file (_pdbx_struct_mod_residue, label_asym_id A):
        // SEQRES position -> (name, parent)
        Map<Integer, String> expectedNames = Map.ofEntries(
            Map.entry(515, "PSU"),
            Map.entry(526, "G7M"),
            Map.entry(965, "2MG"),
            Map.entry(966, "5MC"),
            Map.entry(1206, "2MG"),
            Map.entry(1401, "4OC"),
            Map.entry(1406, "5MC"),
            Map.entry(1497, "UR3"),
            Map.entry(1515, "2MG"),
            Map.entry(1517, "MA6"),
            Map.entry(1518, "MA6")
        );
        Map<Integer, String> expectedParents = Map.ofEntries(
            Map.entry(515, "U"),
            Map.entry(526, "G"),
            Map.entry(965, "G"),
            Map.entry(966, "C"),
            Map.entry(1206, "G"),
            Map.entry(1401, "C"),
            Map.entry(1406, "C"),
            Map.entry(1497, "U"),
            Map.entry(1515, "G"),
            Map.entry(1517, "A"),
            Map.entry(1518, "A")
        );

        // the file: the section lists exactly these residues, with name and parent
        Map<Integer, String> namesInFile = new TreeMap<>();
        Map<Integer, String> parentsInFile = new TreeMap<>();
        for (Map<String, String> r : cif.rows("_pdbx_struct_mod_residue")) {
            int seq = Integer.parseInt(r.get("label_seq_id"));
            namesInFile.put(seq, r.get("label_comp_id"));
            parentsInFile.put(seq, r.get("parent_comp_id"));
        }
        assertEquals(new TreeMap<>(expectedNames), namesInFile);
        assertEquals(new TreeMap<>(expectedParents), parentsInFile);

        // BioJava: right names at the right positions, HETATM, and no parent
        List<Group> seqres = a.getSeqResGroups();
        Map<Integer, String> bioJavaNames = new TreeMap<>();
        for (int i = 0; i < seqres.size(); i++) {
            Group g = seqres.get(i);
            if (g.getType() == GroupType.HETATM) {
                bioJavaNames.put(i + 1, g.getPDBName().trim());
                assertNull(g.getChemComp().getMonNstdParentCompId(), "parent of position " + (i + 1));
                assertFalse(g.getChemComp().isStandard());
            }
        }
        assertEquals(new TreeMap<>(expectedNames), bioJavaNames);
        // and the standard residues are nucleotides
        assertEquals(1539 - 11, seqres.stream().filter(g -> g.getType() == GroupType.NUCLEOTIDE).count());
    }

    // ------------------------------------------------------------------ //
    //  7. CIF without _entity_poly_seq                                    //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("7. CIF senza _entity_poly_seq: nessuna eccezione, getSeqResGroups() vuoto, getAlignedResIndex() ripiega sul numero dato")
    void withoutSeqres() {
        MiniCif cif = text(F_NO_SEQRES);
        // The derived fixture lacks that section only: the scheme still gives the full sequence (fallback for #35)
        assertFalse(cif.has("_entity_poly_seq"));
        assertEquals(228, cif.rows("_pdbx_poly_seq_scheme").size());
        List<String> schemeB = new ArrayList<>();
        cif.rows("_pdbx_poly_seq_scheme").stream().filter(r -> r.get("asym_id").equals("B")).forEach(r -> schemeB.add(r.get("mon_id")));
        assertEquals(entityPolySeq(text(F_4PLX), "1"), schemeB);

        // BioJava reads it without any exception ("STRUCTURES" was filled in @BeforeAll), the atoms are there
        // (76, 73 and 71 groups: the SEQRES-less chains keep their modelled residues), and the SEQRES is empty.
        Structure s = structure(F_NO_SEQRES);
        Map<String, Integer> atomGroups = Map.of("A", 76, "B", 73, "C", 71);
        for (String name : List.of("A", "B", "C")) {
            Chain c = s.getPolyChainByPDB(name);
            assertEquals(Collections.emptyList(), c.getSeqResGroups());
            assertEquals(0, c.getSeqResLength());
            assertEquals("", c.getSeqResSequence());
            assertEquals(atomGroups.get(name), c.getAtomGroups().size());
            // reliable detection of the situation: a polymer chain with atoms and no SEQRES groups
            assertEquals(org.biojava.nbio.structure.EntityType.POLYMER, c.getEntityInfo().getType());
            assertTrue(c.getSeqResGroups().isEmpty() && !c.getAtomGroups().isEmpty());
        }

        // getAlignedResIndex() does not fail and does not return -1: with no SEQRES it falls back to the residue
        // number as given in the file (BioJava logs a WARN saying so). In 4PLX the author number equals the
        // SEQRES position, so the value looks right here; with a numbering like 2K95's (93...) it would be wrong.
        Chain b = s.getPolyChainByPDB("B");
        List<Group> atoms = b.getAtomGroups();
        assertEquals(1, b.getEntityInfo().getAlignedResIndex(atoms.get(0), b));
        assertEquals(76, b.getEntityInfo().getAlignedResIndex(atoms.get(atoms.size() - 1), b));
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
}
