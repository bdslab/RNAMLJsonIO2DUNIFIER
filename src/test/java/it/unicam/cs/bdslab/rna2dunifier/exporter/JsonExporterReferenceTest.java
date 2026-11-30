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

package it.unicam.cs.bdslab.rna2dunifier.exporter;

import static org.junit.jupiter.api.Assertions.*;

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import it.unicam.cs.bdslab.rna2dunifier.enrichment.RnaModelEnricher;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader;
import it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer;
import java.io.File;
import java.io.IOException;
import java.io.InputStream;
import java.net.URISyntaxException;
import java.net.URL;
import java.nio.charset.StandardCharsets;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Set;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Tests of the JSON export with a reference (schema 0.4.0): the residue table has one row for every position of
 * the reference, the residues without coordinates have {@code authSeqId = null}, and {@code labelSeqId} and
 * {@code structure.labelAsymId} are written.
 *
 * <p>The expected values are read from the text of the fixtures, not from the library: the sequence, the author
 * numbers and the unmodelled positions of 4PLX chain B from {@code _pdbx_poly_seq_scheme} of {@code 4PLX.cif}
 * (rows {@code B 1 <seq_id> <mon_id> <ndb> <pdb> <auth_seq_num> ...}, with {@code ?} as author number where the
 * residue has no coordinates), and the {@code label_asym_id} from the {@code ATOM} rows of the author chain.
 */
@DisplayName("JsonExporter 0.4.0 – con riferimento mmCIF/PDB")
class JsonExporterReferenceTest {

    private static final String REF_4PLX = "mmcif/4PLX.cif";
    private static final String REF_PDB = "mmcif/4PLX_chain_B.pdb";
    private static final String BPNET_4PLX_B = "rna-output/bpnet/4PLX_B.4PLX_B.out";
    private static final String DATE = "2026-01-01T00:00:00Z";

    private final ObjectMapper mapper = new ObjectMapper();
    private final JsonExporter exporter = new JsonExporter();

    // ------------------------------------------------------------------ //
    //  Helpers                                                            //
    // ------------------------------------------------------------------ //

    private static File file(String path) {
        URL url = JsonExporterReferenceTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static String text(String path) throws IOException {
        try (InputStream is = JsonExporterReferenceTest.class.getClassLoader().getResourceAsStream(path)) {
            assertNotNull(is, "Resource not found: " + path);
            return new String(is.readAllBytes(), StandardCharsets.UTF_8);
        }
    }

    private static ExtendedRNASecondaryStructure parse(ToolType tool, String path) throws Exception {
        try (InputStream is = JsonExporterReferenceTest.class.getClassLoader().getResourceAsStream(path)) {
            assertNotNull(is, "Resource not found: " + path);
            return ParserFactory.getParser(tool).parse(is);
        }
    }

    /** The JSON of a tool output aligned to the reference. */
    private JsonNode exportWithReference(ToolType tool, String toolPath, ChainReference reference) throws Exception {
        ExtendedRNASecondaryStructure aligned = ReferenceReindexer.reindex(parse(tool, toolPath), tool, reference);
        return mapper.readTree(exporter.export(RnaModelEnricher.enrich(aligned, tool, reference, DATE)));
    }

    /** Rows {seq_id, mon_id, auth_seq_num} of _pdbx_poly_seq_scheme for chain B (entity 1) of 4PLX.cif. */
    private static List<String[]> schemeRowsOfChainB() throws IOException {
        List<String[]> rows = new ArrayList<>();
        Pattern p = Pattern.compile("^B\\s+1\\s+(\\d+)\\s+(\\S+)\\s+\\d+\\s+\\d+\\s+(\\S+)\\s+", Pattern.MULTILINE);
        Matcher m = p.matcher(text(REF_4PLX));
        while (m.find()) {
            rows.add(new String[] { m.group(1), m.group(2), m.group(3) });
        }
        return rows;
    }

    /** label_asym_id of the first ATOM row of an author chain: label_asym_id is column 7, auth_asym_id column 19. */
    private static String labelAsymIdOfAuthChain(String cifText, String authChain) {
        for (String line : cifText.split("\\r?\\n")) {
            if (line.startsWith("ATOM")) {
                String[] cols = line.trim().split("\\s+");
                if (cols.length > 18 && cols[18].equals(authChain)) {
                    return cols[6];
                }
            }
        }
        throw new IllegalStateException("no ATOM row for chain " + authChain);
    }

    // ------------------------------------------------------------------ //
    //  1. Full table, unmodelled residues                                 //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("1. 4PLX catena B con riferimento: 76 righe, posizioni 1..76, 56-58 con authSeqId null e labelSeqId = position")
    void fullTableWithUnmodelledResidues() throws Exception {
        ChainReference reference = ChainReferenceReader.read(file(REF_4PLX), "B");
        JsonNode root = exportWithReference(ToolType.BPNET, BPNET_4PLX_B, reference);

        assertEquals("0.4.0", root.get("schemaVersion").asText());
        JsonNode residues = root.get("residues");
        assertEquals(76, residues.size());

        // The residues come from _pdbx_poly_seq_scheme of the file (chain B): seq_id, mon_id, auth_seq_num
        List<String[]> scheme = schemeRowsOfChainB();
        assertEquals(76, scheme.size());
        List<Integer> nullAuth = new ArrayList<>();
        for (int i = 0; i < 76; i++) {
            JsonNode r = residues.get(i);
            String[] row = scheme.get(i);
            assertEquals(i + 1, r.get("position").asInt(), "no gaps: position " + (i + 1));
            assertEquals(Integer.parseInt(row[0]), r.get("position").asInt());
            assertEquals(r.get("position").asInt(), r.get("labelSeqId").asInt(), "labelSeqId = position");
            assertEquals(row[1], r.get("residueName").asText(), "residue name from the reference at " + (i + 1));
            if (row[2].equals("?")) {
                assertTrue(r.get("authSeqId").isNull(), "unmodelled at " + (i + 1));
                nullAuth.add(i + 1);
            } else {
                assertEquals(Integer.parseInt(row[2]), r.get("authSeqId").asInt(), "author number at " + (i + 1));
            }
            assertTrue(r.get("insertionCode").isNull());
            for (String key : new String[] { "position", "authSeqId", "insertionCode", "residueName", "labelSeqId" }) {
                assertTrue(r.has(key), "key always present: " + key);
            }
        }
        // checked with a script on the downloaded file: chain B has no coordinates for 56, 57, 58
        assertEquals(List.of(56, 57, 58), nullAuth);
        assertEquals("U", residues.get(55).get("residueName").asText());
        assertEquals("A", residues.get(57).get("residueName").asText());

        // structure: label_asym_id of the chain read from the ATOM rows of the file
        String expectedLabel = labelAsymIdOfAuthChain(text(REF_4PLX), "B");
        assertEquals("B", expectedLabel);
        JsonNode structure = root.get("structure");
        assertEquals(expectedLabel, structure.get("labelAsymId").asText());
        assertEquals("B", structure.get("authAsymId").asText());
        assertEquals(1, structure.get("modelId").asInt());
        // the key sits next to authAsymId, before provenance
        List<String> keys = new ArrayList<>();
        structure.fieldNames().forEachRemaining(keys::add);
        assertEquals(List.of("pdbId", "sequence", "header", "modelId", "authAsymId", "labelAsymId", "provenance"), keys);
        // the sequence of the document is the reference one: 76 letters
        assertEquals(76, structure.get("sequence").asText().length());
    }

    // ------------------------------------------------------------------ //
    //  2. Coherence of the interactions with the table                    //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("2. Con riferimento ogni residuo di basePairs, stackings e baseTriples esiste in residues[]; nessuno cade nei non modellati")
    void interactionsPointToExistingRows() throws Exception {
        ChainReference reference = ChainReferenceReader.read(file(REF_4PLX), "B");
        // mc-annotate has base pairs and stackings; bpnet has base triples (derived): both, to cover the three arrays
        for (String[] entry : new String[][] {
            { "MCANNOTATE", "rna-output/mc-annotate/txt/4PLX_B.txt" },
            { "BPNET", BPNET_4PLX_B },
        }) {
            JsonNode root = exportWithReference(ToolType.valueOf(entry[0]), entry[1], reference);
            Set<Integer> positions = new HashSet<>();
            root.get("residues").forEach(r -> positions.add(r.get("position").asInt()));
            assertEquals(76, positions.size());

            int checked = 0;
            for (JsonNode bp : root.get("basePairs")) {
                for (String side : new String[] { "firstResidue", "secondResidue" }) {
                    int p = bp.get(side).asInt();
                    assertTrue(positions.contains(p), entry[0] + " basePair side " + p);
                    assertFalse(p >= 56 && p <= 58, "a pair on the unmodelled position " + p);
                    checked++;
                }
            }
            for (JsonNode st : root.get("stackings")) {
                for (String side : new String[] { "firstResidue", "secondResidue" }) {
                    int p = st.get(side).asInt();
                    assertTrue(positions.contains(p), entry[0] + " stacking side " + p);
                    assertFalse(p >= 56 && p <= 58);
                    checked++;
                }
            }
            for (JsonNode triple : root.get("baseTriples")) {
                for (JsonNode p : triple.get("residues")) {
                    assertTrue(positions.contains(p.asInt()), entry[0] + " triple residue " + p);
                    assertFalse(p.asInt() >= 56 && p.asInt() <= 58);
                    checked++;
                }
            }
            assertTrue(checked > 0, entry[0]);
        }
        // mc-annotate gives stackings and bpnet gives triples on 4PLX_B (the arrays above were really exercised)
        JsonNode mc = exportWithReference(ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/4PLX_B.txt", reference);
        assertTrue(mc.get("stackings").size() > 0);
        assertTrue(exportWithReference(ToolType.BPNET, BPNET_4PLX_B, reference).get("baseTriples").size() > 0);
    }

    // ------------------------------------------------------------------ //
    //  3. Without reference: as before                                    //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("3. Senza riferimento: solo le posizioni con interazioni, labelSeqId e labelAsymId null, authSeqId con il fallback attuale")
    void withoutReferenceNothingChangesButTheNewNullKeys() throws Exception {
        // bpnet: author numbers from the tool (the PDB number of the second integer, task #20)
        var withoutReference = RnaModelEnricher.enrich(parse(ToolType.BPNET, BPNET_4PLX_B), ToolType.BPNET, DATE);
        assertTrue(withoutReference.getReferenceResidues().isEmpty());
        JsonNode root = mapper.readTree(exporter.export(withoutReference));

        assertEquals("0.4.0", root.get("schemaVersion").asText());
        assertEquals(withoutReference.getResidueByPosition().size(), root.get("residues").size());
        assertTrue(root.get("residues").size() < 73, "only the residues with interactions");
        assertTrue(root.get("structure").get("labelAsymId").isNull());
        for (JsonNode r : root.get("residues")) {
            assertTrue(r.get("labelSeqId").isNull());
            assertFalse(r.get("authSeqId").isNull(), "without a reference authSeqId is never null");
        }
        // the author number of bpnet is kept: the residue with serial 61 is PDB number 64 (line 86 of the file)
        boolean found64 = false;
        for (JsonNode r : root.get("residues")) {
            if (r.get("authSeqId").asInt() == 64) found64 = true;
        }
        assertTrue(found64);

        // RNApolis reports no residue identity: authSeqId is the old fallback, position
        var rnapolis = RnaModelEnricher.enrich(parse(ToolType.RNAPOLIS, "rna-output/rnapolis/4PLX_B.3db"), ToolType.RNAPOLIS, DATE);
        JsonNode rnapolisRoot = mapper.readTree(exporter.export(rnapolis));
        assertTrue(rnapolisRoot.get("residues").size() > 0);
        for (JsonNode r : rnapolisRoot.get("residues")) {
            assertEquals(r.get("position").asInt(), r.get("authSeqId").asInt(), "fallback position + 1");
            assertTrue(r.get("labelSeqId").isNull());
        }
    }

    // ------------------------------------------------------------------ //
    //  4. PDB reference                                                   //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("4. Riferimento PDB: tabella 1..73, labelSeqId e labelAsymId null; il PDB non ha residui senza coordinate")
    void pdbReference() throws Exception {
        ChainReference reference = ChainReferenceReader.read(file(REF_PDB), "B");
        // A PDB file has no label columns: nothing to read, and the reference says so
        assertNull(reference.labelAsymId());
        JsonNode root = exportWithReference(ToolType.BPNET, BPNET_4PLX_B, reference);

        JsonNode residues = root.get("residues");
        // 4PLX_chain_B.pdb has 73 polymer residues (README of the fixtures: positions 56-58 have no coordinates)
        assertEquals(73, residues.size());
        for (int i = 0; i < 73; i++) {
            JsonNode r = residues.get(i);
            assertEquals(i + 1, r.get("position").asInt());
            assertTrue(r.get("labelSeqId").isNull(), "a PDB reference has no label_seq_id");
            // the PDB lists only the residues with atoms, so none is unmodelled: authSeqId is never null here
            assertFalse(r.get("authSeqId").isNull());
        }
        assertTrue(root.get("structure").get("labelAsymId").isNull());
        assertEquals("B", root.get("structure").get("authAsymId").asText());
        // positions are the ordinal of the PDB: author number 59 is position 56
        assertEquals(59, residues.get(55).get("authSeqId").asInt());
    }

    // ------------------------------------------------------------------ //
    //  5. Reference with zero interactions                                //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("5. Riferimento senza interazioni: tabella di 76 righe e modelId, authAsymId e labelAsymId dal primo residuo della tabella")
    void referenceWithoutInteractions() throws Exception {
        ChainReference reference = ChainReferenceReader.read(file(REF_4PLX), "B");
        ExtendedRNASecondaryStructure aligned = ReferenceReindexer.reindex(
            new ExtendedRNASecondaryStructure.Builder().build(),
            ToolType.BPNET,
            reference
        );
        assertTrue(aligned.getPairs().isEmpty());
        JsonNode root = mapper.readTree(exporter.export(RnaModelEnricher.enrich(aligned, ToolType.BPNET, reference, DATE)));

        assertEquals(76, root.get("residues").size());
        assertEquals(0, root.get("basePairs").size());
        assertEquals(0, root.get("stackings").size());
        assertEquals(0, root.get("baseTriples").size());
        JsonNode structure = root.get("structure");
        // with zero interactions and no reference these three are null; with a reference they come from the table
        assertEquals(1, structure.get("modelId").asInt());
        assertEquals("B", structure.get("authAsymId").asText());
        assertEquals("B", structure.get("labelAsymId").asText());
        assertEquals(3, root.get("residues").findValues("authSeqId").stream().filter(JsonNode::isNull).count());

        // and without a reference, the same empty structure keeps the three at null
        JsonNode plain = mapper.readTree(
            exporter.export(RnaModelEnricher.enrich(new ExtendedRNASecondaryStructure.Builder().build(), ToolType.BPNET, DATE))
        );
        assertEquals(0, plain.get("residues").size());
        assertTrue(plain.get("structure").get("modelId").isNull());
        assertTrue(plain.get("structure").get("authAsymId").isNull());
        assertTrue(plain.get("structure").get("labelAsymId").isNull());
    }
}
