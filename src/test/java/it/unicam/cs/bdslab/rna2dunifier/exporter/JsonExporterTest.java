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
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.util.Iterator;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Tests for {@link JsonExporter} (Task 17, revised Task 19 and Task 40), against the schema in
 * {@code docs/design/json-export/json-schema-spec.md} (schema version 0.4.0).
 *
 * <p>{@link #threePairsSharingAResidue()} builds a small synthetic structure with two base
 * pairs and one stacking interaction sharing residues, specifically to exercise position
 * resolution (a residue referenced by more than one interaction) and the full field set of a
 * "normal" document in one place; the other tests isolate one rule each.
 */
@DisplayName("JsonExporter")
class JsonExporterTest {

    private final JsonExporter exporter = new JsonExporter();
    private final ObjectMapper mapper = new ObjectMapper();

    /**
     * A, B, C at positions 0,1,2 (0-based): A-B is cWW, B-C is cWH (both sharing residue B), and
     * A-C is a stacking interaction (sharing residues A and C with the two base pairs). The
     * shared-pairing graph also derives exactly one base triple {A,B,C}.
     */
    private EnrichedRNASecondaryStructure threeResidueStructure() {
        ResidueId a = new ResidueId.Builder().setPdbId("1ABC").setModelId(1).setAuthAsymId("A").setAuthSeqId(10).setResidueName("G").build();
        ResidueId b = new ResidueId.Builder().setPdbId("1ABC").setModelId(1).setAuthAsymId("A").setAuthSeqId(11).setResidueName("C").build();
        ResidueId c = new ResidueId.Builder().setPdbId("1ABC").setModelId(1).setAuthAsymId("A").setAuthSeqId(12).setResidueName("A").build();

        Pair ab = new Pair.Builder()
            .setPos1(0)
            .setPos2(1)
            .setType(BondType.LEONTIS_WESTHOF_cWW)
            .setResidue1(a)
            .setResidue2(b)
            .build();
        Pair bc = new Pair.Builder()
            .setPos1(1)
            .setPos2(2)
            .setType(BondType.LEONTIS_WESTHOF_cWH)
            .setResidue1(b)
            .setResidue2(c)
            .build();
        Pair ac = new Pair.Builder()
            .setPos1(0)
            .setPos2(2)
            .setType(BondType.STACKING)
            .setResidue1(a)
            .setResidue2(c)
            .setStackingTopology("upward")
            .build();

        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GCA")
            .addPair(ab)
            .addPair(bc)
            .addPair(ac)
            .addHeaderInfo("PDB ID", "1ABC")
            .addHeaderInfo("Tool Version", "v1.0")
            .build();

        return RnaModelEnricher.enrich(structure, ToolType.X3DNA, "2026-01-01T00:00:00Z");
    }

    @Test
    @DisplayName("structure carries modelId/authAsymId/provenance; residues/interactions resolve positions correctly")
    void threePairsSharingAResidue() throws Exception {
        JsonNode root = mapper.readTree(exporter.export(threeResidueStructure()));

        // task #40: 0.3.0 -> 0.4.0 (labelSeqId, structure.labelAsymId, nullable authSeqId)
        assertEquals("0.4.0", root.get("schemaVersion").asText());

        JsonNode structure = root.get("structure");
        assertEquals("1ABC", structure.get("pdbId").asText());
        assertEquals("GCA", structure.get("sequence").asText());
        assertEquals("1ABC", structure.get("header").get("PDB ID").asText());
        assertEquals("v1.0", structure.get("header").get("Tool Version").asText());
        assertEquals(1, structure.get("modelId").asInt());
        assertEquals("A", structure.get("authAsymId").asText());
        JsonNode provenance = structure.get("provenance");
        assertEquals("X3DNA", provenance.get("toolName").asText());
        assertEquals("v1.0", provenance.get("toolVersion").asText());
        assertEquals("2026-01-01T00:00:00Z", provenance.get("executionDate").asText());

        JsonNode residues = root.get("residues");
        assertEquals(3, residues.size());
        assertEquals(1, residues.get(0).get("position").asInt());
        assertEquals(10, residues.get(0).get("authSeqId").asInt());
        assertEquals("G", residues.get(0).get("residueName").asText());
        assertEquals(2, residues.get(1).get("position").asInt());
        assertEquals(11, residues.get(1).get("authSeqId").asInt());
        assertEquals(3, residues.get(2).get("position").asInt());
        assertEquals(12, residues.get(2).get("authSeqId").asInt());

        // Residue B (position 2) is firstResidue nowhere, secondResidue of the cWW pair, and
        // firstResidue of the cWH pair: both must resolve to the same position.
        JsonNode basePairs = root.get("basePairs");
        assertEquals(2, basePairs.size());
        JsonNode cWW = find(basePairs, "normalizedFamily", "cWW");
        JsonNode cWH = find(basePairs, "normalizedFamily", "cWH");
        assertEquals(1, cWW.get("firstResidue").asInt());
        assertEquals(2, cWW.get("secondResidue").asInt());
        assertEquals(2, cWH.get("firstResidue").asInt());
        assertEquals(3, cWH.get("secondResidue").asInt());

        JsonNode stackings = root.get("stackings");
        assertEquals(1, stackings.size());
        assertEquals(1, stackings.get(0).get("firstResidue").asInt());
        assertEquals(3, stackings.get(0).get("secondResidue").asInt());
        assertEquals("upward", stackings.get(0).get("topology").asText());

        // {A,B,C} (positions 1,2,3) is derived from the two base pairs sharing pivot B.
        JsonNode baseTriples = root.get("baseTriples");
        assertEquals(1, baseTriples.size());
        JsonNode tripleResidues = baseTriples.get(0).get("residues");
        assertEquals(1, tripleResidues.get(0).asInt());
        assertEquals(2, tripleResidues.get(1).asInt());
        assertEquals(3, tripleResidues.get(2).asInt());
    }

    @Test
    @DisplayName("every basePairs[] key is present, with explicit null for fields the tool did not report")
    void allBasePairKeysAlwaysPresentWithExplicitNull() throws Exception {
        JsonNode bp = find(mapper.readTree(exporter.export(threeResidueStructure())).get("basePairs"), "normalizedFamily", "cWW");

        for (String key : new String[] {
            "firstResidue", "secondResidue", "normalizedFamily", "cisTransOrientation",
            "firstEdge", "secondEdge", "strandOrientation", "saengerClassification",
        }) {
            assertTrue(bp.has(key), "missing key: " + key);
        }
        // Not set on the synthetic Pair, so every optional field must be present as a JSON null
        // (never an omitted key), per the "no omission" convention (design doc §3).
        assertTrue(bp.get("firstEdge").isNull());
        assertTrue(bp.get("secondEdge").isNull());
        assertTrue(bp.get("strandOrientation").isNull());
        assertTrue(bp.get("saengerClassification").isNull());
    }

    @Test
    @DisplayName("residues[]/stackings[]/baseTriples[] keys are present, with explicit null where applicable")
    void otherArraysKeysAlwaysPresentWithExplicitNull() throws Exception {
        JsonNode root = mapper.readTree(exporter.export(threeResidueStructure()));

        JsonNode residue = root.get("residues").get(0);
        // task #40: labelSeqId is a new key of residues[], always written
        for (String key : new String[] { "position", "authSeqId", "insertionCode", "residueName", "labelSeqId" }) {
            assertTrue(residue.has(key), "missing key: " + key);
        }
        assertTrue(residue.get("insertionCode").isNull(), "not set on the synthetic ResidueId, must be an explicit null");
        assertTrue(residue.get("labelSeqId").isNull(), "not set on the synthetic ResidueId (no reference), must be an explicit null");

        JsonNode stacking = root.get("stackings").get(0);
        for (String key : new String[] { "firstResidue", "secondResidue", "topology" }) {
            assertTrue(stacking.has(key), "missing key: " + key);
        }

        JsonNode triple = root.get("baseTriples").get(0);
        assertTrue(triple.has("residues"));
    }

    @Test
    @DisplayName("modelId/authAsymId/provenance live only in structure, never repeated on residues or interactions")
    void modelIdAuthAsymIdProvenanceOnlyInStructure() throws Exception {
        JsonNode root = mapper.readTree(exporter.export(threeResidueStructure()));

        assertTrue(root.get("structure").has("modelId"));
        assertTrue(root.get("structure").has("authAsymId"));
        assertTrue(root.get("structure").has("labelAsymId"), "task #40: new key of structure");
        assertTrue(root.get("structure").get("labelAsymId").isNull(), "no reference: explicit null");
        assertTrue(root.get("structure").has("provenance"));

        for (JsonNode residue : root.get("residues")) {
            assertFalse(residue.has("modelId"), "modelId must not be repeated on residues[]");
            assertFalse(residue.has("authAsymId"), "authAsymId must not be repeated on residues[]");
            assertFalse(residue.has("labelAsymId"), "labelAsymId must not be repeated on residues[]");
        }
        for (JsonNode bp : root.get("basePairs")) {
            assertFalse(bp.has("provenance"), "provenance must not be repeated on basePairs[]");
        }
        for (JsonNode st : root.get("stackings")) {
            assertFalse(st.has("provenance"), "provenance must not be repeated on stackings[]");
        }
        for (JsonNode t : root.get("baseTriples")) {
            assertFalse(t.has("provenance"), "provenance must not be repeated on baseTriples[]");
        }
    }

    @Test
    @DisplayName("interChain is never written, on basePairs[] or stackings[] (Task 16: the field was removed from the model)")
    void interChainNeverPresent() throws Exception {
        JsonNode root = mapper.readTree(exporter.export(threeResidueStructure()));

        for (JsonNode bp : root.get("basePairs")) {
            assertFalse(bp.has("interChain"));
        }
        for (JsonNode st : root.get("stackings")) {
            assertFalse(st.has("interChain"));
        }
    }

    @Test
    @DisplayName("originalLabel is never written on basePairs[] (Task 19: the field was removed from the model)")
    void originalLabelNeverPresent() throws Exception {
        JsonNode root = mapper.readTree(exporter.export(threeResidueStructure()));

        for (JsonNode bp : root.get("basePairs")) {
            assertFalse(bp.has("originalLabel"));
        }
    }

    @Test
    @DisplayName("baseTriples[] entries carry only 'residues': no confirmedByTool/derivedFromPairs flag")
    void baseTriplesHaveNoFlags() throws Exception {
        JsonNode triple = mapper.readTree(exporter.export(threeResidueStructure())).get("baseTriples").get(0);

        assertFalse(triple.has("confirmedByTool"));
        assertFalse(triple.has("derivedFromPairs"));
        Iterator<String> fieldNames = triple.fieldNames();
        assertTrue(fieldNames.hasNext());
        assertEquals("residues", fieldNames.next());
        assertFalse(fieldNames.hasNext(), "baseTriples[] entries must have exactly one key: 'residues'");
    }

    @Test
    @DisplayName("annotationType is never written anywhere (dropped: redundant once provenance moved to structure)")
    void annotationTypeNeverPresent() throws Exception {
        String json = exporter.export(threeResidueStructure());
        assertFalse(json.contains("annotationType"), "annotationType must not appear anywhere in the export");
    }

    @Test
    @DisplayName("empty sequence (\"\") is exported as null, never as an empty string (design doc D6)")
    void emptySequenceBecomesNull() throws Exception {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder().setSequence("").build();
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.FR3D, "2026-01-01T00:00:00Z");

        JsonNode root = mapper.readTree(exporter.export(enriched));
        assertTrue(root.get("structure").get("sequence").isNull());
    }

    @Test
    @DisplayName("a structure with no interaction at all still gets a full, non-null document provenance")
    void documentProvenancePresentEvenWithoutAnyInteraction() throws Exception {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder().setSequence("").build();
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.BARNABA, "2026-01-01T00:00:00Z");

        JsonNode root = mapper.readTree(exporter.export(enriched));
        JsonNode structureNode = root.get("structure");
        assertEquals("BARNABA", structureNode.get("provenance").get("toolName").asText());
        assertEquals("2026-01-01T00:00:00Z", structureNode.get("provenance").get("executionDate").asText());
        assertTrue(structureNode.get("modelId").isNull());
        assertTrue(structureNode.get("authAsymId").isNull());
        assertTrue(structureNode.get("labelAsymId").isNull());
        assertEquals(0, root.get("residues").size());
        assertEquals(0, root.get("basePairs").size());
        assertEquals(0, root.get("stackings").size());
        assertEquals(0, root.get("baseTriples").size());
    }

    private JsonNode find(JsonNode array, String field, String value) {
        for (JsonNode node : array) {
            if (value.equals(node.get(field).asText())) return node;
        }
        throw new AssertionError("No element with " + field + "=" + value + " found in " + array);
    }
}
