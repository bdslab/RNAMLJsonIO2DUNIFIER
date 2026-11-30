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

import com.fasterxml.jackson.core.JsonProcessingException;
import com.fasterxml.jackson.core.util.DefaultIndenter;
import com.fasterxml.jackson.core.util.DefaultPrettyPrinter;
import com.fasterxml.jackson.core.util.Separators;
import com.fasterxml.jackson.databind.ObjectMapper;
import com.fasterxml.jackson.databind.node.ArrayNode;
import com.fasterxml.jackson.databind.node.ObjectNode;
import it.unicam.cs.bdslab.rna2dunifier.models.AnalysisProvenance;
import it.unicam.cs.bdslab.rna2dunifier.models.BasePairInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.BaseTripleInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.models.StackingInteraction;
import java.util.IdentityHashMap;
import java.util.Map;
import java.util.SortedMap;

/**
 * Exports an {@link EnrichedRNASecondaryStructure} to the JSON document format defined in
 * {@code docs/design/json-export/json-schema-spec.md} (schema version {@value #SCHEMA_VERSION}).
 *
 * <p>A document represents one tool's analysis of one structure. The exporter is a pure
 * projection: no value is computed, mapped, or normalised here — every field is read directly
 * from the enriched model, verbatim. Fidelity rules (e.g. {@code ""} → {@code null} for
 * {@link ExtendedRNASecondaryStructure#getSequence()}, tool placeholders mapped to {@code null})
 * are the enricher/listeners' responsibility, not this class's (see the design doc, §3.4).
 *
 * <p>Every key defined by the schema is always written; a value the source tool does not report
 * is an explicit JSON {@code null}, never an omitted key.
 *
 * <p>With a reference (an enriched structure whose
 * {@link EnrichedRNASecondaryStructure#getReferenceResidues()} is not empty), {@code residues[]} has one
 * row for every position {@code 1..N} of the reference, with no gaps: the residues without coordinates are in it,
 * recognised only by {@code authSeqId} equal to {@code null} together with a {@code labelSeqId}. Without a
 * reference, {@code residues[]} has only the positions referenced by an interaction, as before.
 *
 * @author Leonardo Castignani
 * @see EnrichedRNASecondaryStructure
 * @see BpseqExporter
 */
public class JsonExporter {

    /** Version of the JSON export schema this exporter produces (design doc §9 versioning). */
    public static final String SCHEMA_VERSION = "0.4.0";

    private final ObjectMapper mapper;
    private final DefaultPrettyPrinter prettyPrinter;

    public JsonExporter() {
        this.mapper = new ObjectMapper();
        // Force "\n" line endings regardless of the platform Maven runs on (Jackson's default
        // indenter otherwise uses System.lineSeparator(), which would emit CRLF on Windows and
        // make the generated examples differ from what a Linux CI run would produce).
        DefaultIndenter indenter = new DefaultIndenter("  ", "\n");
        // No space before ':' (Jackson's default is "key" : "value"), matching the style of
        // every other JSON file already committed under docs/design/json-export/.
        Separators separators = Separators.createDefaultInstance()
            .withObjectFieldValueSpacing(Separators.Spacing.AFTER);
        this.prettyPrinter = new DefaultPrettyPrinter(separators);
        this.prettyPrinter.indentObjectsWith(indenter);
        this.prettyPrinter.indentArraysWith(indenter);
    }

    /**
     * Exports the given enriched structure to a pretty-printed JSON string.
     *
     * @param enriched the structure to export (one tool's analysis of one structure)
     * @return the JSON document as a string, matching the export schema
     */
    public String export(EnrichedRNASecondaryStructure enriched) {
        ObjectNode root = mapper.createObjectNode();
        root.put("schemaVersion", SCHEMA_VERSION);
        root.set("structure", buildStructure(enriched));
        root.set("residues", buildResidues(enriched));

        Map<ResidueId, Integer> positionOf = buildPositionIndex(enriched);
        root.set("basePairs", buildBasePairs(enriched, positionOf));
        root.set("stackings", buildStackings(enriched, positionOf));
        root.set("baseTriples", buildBaseTriples(enriched, positionOf));

        try {
            return mapper.writer(prettyPrinter).writeValueAsString(root);
        } catch (JsonProcessingException e) {
            // Cannot happen: root is built exclusively from ObjectNode/ArrayNode/scalar values,
            // never from an arbitrary POJO that Jackson could fail to introspect.
            throw new IllegalStateException("Unexpected failure serializing the JSON export document", e);
        }
    }

    /**
     * Builds the reverse index from a {@link ResidueId} instance (as held by an interaction) to
     * its 1-based "position", by reference identity — see
     * {@link EnrichedRNASecondaryStructure#getResidueByPosition()} for why reference equality is
     * both sufficient and the deliberately chosen approach here, instead of adding
     * {@code equals()}/{@code hashCode()} to {@link ResidueId}.
     */
    private Map<ResidueId, Integer> buildPositionIndex(EnrichedRNASecondaryStructure enriched) {
        Map<ResidueId, Integer> positionOf = new IdentityHashMap<>();
        for (Map.Entry<Integer, ResidueId> entry : enriched.getResidueByPosition().entrySet()) {
            positionOf.put(entry.getValue(), entry.getKey() + 1);
        }
        return positionOf;
    }

    /**
     * Resolves the 1-based "position" of a residue held by an interaction.
     *
     * @throws IllegalStateException if {@code residue} is not the exact instance registered in
     *                                {@link EnrichedRNASecondaryStructure#getResidueByPosition()}
     *                                — a modelling bug, not a tool-data issue: the exporter must
     *                                fail rather than guess (consistent with the design doc's
     *                                semantic rule that a residue table must be unambiguous, §6)
     */
    private int resolvePosition(Map<ResidueId, Integer> positionOf, ResidueId residue) {
        Integer position = positionOf.get(residue);
        if (position == null) {
            throw new IllegalStateException(
                "Residue referenced by an interaction is not registered in residueByPosition: " + residue
            );
        }
        return position;
    }

    private ObjectNode buildStructure(EnrichedRNASecondaryStructure enriched) {
        ExtendedRNASecondaryStructure source = enriched.getSource();
        SortedMap<Integer, ResidueId> byPosition = enriched.getResidueByPosition();
        // Document = one tool on one structure, so modelId/authAsymId/labelAsymId are uniform across
        // every residue the document references (verified on all 54 real sample files, none
        // multi-chain — see design doc §4/R8): the first entry in position order is as
        // representative as any other. Without any interaction there is none: then, with a reference,
        // the first residue of the reference table stands for the document (so modelId, authAsymId and
        // labelAsymId are written even for a document with zero interactions); without a reference
        // they are null.
        ResidueId representative = byPosition.isEmpty() ? null : byPosition.get(byPosition.firstKey());
        if (representative == null && !enriched.getReferenceResidues().isEmpty()) {
            representative = enriched.getReferenceResidues().get(enriched.getReferenceResidues().firstKey());
        }

        ObjectNode node = mapper.createObjectNode();
        node.put("pdbId", source.getHeaderInfo().get("PDB ID"));
        String sequence = source.getSequence();
        node.put("sequence", (sequence == null || sequence.isEmpty()) ? null : sequence);
        ObjectNode header = mapper.createObjectNode();
        source.getHeaderInfo().forEach(header::put);
        node.set("header", header);
        node.put("modelId", representative != null ? representative.getModelId() : null);
        node.put("authAsymId", representative != null ? representative.getAuthAsymId() : null);
        node.put("labelAsymId", representative != null ? representative.getLabelAsymId() : null);
        node.set("provenance", buildProvenance(enriched.getProvenance()));
        return node;
    }

    private ObjectNode buildProvenance(AnalysisProvenance provenance) {
        ObjectNode node = mapper.createObjectNode();
        node.put("toolName", provenance.getToolName());
        node.put("toolVersion", provenance.getToolVersion());
        node.put("executionDate", provenance.getExecutionDate());
        return node;
    }

    /**
     * The residue table: every position of the reference when there is one (including the residues
     * without coordinates, which have {@code authSeqId = null}), otherwise only the positions that an
     * interaction references. Both tables hold the same {@link ResidueId} instances for the positions with
     * interactions, so the position index built from {@code getResidueByPosition()} stays valid.
     */
    private ArrayNode buildResidues(EnrichedRNASecondaryStructure enriched) {
        SortedMap<Integer, ResidueId> table = enriched.getReferenceResidues().isEmpty()
            ? enriched.getResidueByPosition()
            : enriched.getReferenceResidues();
        ArrayNode array = mapper.createArrayNode();
        for (Map.Entry<Integer, ResidueId> entry : table.entrySet()) {
            ResidueId residue = entry.getValue();
            ObjectNode node = mapper.createObjectNode();
            node.put("position", entry.getKey() + 1);
            node.put("authSeqId", residue.getAuthSeqId());
            node.put("insertionCode", residue.getInsertionCode());
            node.put("residueName", residue.getResidueName());
            node.put("labelSeqId", residue.getLabelSeqId());
            array.add(node);
        }
        return array;
    }

    private ArrayNode buildBasePairs(EnrichedRNASecondaryStructure enriched, Map<ResidueId, Integer> positionOf) {
        ArrayNode array = mapper.createArrayNode();
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            ObjectNode node = mapper.createObjectNode();
            node.put("firstResidue", resolvePosition(positionOf, bp.getFirstResidue()));
            node.put("secondResidue", resolvePosition(positionOf, bp.getSecondResidue()));
            node.put("normalizedFamily", bp.getNormalizedFamily().getInfo());
            node.put("cisTransOrientation", bp.getCisTransOrientation());
            node.put("firstEdge", bp.getFirstEdge());
            node.put("secondEdge", bp.getSecondEdge());
            node.put("strandOrientation", bp.getStrandOrientation());
            node.put("saengerClassification", bp.getSaengerClassification());
            array.add(node);
        }
        return array;
    }

    private ArrayNode buildStackings(EnrichedRNASecondaryStructure enriched, Map<ResidueId, Integer> positionOf) {
        ArrayNode array = mapper.createArrayNode();
        for (StackingInteraction st : enriched.getStackingInteractions()) {
            ObjectNode node = mapper.createObjectNode();
            node.put("firstResidue", resolvePosition(positionOf, st.getFirstResidue()));
            node.put("secondResidue", resolvePosition(positionOf, st.getSecondResidue()));
            node.put("topology", st.getTopology());
            array.add(node);
        }
        return array;
    }

    private ArrayNode buildBaseTriples(EnrichedRNASecondaryStructure enriched, Map<ResidueId, Integer> positionOf) {
        ArrayNode array = mapper.createArrayNode();
        for (BaseTripleInteraction triple : enriched.getBaseTripleInteractions()) {
            ObjectNode node = mapper.createObjectNode();
            ArrayNode residues = mapper.createArrayNode();
            for (ResidueId residue : triple.getResidues()) {
                residues.add(resolvePosition(positionOf, residue));
            }
            node.set("residues", residues);
            array.add(node);
        }
        return array;
    }
}
