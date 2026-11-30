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
import com.networknt.schema.JsonSchema;
import com.networknt.schema.JsonSchemaFactory;
import com.networknt.schema.SpecVersion;
import com.networknt.schema.ValidationMessage;
import it.unicam.cs.bdslab.rna2dunifier.enrichment.RnaModelEnricher;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.io.IOException;
import java.io.InputStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.MethodSource;

/**
 * Validates {@link JsonExporter}'s output against
 * {@code docs/design/json-export/rna2dunifier-structure.schema.json} (schema version 0.4.0), on
 * every one of the 54 real sample files used throughout the design doc for all 7 supported
 * tools (json-schema-spec.md §7: "Costruito un documento nella forma dello schema per ognuno
 * dei 54 file campione ... e validato con JSON Schema 2020-12").
 *
 * <p>Barnaba's {@code .pairing.out} and {@code .stacking.out} files are parsed as two
 * independent documents (each a separate sample), matching how {@code BarnabaParserTest}
 * exercises them and how the design doc counts its 54 samples; x3dna-DSSR's {@code 1YMO_A.json}
 * (full variant, has {@code metadata.str_id}) and {@code 1YMO_A_dssr.json} (pair-only variant,
 * has {@code program}) are likewise two independent samples of the same structure; RNAview
 * contributes two file variants ({@code .pdb.out} / {@code .pdb_sort.out}) for each of its four
 * structures, and has no samples for 4PLX_B/4PLX_C or 3J6B.
 */
@DisplayName("JsonExporter output validates against the JSON export schema (54 real sample files)")
class JsonExporterSchemaValidationTest {

    record Sample(ToolType type, String path) {
        @Override
        public String toString() {
            return type + ": " + path;
        }
    }

    static List<Sample> samples() {
        String res = "rna-output/";
        return List.of(
            // Barnaba: pairing.out and stacking.out are parsed as independent documents.
            new Sample(ToolType.BARNABA, res + "barnaba/1YMO_A.pdb.ANNOTATE.pairing.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/1YMO_A.pdb.ANNOTATE.stacking.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/2K95_A.pdb.ANNOTATE.pairing.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/2K95_A.pdb.ANNOTATE.stacking.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/2M8K_A.pdb.ANNOTATE.pairing.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/2M8K_A.pdb.ANNOTATE.stacking.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/3J6B_A_A.pdb.ANNOTATE.pairing.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/3J6B_A_A.pdb.ANNOTATE.stacking.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/4PLX_A.pdb.ANNOTATE.pairing.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/4PLX_A.pdb.ANNOTATE.stacking.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/4PLX_B.pdb.ANNOTATE.pairing.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/4PLX_B.pdb.ANNOTATE.stacking.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/4PLX_C.pdb.ANNOTATE.pairing.out"),
            new Sample(ToolType.BARNABA, res + "barnaba/4PLX_C.pdb.ANNOTATE.stacking.out"),
            // FR3D
            new Sample(ToolType.FR3D, res + "fr3d/1YMO_A_A_basepair.json"),
            new Sample(ToolType.FR3D, res + "fr3d/2K95_A_A_basepair.json"),
            new Sample(ToolType.FR3D, res + "fr3d/2M8K_A_A_basepair.json"),
            new Sample(ToolType.FR3D, res + "fr3d/4PLX_A_A_basepair.json"),
            new Sample(ToolType.FR3D, res + "fr3d/4PLX_B_B_basepair.json"),
            new Sample(ToolType.FR3D, res + "fr3d/4PLX_C_C_basepair.json"),
            // bpnet
            new Sample(ToolType.BPNET, res + "bpnet/1YMO_A.1YMO_A.out"),
            new Sample(ToolType.BPNET, res + "bpnet/2K95_A.2K95_A.out"),
            new Sample(ToolType.BPNET, res + "bpnet/2M8K_A.2M8K_A.out"),
            new Sample(ToolType.BPNET, res + "bpnet/4PLX_A.4PLX_A.out"),
            new Sample(ToolType.BPNET, res + "bpnet/4PLX_B.4PLX_B.out"),
            new Sample(ToolType.BPNET, res + "bpnet/4PLX_C.4PLX_C.out"),
            // mc-annotate
            new Sample(ToolType.MCANNOTATE, res + "mc-annotate/txt/1YMO_A.txt"),
            new Sample(ToolType.MCANNOTATE, res + "mc-annotate/txt/2K95_A.txt"),
            new Sample(ToolType.MCANNOTATE, res + "mc-annotate/txt/2M8K_A.txt"),
            new Sample(ToolType.MCANNOTATE, res + "mc-annotate/txt/4PLX_A.txt"),
            new Sample(ToolType.MCANNOTATE, res + "mc-annotate/txt/4PLX_B.txt"),
            new Sample(ToolType.MCANNOTATE, res + "mc-annotate/txt/4PLX_C.txt"),
            // RNApolis
            new Sample(ToolType.RNAPOLIS, res + "rnapolis/1YMO_A.3db"),
            new Sample(ToolType.RNAPOLIS, res + "rnapolis/2K95_A.3db"),
            new Sample(ToolType.RNAPOLIS, res + "rnapolis/2M8K_A.3db"),
            new Sample(ToolType.RNAPOLIS, res + "rnapolis/4PLX_A.3db"),
            new Sample(ToolType.RNAPOLIS, res + "rnapolis/4PLX_B.3db"),
            new Sample(ToolType.RNAPOLIS, res + "rnapolis/4PLX_C.3db"),
            // RNAview (only 4 structures have samples; 2 file variants each)
            new Sample(ToolType.RNAVIEW, res + "rnaview/1YMO_A.pdb.out"),
            new Sample(ToolType.RNAVIEW, res + "rnaview/1YMO_A.pdb_sort.out"),
            new Sample(ToolType.RNAVIEW, res + "rnaview/2K95_A.pdb.out"),
            new Sample(ToolType.RNAVIEW, res + "rnaview/2K95_A.pdb_sort.out"),
            new Sample(ToolType.RNAVIEW, res + "rnaview/2M8K_A.pdb.out"),
            new Sample(ToolType.RNAVIEW, res + "rnaview/2M8K_A.pdb_sort.out"),
            new Sample(ToolType.RNAVIEW, res + "rnaview/4PLX_A.pdb.out"),
            new Sample(ToolType.RNAVIEW, res + "rnaview/4PLX_A.pdb_sort.out"),
            // x3dna-DSSR (8 files: 1YMO_A has both a full and a pair-only variant)
            new Sample(ToolType.X3DNA, res + "x3dna-dssr/1YMO_A.json"),
            new Sample(ToolType.X3DNA, res + "x3dna-dssr/1YMO_A_dssr.json"),
            new Sample(ToolType.X3DNA, res + "x3dna-dssr/2K95_A_dssr.json"),
            new Sample(ToolType.X3DNA, res + "x3dna-dssr/2M8K_A_dssr.json"),
            new Sample(ToolType.X3DNA, res + "x3dna-dssr/3J6B_A_A_dssr.json"),
            new Sample(ToolType.X3DNA, res + "x3dna-dssr/4PLX_A_dssr.json"),
            new Sample(ToolType.X3DNA, res + "x3dna-dssr/4PLX_B_dssr.json"),
            new Sample(ToolType.X3DNA, res + "x3dna-dssr/4PLX_C_dssr.json")
        );
    }

    @Test
    @DisplayName("the sample list covers exactly the 54 files the design doc validated")
    void sampleListHasExactlyFiftyFourEntries() {
        assertEquals(54, samples().size());
    }

    private JsonSchema loadSchema() throws IOException {
        // Loaded straight from docs/, not copied into src/main/resources yet (the design doc,
        // §9, says that copy happens only once the schema is approved).
        Path schemaPath = Path.of("docs/design/json-export/rna2dunifier-structure.schema.json");
        ObjectMapper mapper = new ObjectMapper();
        JsonNode schemaNode;
        try (InputStream is = Files.newInputStream(schemaPath)) {
            schemaNode = mapper.readTree(is);
        }
        return JsonSchemaFactory.getInstance(SpecVersion.VersionFlag.V202012).getSchema(schemaNode);
    }

    @ParameterizedTest(name = "{0}")
    @MethodSource("samples")
    @DisplayName("exports a document that validates against the schema")
    void everySampleExportsASchemaValidDocument(Sample sample) throws Exception {
        RnaStructureParser parser = ParserFactory.getParser(sample.type());
        ExtendedRNASecondaryStructure structure;
        try (InputStream is = resource(sample.path())) {
            structure = parser.parse(is);
        }
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, sample.type(), "2026-09-19T00:00:00Z");

        ObjectMapper mapper = new ObjectMapper();
        JsonNode document = mapper.readTree(new JsonExporter().export(enriched));
        Set<ValidationMessage> errors = loadSchema().validate(document);

        assertTrue(
            errors.isEmpty(),
            () -> sample + " produced an invalid document:\n" + errors.stream().map(ValidationMessage::getMessage).collect(Collectors.joining("\n"))
        );
    }

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    // -------------------------------------------------------------------------
    // task #40: documents with a reference, and the examples in docs/
    // -------------------------------------------------------------------------

    private java.io.File resourceFile(String path) throws Exception {
        java.net.URL url = getClass().getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        return new java.io.File(url.toURI());
    }

    private Set<ValidationMessage> validate(String json) throws Exception {
        return loadSchema().validate(new ObjectMapper().readTree(json));
    }

    private static String messages(Set<ValidationMessage> errors) {
        return errors.stream().map(ValidationMessage::getMessage).collect(Collectors.joining("\n"));
    }

    @Test
    @DisplayName("task #40: documents with a reference (mmCIF with unmodelled residues, PDB, zero interactions) validate against the schema 0.4.0")
    void documentsWithAReferenceAreValid() throws Exception {
        var toolOutput = "rna-output/bpnet/4PLX_B.4PLX_B.out";
        for (String referenceFile : List.of("mmcif/4PLX.cif", "mmcif/4PLX_chain_B.pdb", "mmcif/4PLX_no_seqres.cif")) {
            var reference = it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader.read(resourceFile(referenceFile), "B");
            ExtendedRNASecondaryStructure parsed;
            try (InputStream is = resource(toolOutput)) {
                parsed = ParserFactory.getParser(ToolType.BPNET).parse(is);
            }
            ExtendedRNASecondaryStructure aligned = it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer.reindex(parsed, ToolType.BPNET, reference);
            String json = new JsonExporter().export(RnaModelEnricher.enrich(aligned, ToolType.BPNET, reference, "2026-09-19T00:00:00Z"));
            Set<ValidationMessage> errors = validate(json);
            assertTrue(errors.isEmpty(), referenceFile + " produced an invalid document:\n" + messages(errors));
        }

        // zero interactions with a reference
        var reference = it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader.read(resourceFile("mmcif/4PLX.cif"), "B");
        ExtendedRNASecondaryStructure empty = it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer.reindex(
            new ExtendedRNASecondaryStructure.Builder().build(),
            ToolType.BPNET,
            reference
        );
        Set<ValidationMessage> errors = validate(new JsonExporter().export(RnaModelEnricher.enrich(empty, ToolType.BPNET, reference, "2026-09-19T00:00:00Z")));
        assertTrue(errors.isEmpty(), "zero interactions with a reference:\n" + messages(errors));
    }

    @Test
    @DisplayName("task #40: the schema 0.4.0 rejects a document that drops labelSeqId or structure.labelAsymId, or that has an unmodelled residue without labelSeqId")
    void schemaRequiresTheNewKeys() throws Exception {
        String valid = new JsonExporter().export(
            RnaModelEnricher.enrich(
                ParserFactory.getParser(ToolType.BPNET).parse(resource("rna-output/bpnet/1YMO_A.1YMO_A.out")),
                ToolType.BPNET,
                "2026-09-19T00:00:00Z"
            )
        );
        assertTrue(validate(valid).isEmpty());
        ObjectMapper mapper = new ObjectMapper();

        com.fasterxml.jackson.databind.node.ObjectNode withoutLabelSeqId = (com.fasterxml.jackson.databind.node.ObjectNode) mapper.readTree(valid);
        ((com.fasterxml.jackson.databind.node.ObjectNode) withoutLabelSeqId.get("residues").get(0)).remove("labelSeqId");
        assertFalse(loadSchema().validate(withoutLabelSeqId).isEmpty(), "labelSeqId is required");

        com.fasterxml.jackson.databind.node.ObjectNode withoutLabelAsymId = (com.fasterxml.jackson.databind.node.ObjectNode) mapper.readTree(valid);
        ((com.fasterxml.jackson.databind.node.ObjectNode) withoutLabelAsymId.get("structure")).remove("labelAsymId");
        assertFalse(loadSchema().validate(withoutLabelAsymId).isEmpty(), "structure.labelAsymId is required");

        com.fasterxml.jackson.databind.node.ObjectNode oldVersion = (com.fasterxml.jackson.databind.node.ObjectNode) mapper.readTree(valid);
        oldVersion.put("schemaVersion", "0.3.0");
        assertFalse(loadSchema().validate(oldVersion).isEmpty(), "schemaVersion is 0.4.0");

        // authSeqId null is now allowed (a residue without coordinates), labelSeqId 0 is not
        com.fasterxml.jackson.databind.node.ObjectNode nullAuth = (com.fasterxml.jackson.databind.node.ObjectNode) mapper.readTree(valid);
        ((com.fasterxml.jackson.databind.node.ObjectNode) nullAuth.get("residues").get(0)).putNull("authSeqId");
        assertTrue(loadSchema().validate(nullAuth).isEmpty());
        ((com.fasterxml.jackson.databind.node.ObjectNode) nullAuth.get("residues").get(0)).put("labelSeqId", 0);
        assertFalse(loadSchema().validate(nullAuth).isEmpty(), "labelSeqId starts at 1");
    }

    @Test
    @DisplayName("task #40: the three JSON examples in docs/design/json-export/examples validate against the schema")
    void examplesInDocsAreValid() throws Exception {
        Path dir = Path.of("docs/design/json-export/examples");
        List<Path> examples;
        try (var stream = Files.list(dir)) {
            examples = stream.filter(p -> p.getFileName().toString().endsWith(".json")).sorted().toList();
        }
        assertEquals(
            List.of("1YMO_A.mcannotate.example.json", "1YMO_A.x3dna.example.json", "4PLX_B.bpnet.reference.example.json"),
            examples.stream().map(p -> p.getFileName().toString()).toList()
        );
        for (Path example : examples) {
            Set<ValidationMessage> errors = validate(Files.readString(example));
            assertTrue(errors.isEmpty(), example + " is not valid:\n" + messages(errors));
        }
    }
}
