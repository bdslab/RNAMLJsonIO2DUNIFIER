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

package it.unicam.cs.bdslab.rna2dunifier.integration;

import static org.junit.jupiter.api.Assertions.*;

import com.fasterxml.jackson.databind.JsonNode;
import com.fasterxml.jackson.databind.ObjectMapper;
import com.fasterxml.jackson.databind.node.ObjectNode;
import it.unicam.cs.bdslab.rna2dunifier.OutputFormat;
import it.unicam.cs.bdslab.rna2dunifier.RnaUnifier;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader;
import it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer;
import java.io.File;
import java.io.InputStream;
import java.net.URISyntaxException;
import java.net.URL;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * The {@code modelId} of the residues follows the {@code modelNumber} of the reference: with a reference, every
 * {@link ResidueId} produced by the pipeline has the model of the reference (the residues of the pairs and the
 * residues of the reference without interactions); without a reference it stays 1, by decision.
 *
 * <p>The fixture {@code 2K95_models1-2.cif} is the NMR structure 2K95 with its models 1 and 2 (the only fixture with
 * more than one model). Checked on the file: both models have chain A, the same 48 residues with the same author
 * numbers (93 to 184, with a jump) and the same atoms; only the coordinates differ. So an alignment to model 1 and to
 * model 2 gives the same residues, positions and pairs, and only the model number tells them apart.
 */
@DisplayName("modelNumber del riferimento e modelId dei residui")
class ModelNumberTest {

    private static final String REF = "mmcif/2K95_models1-2.cif";
    private static final String BPNET_2K95_A = "rna-output/bpnet/2K95_A.2K95_A.out";
    private static final String RNAPOLIS_2K95_A = "rna-output/rnapolis/2K95_A.3db";

    private final ObjectMapper mapper = new ObjectMapper();
    private final RnaUnifier unifier = new RnaUnifier();

    private static File file(String path) {
        URL url = ModelNumberTest.class.getClassLoader().getResource(path);
        assertNotNull(url, "Resource not found: " + path);
        try {
            return new File(url.toURI());
        } catch (URISyntaxException e) {
            throw new IllegalStateException(e);
        }
    }

    private static ExtendedRNASecondaryStructure parse(ToolType tool, String path) throws Exception {
        try (InputStream is = ModelNumberTest.class.getClassLoader().getResourceAsStream(path)) {
            assertNotNull(is, "Resource not found: " + path);
            return ParserFactory.getParser(tool).parse(is);
        }
    }

    // ------------------------------------------------------------------ //
    //  1. JSON through the facade                                         //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("1. JSON con riferimento: structure.modelId vale il modelNumber (1 e 2); il resto del documento non cambia")
    void jsonModelIdFollowsModelNumber() throws Exception {
        JsonNode model1 = mapper.readTree(
            unifier.processLocal(file(BPNET_2K95_A), ToolType.BPNET, OutputFormat.JSON, file(REF), "A", 1)
        );
        JsonNode model2 = mapper.readTree(
            unifier.processLocal(file(BPNET_2K95_A), ToolType.BPNET, OutputFormat.JSON, file(REF), "A", 2)
        );
        // the default is model 1 too
        JsonNode byDefault = mapper.readTree(
            unifier.processLocal(file(BPNET_2K95_A), ToolType.BPNET, OutputFormat.JSON, file(REF), "A")
        );

        assertEquals(1, model1.get("structure").get("modelId").asInt());
        assertEquals(2, model2.get("structure").get("modelId").asInt());
        assertEquals(1, byDefault.get("structure").get("modelId").asInt());

        // both models have the same residues with the same author numbers: the rest of the document is the same
        assertEquals(48, model1.get("residues").size());
        assertEquals(model1.get("residues"), model2.get("residues"));
        assertFalse(model1.get("basePairs").isEmpty());
        assertEquals(model1.get("basePairs"), model2.get("basePairs"));
        assertEquals(withoutModelAndDate(model1.get("structure")), withoutModelAndDate(model2.get("structure")));
    }

    private static JsonNode withoutModelAndDate(JsonNode structure) {
        ObjectNode copy = structure.deepCopy();
        copy.remove("modelId");
        copy.remove("provenance");
        return copy;
    }

    // ------------------------------------------------------------------ //
    //  2. The enriched model                                              //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("2. parseLocal: ogni ResidueId (con e senza interazioni) ha modelId = modelNumber")
    void everyResidueOfTheEnrichedModelHasTheModelOfTheReference() throws Exception {
        for (int modelNumber : new int[] { 1, 2 }) {
            EnrichedRNASecondaryStructure model = unifier.parseLocal(
                file(BPNET_2K95_A),
                ToolType.BPNET,
                file(REF),
                "A",
                modelNumber
            );
            assertFalse(model.getResidueByPosition().isEmpty());
            for (ResidueId id : model.getResidueByPosition().values()) {
                assertEquals(modelNumber, id.getModelId(), "residue with interactions, model " + modelNumber);
            }
            assertEquals(48, model.getReferenceResidues().size());
            // some positions of the table have no interaction: they are built from the reference
            assertTrue(model.getReferenceResidues().size() > model.getResidueByPosition().size());
            for (ResidueId id : model.getReferenceResidues().values()) {
                assertEquals(modelNumber, id.getModelId(), "residue of the reference, model " + modelNumber);
            }
        }
    }

    // ------------------------------------------------------------------ //
    //  3. The reindexer, on both paths                                    //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("3. Riallineatore: modelId = modelNumber con l'allineamento per numero d'autore (anche se l'originale ne ha uno) e per flag (RNApolis)")
    void reindexerSetsTheModelOnBothPaths() throws Exception {
        ChainReference model2 = ChainReferenceReader.read(file(REF), "A", 2);
        assertEquals(2, model2.modelNumber());

        // by modelled flags (RNApolis: no residue identity in the tool output)
        ExtendedRNASecondaryStructure rnapolis = ReferenceReindexer.reindex(
            parse(ToolType.RNAPOLIS, RNAPOLIS_2K95_A),
            ToolType.RNAPOLIS,
            model2
        );
        assertFalse(rnapolis.getPairs().isEmpty());
        for (Pair p : rnapolis.getPairs()) {
            assertEquals(2, p.getResidue1().getModelId());
            assertEquals(2, p.getResidue2().getModelId());
        }

        // by author number (bpnet reports no model: null in the tool output)
        ExtendedRNASecondaryStructure bpnetParsed = parse(ToolType.BPNET, BPNET_2K95_A);
        for (Pair p : bpnetParsed.getPairs()) {
            assertNull(p.getResidue1().getModelId(), "bpnet does not report a model");
        }
        ExtendedRNASecondaryStructure bpnet = ReferenceReindexer.reindex(bpnetParsed, ToolType.BPNET, model2);
        assertFalse(bpnet.getPairs().isEmpty());
        for (Pair p : bpnet.getPairs()) {
            assertEquals(2, p.getResidue1().getModelId());
            assertEquals(2, p.getResidue2().getModelId());
        }

        // by author number, with a model in the tool output: the one of the reference wins (residues 93 and 94 of chain A)
        ResidueId first = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(93).setModelId(7).build();
        ResidueId second = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(94).setModelId(7).build();
        ExtendedRNASecondaryStructure withModel = new ExtendedRNASecondaryStructure.Builder()
            .addPair(
                new Pair.Builder()
                    .setPos1(0)
                    .setPos2(1)
                    .setType(BondType.LEONTIS_WESTHOF_cWW)
                    .setResidue1(first)
                    .setResidue2(second)
                    .build()
            )
            .build();
        ExtendedRNASecondaryStructure aligned = ReferenceReindexer.reindex(withModel, ToolType.BPNET, model2);
        assertEquals(1, aligned.getPairs().size());
        assertEquals(2, aligned.getPairs().get(0).getResidue1().getModelId());
        assertEquals(2, aligned.getPairs().get(0).getResidue2().getModelId());
    }

    // ------------------------------------------------------------------ //
    //  4. The reader                                                      //
    // ------------------------------------------------------------------ //

    @Test
    @DisplayName("4. ChainReferenceReader sul file a due modelli: modello 2 letto, modello 3 rifiutato col numero dei modelli")
    void readerWithTwoModels() throws Exception {
        assertEquals(1, ChainReferenceReader.read(file(REF), "A").modelNumber());
        assertEquals(2, ChainReferenceReader.read(file(REF), "A", 2).modelNumber());
        assertEquals(48, ChainReferenceReader.read(file(REF), "A", 2).length());

        IllegalArgumentException e = assertThrows(
            IllegalArgumentException.class,
            () -> ChainReferenceReader.read(file(REF), "A", 3)
        );
        assertTrue(e.getMessage().contains("Model 3 not available"), e.getMessage());
        assertTrue(e.getMessage().contains("the structure has 2 model(s)"), e.getMessage());
    }
}
