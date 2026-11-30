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

package it.unicam.cs.bdslab.rna2dunifier.enrichment;

import static org.junit.jupiter.api.Assertions.*;

import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.BarnabaParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.BpnetParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.Fr3dParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.McAnnotateParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.RnapolisParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.RnaviewParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.X3dnaParser;
import java.io.InputStream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for WP4 task #9: {@link it.unicam.cs.bdslab.rna2dunifier.models.ResidueId#getModelId()}.
 *
 * <p>None of the seven supported tools expose a dedicated NMR model‑number field (WP5 task #7).
 * Per the relator's 2026‑09‑07 decision, {@code RnaModelEnricher} now defaults this field to
 * model {@code 1} unconditionally whenever a listener left it unset — which, with today's
 * tools, is always. This is verified here across a real sample per tool (and, for x3dna, both
 * its "full" and "pair‑only" JSON variants).
 *
 * <p>This default is applied only by {@code RnaModelEnricher}; a raw {@link ResidueId} built
 * directly (e.g. by a listener) is unaffected and can still be {@code null} — see
 * {@code ResidueIdTest#unsetFieldsDefaultToNull} for that distinction.
 */
@DisplayName("modelId defaults to 1 (WP4 task #9)")
class ModelIdTest {

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private void assertModelIdDefaultsToOne(RnaStructureParser parser, ToolType toolType, String resourcePath) throws Exception {
        ExtendedRNASecondaryStructure structure = parser.parse(resource(resourcePath));
        assertFalse(structure.getPairs().isEmpty(), "Expected at least one pair in " + resourcePath);

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, toolType, "2026-09-12T00:00:00Z");
        assertFalse(enriched.getBasePairInteractions().isEmpty());
        enriched
            .getBasePairInteractions()
            .forEach(bp -> {
                assertEquals(1, bp.getFirstResidue().getModelId(), resourcePath + ": firstResidue.modelId should default to 1");
                assertEquals(1, bp.getSecondResidue().getModelId(), resourcePath + ": secondResidue.modelId should default to 1");
            });
    }

    @Test
    @DisplayName("RNAview – modelId defaults to 1")
    void rnaviewModelIdDefaultsToOne() throws Exception {
        assertModelIdDefaultsToOne(new RnaviewParser(), ToolType.RNAVIEW, "rna-output/rnaview/1YMO_A.pdb.out");
    }

    @Test
    @DisplayName("mc-annotate – modelId defaults to 1")
    void mcAnnotateModelIdDefaultsToOne() throws Exception {
        assertModelIdDefaultsToOne(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/1YMO_A.txt");
    }

    @Test
    @DisplayName("bpnet – modelId defaults to 1")
    void bpnetModelIdDefaultsToOne() throws Exception {
        assertModelIdDefaultsToOne(new BpnetParser(), ToolType.BPNET, "rna-output/bpnet/1YMO_A.1YMO_A.out");
    }

    @Test
    @DisplayName("FR3D – modelId defaults to 1")
    void fr3dModelIdDefaultsToOne() throws Exception {
        assertModelIdDefaultsToOne(new Fr3dParser(), ToolType.FR3D, "rna-output/fr3d/1YMO_A_A_basepair.json");
    }

    @Test
    @DisplayName("Barnaba – modelId defaults to 1")
    void barnabaModelIdDefaultsToOne() throws Exception {
        assertModelIdDefaultsToOne(new BarnabaParser(), ToolType.BARNABA, "rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out");
    }

    @Test
    @DisplayName("RNApolis – modelId defaults to 1")
    void rnapolisModelIdDefaultsToOne() throws Exception {
        assertModelIdDefaultsToOne(new RnapolisParser(), ToolType.RNAPOLIS, "rna-output/rnapolis/4PLX_A.3db");
    }

    @Test
    @DisplayName("x3dna – modelId defaults to 1 (pair-only JSON variant)")
    void x3dnaPairOnlyModelIdDefaultsToOne() throws Exception {
        assertModelIdDefaultsToOne(new X3dnaParser(), ToolType.X3DNA, "rna-output/x3dna-dssr/1YMO_A_dssr.json");
    }

    @Test
    @DisplayName("x3dna – modelId defaults to 1 even in the 'full' JSON variant with the 'm1_chain_A' key")
    void x3dnaFullJsonModelIdDefaultsToOne() throws Exception {
        // The "m1_" prefix on the "chains" object key is still deliberately not parsed (WP5
        // task #7 decision, reconfirmed): it is a compound key, not a dedicated field, and no
        // multi-model sample exists to verify extraction against. The default-1 value here
        // comes entirely from RnaModelEnricher's WP4 task #9 fallback, not from that key.
        assertModelIdDefaultsToOne(new X3dnaParser(), ToolType.X3DNA, "rna-output/x3dna-dssr/1YMO_A.json");
    }
}
