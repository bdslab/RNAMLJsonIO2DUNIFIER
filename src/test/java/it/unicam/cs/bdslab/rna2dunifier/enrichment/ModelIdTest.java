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

package it.unicam.cs.bdslab.rna2dunifier.enrichment;

import static org.junit.jupiter.api.Assertions.*;

import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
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
 * Test for WP5 task #7: {@link it.unicam.cs.bdslab.rna2dunifier.models.ResidueId#getModelId()}.
 *
 * <p>None of the seven supported tools expose a dedicated NMR model‑number field, verified here
 * across a real sample file per tool (and, for x3dna, both its "full" and "pair‑only" JSON
 * variants — the full variant has the closest thing to a model indicator, the {@code "m1_"}
 * prefix on {@code chains} object keys, deliberately not parsed into this field since it is a
 * compound key rather than a dedicated field, and every sample is single‑model anyway). The
 * field itself already exists on {@code ResidueId} (added in WP5 task #1's scaffolding, ready
 * for WP3's future mmCIF‑based enrichment) — this class only confirms no listener invents a
 * value for it.
 */
@DisplayName("modelId (WP5 task #7)")
class ModelIdTest {

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private void assertModelIdAlwaysNull(RnaStructureParser parser, ToolType toolType, String resourcePath) throws Exception {
        ExtendedRNASecondaryStructure structure = parser.parse(resource(resourcePath));
        assertFalse(structure.getPairs().isEmpty(), "Expected at least one pair in " + resourcePath);

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, toolType, "2026-09-05T00:00:00Z");
        assertFalse(enriched.getBasePairInteractions().isEmpty());
        enriched
            .getBasePairInteractions()
            .forEach(bp -> {
                assertNull(bp.getFirstResidue().getModelId(), resourcePath + ": firstResidue.modelId should be null");
                assertNull(bp.getSecondResidue().getModelId(), resourcePath + ": secondResidue.modelId should be null");
            });
    }

    @Test
    @DisplayName("RNAview – modelId stays null")
    void rnaviewModelIdNull() throws Exception {
        assertModelIdAlwaysNull(new RnaviewParser(), ToolType.RNAVIEW, "rna-output/rnaview/1YMO_A.pdb.out");
    }

    @Test
    @DisplayName("mc-annotate – modelId stays null")
    void mcAnnotateModelIdNull() throws Exception {
        assertModelIdAlwaysNull(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/1YMO_A.txt");
    }

    @Test
    @DisplayName("bpnet – modelId stays null")
    void bpnetModelIdNull() throws Exception {
        assertModelIdAlwaysNull(new BpnetParser(), ToolType.BPNET, "rna-output/bpnet/1YMO_A.1YMO_A.out");
    }

    @Test
    @DisplayName("FR3D – modelId stays null")
    void fr3dModelIdNull() throws Exception {
        assertModelIdAlwaysNull(new Fr3dParser(), ToolType.FR3D, "rna-output/fr3d/1YMO_A_A_basepair.json");
    }

    @Test
    @DisplayName("Barnaba – modelId stays null")
    void barnabaModelIdNull() throws Exception {
        assertModelIdAlwaysNull(new BarnabaParser(), ToolType.BARNABA, "rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out");
    }

    @Test
    @DisplayName("RNApolis – modelId stays null")
    void rnapolisModelIdNull() throws Exception {
        assertModelIdAlwaysNull(new RnapolisParser(), ToolType.RNAPOLIS, "rna-output/rnapolis/4PLX_A.3db");
    }

    @Test
    @DisplayName("x3dna – modelId stays null (pair-only JSON variant)")
    void x3dnaPairOnlyModelIdNull() throws Exception {
        assertModelIdAlwaysNull(new X3dnaParser(), ToolType.X3DNA, "rna-output/x3dna-dssr/1YMO_A_dssr.json");
    }

    @Test
    @DisplayName("x3dna – modelId stays null even in the 'full' JSON variant with the 'm1_chain_A' key")
    void x3dnaFullJsonModelIdNull() throws Exception {
        // This is the borderline case discussed and decided with the user: DSSR's own "chains"
        // object key is prefixed "m1_" (DSSR's convention for "model 1"), but there is no
        // dedicated model-number field, every available sample is single-model ("m1_" only, no
        // m2/m3 to verify extraction against), and parsing it out of a compound key is the same
        // kind of indirect derivation already rejected for RNAview's PDB-ID file path.
        assertModelIdAlwaysNull(new X3dnaParser(), ToolType.X3DNA, "rna-output/x3dna-dssr/1YMO_A.json");
    }
}
