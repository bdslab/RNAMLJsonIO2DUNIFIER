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

import it.unicam.cs.bdslab.rna2dunifier.models.BasePairInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.X3dnaParser;
import java.io.InputStream;
import java.util.List;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for {@link RnaModelEnricher}, covering WP5 tasks #1/#9 (provenance, tool version,
 * execution date) plus the base‑pair conversion that every later task builds on. The x3dna
 * sample file used here ({@code 1YMO_A_dssr.json}) has a real {@code "program"} field and
 * per‑pair {@code "name"} labels, so those do not need a synthetic structure.
 */
@DisplayName("RnaModelEnricher")
class RnaModelEnricherTest {

    private ExtendedRNASecondaryStructure parseX3dnaSample() throws Exception {
        try (
            InputStream is = getClass()
                .getClassLoader()
                .getResourceAsStream("rna-output/x3dna-dssr/1YMO_A_dssr.json")
        ) {
            assertNotNull(is, "x3dna sample resource not found");
            return new X3dnaParser().parse(is);
        }
    }

    @Test
    @DisplayName("toolName comes from ToolType, executionDate is generated when not provided")
    void syntheticStructureGetsToolNameAndGeneratedDate() {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GC")
            .addPair(new Pair(0, 1, "G", "C", BondType.LEONTIS_WESTHOF_cWW))
            .build();

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW);

        assertEquals(1, enriched.getBasePairInteractions().size());
        BasePairInteraction bp = enriched.getBasePairInteractions().get(0);
        assertEquals("RNAVIEW", bp.getProvenance().getToolName());
        assertNull(bp.getProvenance().getToolVersion());
        assertNotNull(bp.getProvenance().getExecutionDate());
        assertEquals("base-pair", bp.getProvenance().getAnnotationType());
    }

    @Test
    @DisplayName("explicit executionDate overload records exactly the given timestamp")
    void explicitExecutionDateIsUsedVerbatim() {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GC")
            .addPair(new Pair(0, 1, "G", "C", BondType.LEONTIS_WESTHOF_cWW))
            .build();

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-04T00:00:00Z");

        assertEquals("2026-09-04T00:00:00Z", enriched.getBasePairInteractions().get(0).getProvenance().getExecutionDate());
    }

    @Test
    @DisplayName("x3dna toolVersion is read from the structure's 'Tool Version' header entry")
    void x3dnaToolVersionPropagated() throws Exception {
        ExtendedRNASecondaryStructure structure = parseX3dnaSample();
        assertEquals("DSSR v2.8.1-2026mar12 by xiangjun@x3dna.org", structure.getHeaderInfo().get("Tool Version"));

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA, "2026-09-04T00:00:00Z");

        assertFalse(enriched.getBasePairInteractions().isEmpty());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertEquals("X3DNA", bp.getProvenance().getToolName());
            assertEquals("DSSR v2.8.1-2026mar12 by xiangjun@x3dna.org", bp.getProvenance().getToolVersion());
        }
    }

    @Test
    @DisplayName("x3dna originalLabel is propagated from the pair's raw 'name' field")
    void x3dnaOriginalLabelPropagated() throws Exception {
        ExtendedRNASecondaryStructure structure = parseX3dnaSample();

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA);

        List<BasePairInteraction> wc = enriched
            .getBasePairInteractions()
            .stream()
            .filter(bp -> bp.getNormalizedFamily() == BondType.LEONTIS_WESTHOF_cWW)
            .toList();
        assertFalse(wc.isEmpty());
        assertTrue(wc.stream().allMatch(bp -> "WC".equals(bp.getOriginalLabel())));
    }

    @Test
    @DisplayName("cisTransOrientation is derived from the normalized Leontis-Westhof family")
    void cisTransOrientationDerived() throws Exception {
        ExtendedRNASecondaryStructure structure = parseX3dnaSample();

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA);

        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            if (bp.getNormalizedFamily().isCis()) {
                assertEquals("cis", bp.getCisTransOrientation());
            } else if (bp.getNormalizedFamily().isTrans()) {
                assertEquals("trans", bp.getCisTransOrientation());
            } else {
                assertNull(bp.getCisTransOrientation());
            }
        }
    }

    @Test
    @DisplayName("getSource() returns the original structure unchanged")
    void sourceStructureIsPreserved() throws Exception {
        ExtendedRNASecondaryStructure structure = parseX3dnaSample();
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA);

        assertSame(structure, enriched.getSource());
    }

    @Test
    @DisplayName("Stacking and base-triple lists stay empty until their own WP5 tasks (#2, #8)")
    void stackingAndTripleListsEmptyForNow() throws Exception {
        ExtendedRNASecondaryStructure structure = parseX3dnaSample();
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA);

        assertTrue(enriched.getStackingInteractions().isEmpty());
        assertTrue(enriched.getBaseTripleInteractions().isEmpty());
    }
}
