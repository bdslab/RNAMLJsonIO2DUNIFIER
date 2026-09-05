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
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.models.StackingInteraction;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.BarnabaParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.BpnetParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.McAnnotateParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.RnapolisParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.RnaviewParser;
import java.io.InputStream;
import java.util.List;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for WP5 task #4: the intra/inter‑chain flag computed by
 * {@link BasePairInteraction#isInterChain()} and {@link StackingInteraction#isInterChain()}.
 *
 * <p>{@code isInterChain()} itself was already implemented in WP5 task #1's scaffolding (it has
 * to exist as part of the class body), so this class focuses on exercising it against real
 * chain data now populated by WP5 task #3 (RNAview, mc-annotate, bpnet, x3dna), plus the three
 * cases the flag must distinguish: same chain ({@code false}), different chains ({@code true}),
 * and missing chain information on one or both sides ({@code null}).
 *
 * <p>None of the seven tools' test resources contain a genuine inter‑chain interaction within a
 * single file (every sample is a single‑chain extract) — see 1YMO_A/2K95_A/2M8K_A (chain "A")
 * and the 4PLX_A/4PLX_B/4PLX_C samples (chains "A"/"B"/"C" respectively, but each file only
 * reports pairs within its own chain). So the {@code true} cases here combine two
 * <strong>separately, really parsed</strong> {@link ResidueId} objects from two different
 * single‑chain files into one interaction — the chain values themselves are genuine
 * tool‑reported data, only their pairing together is synthetic.
 */
@DisplayName("isInterChain() (WP5 task #4)")
class InterChainFlagTest {

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private ResidueId firstResidue1(ExtendedRNASecondaryStructure structure) {
        Pair pair = structure.getPairs().stream().findFirst().orElseThrow();
        ResidueId residue = pair.getResidue1();
        assertNotNull(residue, "Expected the first pair's residue1 to be populated");
        return residue;
    }

    // ------------------------------------------------------------------
    // Same chain -> false (real single-chain files, one full enrich() pass each)
    // ------------------------------------------------------------------

    @Test
    @DisplayName("RNAview 1YMO_A (single chain 'A') – every BasePairInteraction is intra-chain")
    void rnaviewSingleChain_allIntraChain() throws Exception {
        ExtendedRNASecondaryStructure structure = new RnaviewParser().parse(resource("rna-output/rnaview/1YMO_A.pdb.out"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-05T00:00:00Z");

        assertFalse(enriched.getBasePairInteractions().isEmpty());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertEquals(Boolean.FALSE, bp.isInterChain(), "Expected intra-chain for " + bp.getFirstResidue() + "/" + bp.getSecondResidue());
        }
    }

    @Test
    @DisplayName("mc-annotate 4PLX_A (single chain 'A') – every BasePairInteraction is intra-chain")
    void mcAnnotateSingleChain_allIntraChain() throws Exception {
        ExtendedRNASecondaryStructure structure = new McAnnotateParser().parse(resource("rna-output/mc-annotate/txt/4PLX_A.txt"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.MCANNOTATE, "2026-09-05T00:00:00Z");

        assertFalse(enriched.getBasePairInteractions().isEmpty());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertEquals(Boolean.FALSE, bp.isInterChain());
        }
    }

    @Test
    @DisplayName("bpnet 4PLX_A (single chain 'A') – every BasePairInteraction is intra-chain")
    void bpnetSingleChain_allIntraChain() throws Exception {
        ExtendedRNASecondaryStructure structure = new BpnetParser().parse(resource("rna-output/bpnet/4PLX_A.4PLX_A.out"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.BPNET, "2026-09-05T00:00:00Z");

        assertFalse(enriched.getBasePairInteractions().isEmpty());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertEquals(Boolean.FALSE, bp.isInterChain());
        }
    }

    @Test
    @DisplayName("FR3D 1YMO_A (chain from headerInfo merge, not per-residue) – every BasePairInteraction is intra-chain")
    void fr3dSingleChain_allIntraChain() throws Exception {
        ExtendedRNASecondaryStructure structure = new it.unicam.cs.bdslab.rna2dunifier.parser.impl.Fr3dParser().parse(
            resource("rna-output/fr3d/1YMO_A_A_basepair.json")
        );
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.FR3D, "2026-09-05T00:00:00Z");

        assertFalse(enriched.getBasePairInteractions().isEmpty());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertEquals(Boolean.FALSE, bp.isInterChain());
        }
    }

    // ------------------------------------------------------------------
    // No chain info at all -> null (real Barnaba/RNApolis files: authAsymId never populated)
    // ------------------------------------------------------------------

    @Test
    @DisplayName("Barnaba (no chain token in the format) – isInterChain() is null for every pair")
    void barnabaNeverReportsChain_allNull() throws Exception {
        ExtendedRNASecondaryStructure structure = new BarnabaParser().parse(resource("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.BARNABA, "2026-09-05T00:00:00Z");

        assertFalse(enriched.getBasePairInteractions().isEmpty());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertNull(bp.isInterChain());
        }
    }

    @Test
    @DisplayName("RNApolis (chain implicit in per-strand grouping, no per-residue token) – isInterChain() is null")
    void rnapolisNeverReportsChain_allNull() throws Exception {
        ExtendedRNASecondaryStructure structure = new RnapolisParser().parse(resource("rna-output/rnapolis/4PLX_A.3db"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAPOLIS, "2026-09-05T00:00:00Z");

        assertFalse(enriched.getBasePairInteractions().isEmpty());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertNull(bp.isInterChain());
        }
    }

    // ------------------------------------------------------------------
    // Different chains -> true (real per-residue chain values from two distinct single-chain
    // files, combined into one interaction since no real file has a genuine inter-chain pair)
    // ------------------------------------------------------------------

    @Test
    @DisplayName("bpnet 4PLX_A (chain 'A') + bpnet 4PLX_B (chain 'B') combined -> BasePairInteraction is inter-chain")
    void bpnetCrossFile_differentRealChains_isInterChainTrue() throws Exception {
        ResidueId chainA = firstResidue1(new BpnetParser().parse(resource("rna-output/bpnet/4PLX_A.4PLX_A.out")));
        ResidueId chainB = firstResidue1(new BpnetParser().parse(resource("rna-output/bpnet/4PLX_B.4PLX_B.out")));
        assertEquals("A", chainA.getAuthAsymId());
        assertEquals("B", chainB.getAuthAsymId());

        BasePairInteraction bp = new BasePairInteraction.Builder().setFirstResidue(chainA).setSecondResidue(chainB).build();

        assertEquals(Boolean.TRUE, bp.isInterChain());
    }

    @Test
    @DisplayName("mc-annotate 4PLX_A (chain 'A') + mc-annotate 4PLX_B (chain 'B') combined -> StackingInteraction is inter-chain")
    void mcAnnotateCrossFile_differentRealChains_stackingIsInterChainTrue() throws Exception {
        ResidueId chainA = firstResidue1(new McAnnotateParser().parse(resource("rna-output/mc-annotate/txt/4PLX_A.txt")));
        ResidueId chainB = firstResidue1(new McAnnotateParser().parse(resource("rna-output/mc-annotate/txt/4PLX_B.txt")));
        assertEquals("A", chainA.getAuthAsymId());
        assertEquals("B", chainB.getAuthAsymId());

        StackingInteraction stacking = new StackingInteraction.Builder().setFirstResidue(chainA).setSecondResidue(chainB).build();

        assertEquals(Boolean.TRUE, stacking.isInterChain());
    }

    @Test
    @DisplayName("FR3D 4PLX_A (chain 'A', from headerInfo) + FR3D 4PLX_B (chain 'B') combined -> inter-chain")
    void fr3dCrossFile_differentRealChains_isInterChainTrue() throws Exception {
        ExtendedRNASecondaryStructure a = new it.unicam.cs.bdslab.rna2dunifier.parser.impl.Fr3dParser().parse(
            resource("rna-output/fr3d/4PLX_A_A_basepair.json")
        );
        ExtendedRNASecondaryStructure b = new it.unicam.cs.bdslab.rna2dunifier.parser.impl.Fr3dParser().parse(
            resource("rna-output/fr3d/4PLX_B_B_basepair.json")
        );
        // FR3D never sets Pair.getResidue1() (task #3 leaves it structure-level only), so go
        // through the enricher to get the headerInfo-merged ResidueId, exercising that code path.
        List<BasePairInteraction> enrichedA = RnaModelEnricher.enrich(a, ToolType.FR3D, "2026-09-05T00:00:00Z").getBasePairInteractions();
        List<BasePairInteraction> enrichedB = RnaModelEnricher.enrich(b, ToolType.FR3D, "2026-09-05T00:00:00Z").getBasePairInteractions();
        ResidueId chainA = enrichedA.get(0).getFirstResidue();
        ResidueId chainB = enrichedB.get(0).getFirstResidue();
        assertEquals("A", chainA.getAuthAsymId());
        assertEquals("B", chainB.getAuthAsymId());

        BasePairInteraction crossChain = new BasePairInteraction.Builder().setFirstResidue(chainA).setSecondResidue(chainB).build();

        assertEquals(Boolean.TRUE, crossChain.isInterChain());
    }

    // ------------------------------------------------------------------
    // One side has chain info, the other does not -> null (real Barnaba/RNAview residues combined)
    // ------------------------------------------------------------------

    @Test
    @DisplayName("Barnaba residue (no chain) + RNAview residue (chain 'A') combined -> null, not false")
    void oneSideMissingChain_isNullNotFalse() throws Exception {
        // Barnaba's Pair.getResidue1() is entirely null (the listener never builds a ResidueId
        // for it, per WP5 task #3), so go through the enricher to get the real shape this case
        // takes in production: a non-null ResidueId whose authAsymId field is null.
        ExtendedRNASecondaryStructure barnaba = new BarnabaParser().parse(
            resource("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out")
        );
        ResidueId noChain = RnaModelEnricher
            .enrich(barnaba, ToolType.BARNABA, "2026-09-05T00:00:00Z")
            .getBasePairInteractions()
            .get(0)
            .getFirstResidue();
        ResidueId withChain = firstResidue1(new RnaviewParser().parse(resource("rna-output/rnaview/1YMO_A.pdb.out")));
        assertNotNull(noChain);
        assertNull(noChain.getAuthAsymId());
        assertEquals("A", withChain.getAuthAsymId());

        BasePairInteraction bp = new BasePairInteraction.Builder().setFirstResidue(noChain).setSecondResidue(withChain).build();
        BasePairInteraction bpReversed = new BasePairInteraction.Builder().setFirstResidue(withChain).setSecondResidue(noChain).build();

        assertNull(bp.isInterChain());
        assertNull(bpReversed.isInterChain());
    }
}
