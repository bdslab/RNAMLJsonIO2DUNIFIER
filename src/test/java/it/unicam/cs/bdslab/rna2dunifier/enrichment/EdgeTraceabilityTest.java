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

import it.unicam.cs.bdslab.rna2dunifier.models.BasePairInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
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
import java.util.List;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for WP4 task #10: {@link BasePairInteraction#getFirstEdge()}/
 * {@link BasePairInteraction#getSecondEdge()}, and the underlying per‑listener fixes that
 * populate them.
 *
 * <p>The bug: {@link BondType#fromString} canonicalises a pair's raw edge order (e.g.
 * {@code "SW"} → {@code "WS"}) to resolve the symmetric 12‑family classification, which
 * silently discards which residue actually had which edge for any non‑canonical‑order input.
 * Every case below uses a genuine non‑canonical‑order value found in the real test samples
 * (not invented), confirming the fix end‑to‑end through the real parser + enricher pipeline —
 * and, in several cases, the very same real interaction (e.g. 1YMO's residues 5/35) is
 * confirmed consistently across more than one tool.
 */
@DisplayName("firstEdge/secondEdge traceability (WP4 task #10)")
class EdgeTraceabilityTest {

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private EnrichedRNASecondaryStructure parseAndEnrich(RnaStructureParser parser, ToolType toolType, String path) throws Exception {
        ExtendedRNASecondaryStructure structure = parser.parse(resource(path));
        return RnaModelEnricher.enrich(structure, toolType, "2026-09-12T00:00:00Z");
    }

    /**
     * Finds the enriched counterpart of the raw {@link Pair} at the given zero-based positions.
     * {@code BasePairInteraction} doesn't expose zero-based positions directly (only
     * {@code ResidueId}), so this locates the source {@link Pair} first and relies on
     * {@code RnaModelEnricher} building {@code basePairInteractions} by iterating
     * {@code structure.getPairs()} in order (skipping only STACKING ones) to find the matching
     * index — valid here since none of the pairs used in this test are stacking.
     */
    private BasePairInteraction findInteractionForPair(
        ExtendedRNASecondaryStructure structure,
        EnrichedRNASecondaryStructure enriched,
        int pos1,
        int pos2
    ) {
        int index = structure.getPairs().indexOf(structure.getPairs().stream().filter(p -> samePositions(p, pos1, pos2)).findFirst().orElse(null));
        assertTrue(index >= 0, "Expected a pair at positions (" + pos1 + "," + pos2 + ")");
        // basePairInteractions is built by iterating structure.getPairs() in order, skipping
        // only STACKING ones; since none of the pairs used in this test are stacking, indices
        // line up directly.
        return enriched.getBasePairInteractions().get(index);
    }

    private boolean samePositions(Pair p, int pos1, int pos2) {
        return (p.getPos1() == pos1 && p.getPos2() == pos2) || (p.getPos1() == pos2 && p.getPos2() == pos1);
    }

    @Test
    @DisplayName("RNAview 1YMO_A – real non-canonical 'S/H cis' (residues 5,35) preserves S->first, H->second")
    void rnaviewNonCanonicalOrder() throws Exception {
        ExtendedRNASecondaryStructure structure = new RnaviewParser().parse(resource("rna-output/rnaview/1YMO_A.pdb.out"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-12T00:00:00Z");

        // Line "5_35, A: 5 U-A 35 A: S/H cis n/a" -> zero-based pair (4,34).
        BasePairInteraction bp = findInteractionForPair(structure, enriched, 4, 34);
        assertEquals(BondType.LEONTIS_WESTHOF_cHS, bp.getNormalizedFamily(), "family should still canonicalise to cHS");
        assertEquals("S", bp.getFirstEdge(), "raw firstEdge should stay 'S', not reordered to 'H'");
        assertEquals("H", bp.getSecondEdge());
    }

    @Test
    @DisplayName("RNAview 1YMO_A – implicit canonical '+/+ cis' resolves both raw edges to W")
    void rnaviewImplicitCanonicalPair() throws Exception {
        ExtendedRNASecondaryStructure structure = new RnaviewParser().parse(resource("rna-output/rnaview/1YMO_A.pdb.out"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-12T00:00:00Z");

        // Line "1_29, A: 1 G-C 29 A: +/+ cis XIX" -> zero-based pair (0,28).
        BasePairInteraction bp = findInteractionForPair(structure, enriched, 0, 28);
        assertEquals(BondType.LEONTIS_WESTHOF_cWW, bp.getNormalizedFamily());
        assertEquals("W", bp.getFirstEdge());
        assertEquals("W", bp.getSecondEdge());
    }

    @Test
    @DisplayName("mc-annotate 4PLX_B – real non-canonical 'Hw/Wh cis' (B3-B53) preserves H->first, W->second")
    void mcAnnotateNonCanonicalOrder() throws Exception {
        // Line "B3-B53 : A-U Hw/Wh pairing antiparallel cis one_hbond 52".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/4PLX_B.txt");

        BasePairInteraction bp = enriched
            .getBasePairInteractions()
            .stream()
            .filter(
                b ->
                    "B".equals(b.getFirstResidue().getAuthAsymId()) &&
                    Integer.valueOf(3).equals(b.getFirstResidue().getAuthSeqId()) &&
                    Integer.valueOf(53).equals(b.getSecondResidue().getAuthSeqId())
            )
            .findFirst()
            .orElse(null);
        assertNotNull(bp, "Expected the B3-B53 pair");
        assertEquals(BondType.LEONTIS_WESTHOF_cWH, bp.getNormalizedFamily(), "family should still canonicalise to cWH");
        assertEquals("H", bp.getFirstEdge(), "raw firstEdge should stay 'H', not reordered to 'W'");
        assertEquals("W", bp.getSecondEdge());
    }

    @Test
    @DisplayName("mc-annotate 2K95_A – non-standard edge token 'Bs/Bh' yields null edges, not an invented letter")
    void mcAnnotateUnrecognisedEdgeToken() throws Exception {
        // Line "A97-A171 : U-A Bs/Bh O2'/Hh pairing parallel cis" - first BOND token is "Bs/Bh"
        // ('B' for "Bifurcated", not a Leontis-Westhof W/H/S edge).
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/2K95_A.txt");

        BasePairInteraction bp = enriched
            .getBasePairInteractions()
            .stream()
            .filter(
                b ->
                    "A".equals(b.getFirstResidue().getAuthAsymId()) &&
                    Integer.valueOf(97).equals(b.getFirstResidue().getAuthSeqId()) &&
                    Integer.valueOf(171).equals(b.getSecondResidue().getAuthSeqId())
            )
            .findFirst()
            .orElse(null);
        assertNotNull(bp, "Expected the A97-A171 pair");
        assertNull(bp.getFirstEdge(), "‘B’ is not a recognised LW edge letter, must not be invented");
        assertNull(bp.getSecondEdge());
    }

    @Test
    @DisplayName("bpnet 2K95_A – real non-canonical 'S:WC' (authSeqId 116,173) preserves S->first, W->second")
    void bpnetNonCanonicalOrder() throws Exception {
        // Line "24 116 C ? A 37 173 A ? A S:WC BP 1.56".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new BpnetParser(), ToolType.BPNET, "rna-output/bpnet/2K95_A.2K95_A.out");

        BasePairInteraction bp = enriched
            .getBasePairInteractions()
            .stream()
            .filter(
                b ->
                    Integer.valueOf(116).equals(b.getFirstResidue().getAuthSeqId()) &&
                    Integer.valueOf(173).equals(b.getSecondResidue().getAuthSeqId())
            )
            .findFirst()
            .orElse(null);
        assertNotNull(bp, "Expected the authSeqId 116-173 pair");
        assertEquals(BondType.LEONTIS_WESTHOF_cWS, bp.getNormalizedFamily(), "family should still canonicalise to cWS");
        assertEquals("S", bp.getFirstEdge(), "raw firstEdge should stay 'S', not reordered to 'W'");
        assertEquals("W", bp.getSecondEdge());
    }

    @Test
    @DisplayName("x3dna 1YMO_A_dssr.json – real non-canonical 'cSH' (residues 5,35) preserves S->first, H->second")
    void x3dnaNonCanonicalOrder() throws Exception {
        // pair index 6: nt1="A.U5", nt2="A.A35", LW="cSH" -> the same real interaction as the
        // RNAview and Barnaba cases below, confirmed consistently across three tools.
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new X3dnaParser(), ToolType.X3DNA, "rna-output/x3dna-dssr/1YMO_A_dssr.json");

        BasePairInteraction bp = enriched
            .getBasePairInteractions()
            .stream()
            .filter(
                b ->
                    Integer.valueOf(5).equals(b.getFirstResidue().getAuthSeqId()) &&
                    Integer.valueOf(35).equals(b.getSecondResidue().getAuthSeqId())
            )
            .findFirst()
            .orElse(null);
        assertNotNull(bp, "Expected the authSeqId 5-35 pair");
        assertEquals(BondType.LEONTIS_WESTHOF_cHS, bp.getNormalizedFamily(), "family should still canonicalise to cHS");
        assertEquals("S", bp.getFirstEdge(), "raw firstEdge should stay 'S', not reordered to 'H'");
        assertEquals("H", bp.getSecondEdge());
    }

    @Test
    @DisplayName("FR3D 2K95_A – real non-canonical 'cSW' (seq_id 116,173) preserves S->first, W->second")
    void fr3dNonCanonicalOrder() throws Exception {
        // annotation: seq_id1=116 (nt1="C"), seq_id2=173 (nt2="A"), bp="cSW".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new Fr3dParser(), ToolType.FR3D, "rna-output/fr3d/2K95_A_A_basepair.json");

        BasePairInteraction bp = enriched
            .getBasePairInteractions()
            .stream()
            .filter(b -> bp2SW(b))
            .findFirst()
            .orElse(null);
        assertNotNull(bp, "Expected the cSW pair");
        assertEquals(BondType.LEONTIS_WESTHOF_cWS, bp.getNormalizedFamily(), "family should still canonicalise to cWS");
        assertEquals("S", bp.getFirstEdge(), "raw firstEdge should stay 'S', not reordered to 'W'");
        assertEquals("W", bp.getSecondEdge());
    }

    private boolean bp2SW(BasePairInteraction b) {
        return (
            b.getNormalizedFamily() == BondType.LEONTIS_WESTHOF_cWS &&
            "S".equals(b.getFirstEdge()) &&
            "W".equals(b.getSecondEdge())
        );
    }

    @Test
    @DisplayName("RNApolis 1YMO_A – real non-canonical 'cSH' interaction row preserves S->open, H->close")
    void rnapolisNonCanonicalOrder() throws Exception {
        // Row 5 ("cSH ....(.()..................()......)............"): brackets at index
        // 26 (open) and 27 (close) are directly matched, zero-based pair (26,27).
        ExtendedRNASecondaryStructure structure = new RnapolisParser().parse(resource("rna-output/rnapolis/1YMO_A.3db"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAPOLIS, "2026-09-12T00:00:00Z");

        BasePairInteraction bp = findInteractionForPair(structure, enriched, 26, 27);
        assertEquals(BondType.LEONTIS_WESTHOF_cHS, bp.getNormalizedFamily(), "family should still canonicalise to cHS");
        assertEquals("S", bp.getFirstEdge(), "raw firstEdge should stay 'S', not reordered to 'H'");
        assertEquals("H", bp.getSecondEdge());
    }

    @Test
    @DisplayName("Barnaba 1YMO_A – real non-canonical 'SHc' (residues 5,35) preserves S->first, H->second")
    void barnabaNonCanonicalOrder() throws Exception {
        // Line "U_5_0      A_35_0      SHc" -> zero-based pair (4,34), same real interaction
        // as the RNAview and x3dna cases above.
        ExtendedRNASecondaryStructure structure = new BarnabaParser().parse(resource("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.BARNABA, "2026-09-12T00:00:00Z");

        BasePairInteraction bp = findInteractionForPair(structure, enriched, 4, 34);
        assertEquals(BondType.LEONTIS_WESTHOF_cHS, bp.getNormalizedFamily(), "family should still canonicalise to cHS");
        assertEquals("S", bp.getFirstEdge(), "raw firstEdge should stay 'S', not reordered to 'H'");
        assertEquals("H", bp.getSecondEdge());
    }

    @Test
    @DisplayName("Barnaba 'WCc'/'GUc' canonical shorthands resolve both raw edges to W")
    void barnabaCanonicalShorthandsResolveToW() throws Exception {
        ExtendedRNASecondaryStructure structure = new BarnabaParser().parse(resource("rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out"));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.BARNABA, "2026-09-12T00:00:00Z");

        List<BasePairInteraction> canonical = enriched
            .getBasePairInteractions()
            .stream()
            .filter(b -> b.getNormalizedFamily() == BondType.LEONTIS_WESTHOF_cWW)
            .toList();
        assertFalse(canonical.isEmpty(), "Expected at least one cWW pair from a 'WCc'/'GUc' shorthand");
        assertTrue(canonical.stream().allMatch(b -> "W".equals(b.getFirstEdge()) && "W".equals(b.getSecondEdge())));
    }

    @Test
    @DisplayName("StackingInteraction has no edge concept: BasePairInteraction is the only type with firstEdge/secondEdge")
    void stackingHasNoEdgeFields() throws Exception {
        // Not a compile-time assertion (StackingInteraction genuinely has no such getters) -
        // this documents the design decision for anyone reading the test suite.
        assertFalse(
            java.util.Arrays
                .stream(it.unicam.cs.bdslab.rna2dunifier.models.StackingInteraction.class.getMethods())
                .anyMatch(m -> m.getName().equals("getFirstEdge") || m.getName().equals("getSecondEdge"))
        );
    }
}
