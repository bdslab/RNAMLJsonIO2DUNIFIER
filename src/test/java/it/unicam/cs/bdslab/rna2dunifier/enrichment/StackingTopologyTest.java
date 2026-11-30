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
import it.unicam.cs.bdslab.rna2dunifier.models.StackingInteraction;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.McAnnotateParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.RnaviewParser;
import java.io.InputStream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for WP4 task #13: {@link StackingInteraction#getTopology()}.
 *
 * <p>mc‑annotate is the only one of the seven tools that reports a per‑stack topology, using
 * RNAPDBee's own terminology ({@code "upward"}/{@code "downward"}/{@code "outward"}/
 * {@code "inward"}) via its grammar's {@code DIRECTION} token — mandatory on every stacking
 * line (both {@code adjacentLine} and {@code nonAdjacentLine}), previously always discarded.
 *
 * <p>Confirmed by direct inspection of every other tool's real sample data: RNAview's
 * "stacked" annotation carries no topology at all (just the literal keyword); Barnaba reports
 * stacking via directional‑looking codes ({@code ">>"}, {@code "<<"}, {@code "<>"}, {@code "><"})
 * that are a distinct, non‑RNAPDBee vocabulary and explicitly out of scope per the relator's own
 * tool selection for this task (mc‑annotate only); bpnet, x3dna‑DSSR (pairs‑only sample),
 * RNApolis, and FR3D do not report stacking interactions with any directional/topological
 * qualifier in the available samples. So {@code getTopology()} stays {@code null} for all
 * non‑mc‑annotate stacking interactions (no listener change there).
 *
 * <p>Explicitly out of scope (relator's own exclusion): coaxial stacking between helices, which
 * this field does not address — it is downstream‑derivable from individual stacking
 * interactions like the ones tested here.
 */
@DisplayName("stackingTopology (WP4 task #13)")
class StackingTopologyTest {

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private EnrichedRNASecondaryStructure parseAndEnrich(RnaStructureParser parser, ToolType toolType, String path) throws Exception {
        ExtendedRNASecondaryStructure structure = parser.parse(resource(path));
        return RnaModelEnricher.enrich(structure, toolType, "2026-09-13T00:00:00Z");
    }

    private StackingInteraction findStackingByAuthSeqIds(EnrichedRNASecondaryStructure enriched, String chain, int first, int second) {
        return enriched
            .getStackingInteractions()
            .stream()
            .filter(
                s ->
                    chain.equals(s.getFirstResidue().getAuthAsymId()) &&
                    Integer.valueOf(first).equals(s.getFirstResidue().getAuthSeqId()) &&
                    Integer.valueOf(second).equals(s.getSecondResidue().getAuthSeqId())
            )
            .findFirst()
            .orElse(null);
    }

    @Test
    @DisplayName("mc-annotate 1YMO_A – real 'upward' value, adjacent stacking (A2-A3)")
    void adjacentUpwardValue() throws Exception {
        // Line "A2-A3 : adjacent_5p upward pairing".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/1YMO_A.txt");
        StackingInteraction st = findStackingByAuthSeqIds(enriched, "A", 2, 3);
        assertNotNull(st, "Expected the A2-A3 stacking");
        assertEquals("upward", st.getTopology());
    }

    @Test
    @DisplayName("mc-annotate 4PLX_B – real 'outward' value, adjacent stacking is NOT always 'upward' (B66-B67)")
    void adjacentOutwardValue() throws Exception {
        // Line "B66-B67 : adjacent_5p outward" - proves the topology is read verbatim from the
        // DIRECTION token, not assumed to be "upward" just because the section is "Adjacent".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/4PLX_B.txt");
        StackingInteraction st = findStackingByAuthSeqIds(enriched, "B", 66, 67);
        assertNotNull(st, "Expected the B66-B67 stacking");
        assertEquals("outward", st.getTopology());
    }

    @Test
    @DisplayName("mc-annotate 1YMO_A – real 'outward' and 'downward' values, non-adjacent stacking (A6-A25, A7-A36)")
    void nonAdjacentOutwardAndDownwardValues() throws Exception {
        // Lines "A6-A25 : outward" and "A7-A36 : downward".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/1YMO_A.txt");

        StackingInteraction outward = findStackingByAuthSeqIds(enriched, "A", 6, 25);
        assertNotNull(outward, "Expected the A6-A25 stacking");
        assertEquals("outward", outward.getTopology());

        StackingInteraction downward = findStackingByAuthSeqIds(enriched, "A", 7, 36);
        assertNotNull(downward, "Expected the A7-A36 stacking");
        assertEquals("downward", downward.getTopology());
    }

    @Test
    @DisplayName("mc-annotate 4PLX_C – real 'inward' value, the fourth RNAPDBee topology (C50-C66)")
    void nonAdjacentInwardValue() throws Exception {
        // Line "C50-C66 : inward".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/4PLX_C.txt");
        StackingInteraction st = findStackingByAuthSeqIds(enriched, "C", 50, 66);
        assertNotNull(st, "Expected the C50-C66 stacking");
        assertEquals("inward", st.getTopology());
    }

    @Test
    @DisplayName("RNAview 1YMO_A – real 'stacked' annotation carries no topology, stays null (residues 7,36)")
    void rnaviewStackingHasNoTopology() throws Exception {
        // Line "7_36, A: 7 U-A 36 A: stacked" - RNAview reports the stacking itself (already
        // preserved since WP5 task #2) but never a topology qualifier, unlike mc-annotate.
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new RnaviewParser(), ToolType.RNAVIEW, "rna-output/rnaview/1YMO_A.pdb.out");
        StackingInteraction st = findStackingByAuthSeqIds(enriched, "A", 7, 36);
        assertNotNull(st, "Expected the 7_36 stacking");
        assertNull(st.getTopology(), "RNAview does not report a stacking topology, must not be guessed");
    }
}
