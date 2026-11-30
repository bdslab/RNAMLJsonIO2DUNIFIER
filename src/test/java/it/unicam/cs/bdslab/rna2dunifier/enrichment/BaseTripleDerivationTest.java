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

import it.unicam.cs.bdslab.rna2dunifier.models.BaseTripleInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.BarnabaParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.BpnetParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.Fr3dParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.McAnnotateParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.RnapolisParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.RnaviewParser;
import java.io.InputStream;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for WP5 task #8: {@code RnaModelEnricher.deriveBaseTriples}.
 *
 * <p>Criterion (validated against real data for all seven tools before implementation): a
 * residue ("pivot") with at least two classified base‑pairing partners (excluding
 * {@link BondType#STACKING} and {@link BondType#UNKNOWN}) forms a candidate triple with every
 * unordered pair of its partners — the two edges to the pivot already satisfy "at least 2 of
 * the 3 possible pairs". Every produced triple has {@code confirmedByTool = false} and
 * {@code derivedFromPairs = true}, since none of the seven tools report explicit triples.
 *
 * <p>The synthetic tests below isolate the STACKING/UNKNOWN exclusion and the dedup logic in
 * a controlled setting; the per‑tool tests use real pivots found by analysing actual sample
 * files (not invented data).
 */
@DisplayName("deriveBaseTriples (WP5 task #8)")
class BaseTripleDerivationTest {

    // ------------------------------------------------------------------
    // Synthetic: isolate the exclusion/inclusion criteria
    // ------------------------------------------------------------------

    @Test
    @DisplayName("Two real base-pairing edges sharing a pivot -> one triple")
    void twoBasePairsShareAPivot_formsTriple() {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GCGC")
            .addPair(new Pair(0, 1, "G", "C", BondType.LEONTIS_WESTHOF_cWW))
            .addPair(new Pair(0, 2, "G", "G", BondType.LEONTIS_WESTHOF_cWH))
            .build();

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-05T00:00:00Z");

        assertEquals(1, enriched.getBaseTripleInteractions().size());
        BaseTripleInteraction triple = enriched.getBaseTripleInteractions().get(0);
        assertFalse(triple.isConfirmedByTool());
        assertTrue(triple.isDerivedFromPairs());
        assertEquals("base-triple", triple.getProvenance().getAnnotationType());
        assertEquals(Set.of(1, 2, 3), authSeqIds(triple)); // positions 0,1,2 -> fallback authSeqId = pos+1
    }

    @Test
    @DisplayName("A STACKING edge does not count toward the 'at least 2 of 3' criterion")
    void stackingEdgeExcluded_noTriple() {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GCGC")
            .addPair(new Pair(0, 1, "G", "C", BondType.LEONTIS_WESTHOF_cWW))
            .addPair(new Pair(0, 2, "G", "G", BondType.STACKING))
            .build();

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-05T00:00:00Z");

        assertTrue(enriched.getBaseTripleInteractions().isEmpty(), "A STACKING edge should not contribute to triple derivation");
    }

    @Test
    @DisplayName("An UNKNOWN edge does not count toward the 'at least 2 of 3' criterion")
    void unknownEdgeExcluded_noTriple() {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GCGC")
            .addPair(new Pair(0, 1, "G", "C", BondType.LEONTIS_WESTHOF_cWW))
            .addPair(new Pair(0, 2, "G", "G", BondType.UNKNOWN))
            .build();

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-05T00:00:00Z");

        assertTrue(enriched.getBaseTripleInteractions().isEmpty(), "An UNKNOWN edge should not contribute to triple derivation");
    }

    @Test
    @DisplayName("A single base pair (degree 1 everywhere) never forms a triple")
    void singlePairNeverFormsTriple() {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GC")
            .addPair(new Pair(0, 1, "G", "C", BondType.LEONTIS_WESTHOF_cWW))
            .build();

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-05T00:00:00Z");

        assertTrue(enriched.getBaseTripleInteractions().isEmpty());
    }

    // ------------------------------------------------------------------
    // Dedup: the same triple reachable from more than one pivot
    // ------------------------------------------------------------------

    @Test
    @DisplayName("RNAview 1YMO_A – degree-4 pivot (pos 31) yields all C(4,2)=6 combinations, each exactly once")
    void degreeFourPivot_sixDistinctTriples_noDuplicates() throws Exception {
        // Real data: pivot pos 31 (authSeqId 32) has neighbors [1,2,27,32] (authSeqId
        // [2,3,28,33]); pivot pos 1 (authSeqId 2) independently has neighbors [27,31]
        // (authSeqId [28,32]), so the triple {1,27,31} (authSeqId {2,28,32}) is reachable from
        // both pivot 1 and pivot 31 -- it must appear exactly once in the final list, not
        // twice. 1YMO_A.pdb.out's authSeqId is contiguous 1..47, i.e. authSeqId = pos + 1
        // (confirmed below rather than assumed, since a non-contiguous file would break this).
        ExtendedRNASecondaryStructure structure = new RnaviewParser().parse(resource("rna-output/rnaview/1YMO_A.pdb.out"));
        for (int pos : List.of(1, 2, 27, 31, 32)) {
            assertEquals(pos + 1, authSeqIdAtPosition(structure, pos), "authSeqId should equal pos+1 for 1YMO_A.pdb.out");
        }

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-05T00:00:00Z");

        List<Set<Integer>> expectedCombinations = List.of(
            Set.of(32, 2, 3), // {31,1,2}
            Set.of(32, 2, 28), // {31,1,27}
            Set.of(32, 2, 33), // {31,1,32}
            Set.of(32, 3, 28), // {31,2,27}
            Set.of(32, 3, 33), // {31,2,32}
            Set.of(32, 28, 33) // {31,27,32}
        );
        for (Set<Integer> expected : expectedCombinations) {
            long occurrences = enriched.getBaseTripleInteractions().stream().filter(t -> authSeqIds(t).equals(expected)).count();
            assertEquals(1, occurrences, "Expected exactly one triple with authSeqIds " + expected);
        }
    }

    // ------------------------------------------------------------------
    // Per-tool real data: at least one genuine derived triple per tool
    // ------------------------------------------------------------------

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private Set<Integer> authSeqIds(BaseTripleInteraction triple) {
        return triple.getResidues().stream().map(ResidueId::getAuthSeqId).collect(Collectors.toSet());
    }

    private void assertHasTripleAtPositions(RnaStructureParser parser, ToolType toolType, String path, Set<Integer> zeroBasedPositions)
        throws Exception {
        ExtendedRNASecondaryStructure structure = parser.parse(resource(path));
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, toolType, "2026-09-05T00:00:00Z");

        Set<Integer> expected = zeroBasedPositions.stream().map(p -> authSeqIdAtPosition(structure, p)).collect(Collectors.toSet());
        boolean found = enriched.getBaseTripleInteractions().stream().anyMatch(t -> authSeqIds(t).equals(expected));
        assertTrue(found, path + ": expected a derived triple at zero-based positions " + zeroBasedPositions);
    }

    private int authSeqIdAtPosition(ExtendedRNASecondaryStructure structure, int pos) {
        for (Pair p : structure.getPairs()) {
            if (p.getPos1() == pos && p.getResidue1() != null && p.getResidue1().getAuthSeqId() != null) {
                return p.getResidue1().getAuthSeqId();
            }
            if (p.getPos2() == pos && p.getResidue2() != null && p.getResidue2().getAuthSeqId() != null) {
                return p.getResidue2().getAuthSeqId();
            }
        }
        return pos + 1;
    }

    @Test
    @DisplayName("mc-annotate 1YMO_A – real derived triple {9,20,39}")
    void mcAnnotateRealTriple() throws Exception {
        assertHasTripleAtPositions(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/1YMO_A.txt", Set.of(9, 20, 39));
    }

    @Test
    @DisplayName("bpnet 1YMO_A – real derived triple {9,20,39}")
    void bpnetRealTriple() throws Exception {
        assertHasTripleAtPositions(new BpnetParser(), ToolType.BPNET, "rna-output/bpnet/1YMO_A.1YMO_A.out", Set.of(9, 20, 39));
    }

    @Test
    @DisplayName("FR3D 1YMO_A – real derived triple {7,17,25}")
    void fr3dRealTriple() throws Exception {
        assertHasTripleAtPositions(new Fr3dParser(), ToolType.FR3D, "rna-output/fr3d/1YMO_A_A_basepair.json", Set.of(7, 17, 25));
    }

    @Test
    @DisplayName("Barnaba 1YMO_A – real derived triple {9,20,39}")
    void barnabaRealTriple() throws Exception {
        assertHasTripleAtPositions(
            new BarnabaParser(),
            ToolType.BARNABA,
            "rna-output/barnaba/1YMO_A.pdb.ANNOTATE.pairing.out",
            Set.of(9, 20, 39)
        );
    }

    @Test
    @DisplayName("RNApolis 1YMO_A – real derived triple {9,20,39}")
    void rnapolisRealTriple() throws Exception {
        assertHasTripleAtPositions(new RnapolisParser(), ToolType.RNAPOLIS, "rna-output/rnapolis/1YMO_A.3db", Set.of(9, 20, 39));
    }
}
