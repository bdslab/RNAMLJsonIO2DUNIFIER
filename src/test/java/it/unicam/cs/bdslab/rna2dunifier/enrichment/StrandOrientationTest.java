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
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.McAnnotateParser;
import java.io.InputStream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for WP4 task #11: {@link BasePairInteraction#getStrandOrientation()}.
 *
 * <p>mc‑annotate is the only one of the seven tools that reports this — its grammar's
 * {@code ORIENTATION} token doubles up as {@code "cis"}/{@code "trans"} (already read since
 * WP4 task #10 — actually WP5) and {@code "antiparallel"}/{@code "parallel"} (previously
 * always discarded). Confirmed by direct inspection of every other tool's real sample data:
 * none of RNAview, bpnet, FR3D, x3dna‑DSSR, Barnaba, or RNApolis expose an equivalent field, so
 * {@code getStrandOrientation()} stays {@code null} for all of them (no listener change there).
 *
 * <p>Unlike {@link BasePairInteraction#getFirstEdge()}/{@link BasePairInteraction#getSecondEdge()}
 * (WP4 task #10), this is a single, pair‑level value — mc‑annotate's raw data has exactly one
 * orientation token per base‑pair line, not one per residue, so it was <strong>not</strong>
 * merged into the {@code firstEdge}/{@code secondEdge} structure (kept as a separate field,
 * alongside {@link BasePairInteraction#getCisTransOrientation()}, which has the same shape).
 */
@DisplayName("strandOrientation (WP4 task #11)")
class StrandOrientationTest {

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private EnrichedRNASecondaryStructure parseAndEnrich(String path) throws Exception {
        ExtendedRNASecondaryStructure structure = new McAnnotateParser().parse(resource(path));
        return RnaModelEnricher.enrich(structure, ToolType.MCANNOTATE, "2026-09-13T00:00:00Z");
    }

    private BasePairInteraction findByAuthSeqIds(EnrichedRNASecondaryStructure enriched, int first, int second) {
        return enriched
            .getBasePairInteractions()
            .stream()
            .filter(
                b ->
                    Integer.valueOf(first).equals(b.getFirstResidue().getAuthSeqId()) &&
                    Integer.valueOf(second).equals(b.getSecondResidue().getAuthSeqId())
            )
            .findFirst()
            .orElse(null);
    }

    @Test
    @DisplayName("1YMO_A – real 'antiparallel' value (A1-A29, canonical Watson-Crick pair)")
    void realAntiparallelValue() throws Exception {
        // Line "A1-A29 : G-C Ww/Ww pairing antiparallel cis XIX".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich("rna-output/mc-annotate/txt/1YMO_A.txt");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 1, 29);
        assertNotNull(bp, "Expected the A1-A29 pair");
        assertEquals("antiparallel", bp.getStrandOrientation());
    }

    @Test
    @DisplayName("1YMO_A – real 'parallel' value (A5-A35, the same non-canonical pair used in WP4 task #10)")
    void realParallelValue() throws Exception {
        // Line "A5-A35 : U-A Ws/Hw pairing parallel cis one_hbond 47".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich("rna-output/mc-annotate/txt/1YMO_A.txt");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 5, 35);
        assertNotNull(bp, "Expected the A5-A35 pair");
        assertEquals("parallel", bp.getStrandOrientation());
    }

    @Test
    @DisplayName("1YMO_A – real base-pair line with no ORIENTATION token at all stays null, not guessed")
    void realMissingValueStaysNull() throws Exception {
        // Line "A2-A3 : G-G O2'/C8 adjacent_5p upward pairing" - no cis/trans, no
        // antiparallel/parallel token present (a non-standard atom-contact interaction).
        EnrichedRNASecondaryStructure enriched = parseAndEnrich("rna-output/mc-annotate/txt/1YMO_A.txt");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 2, 3);
        assertNotNull(bp, "Expected the A2-A3 pair");
        assertNull(bp.getStrandOrientation());
    }
}
