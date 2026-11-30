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
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.McAnnotateParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.RnaviewParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.X3dnaParser;
import java.io.InputStream;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for {@link BasePairInteraction#getSaengerClassification()}.
 *
 * <p>Confirmed by direct inspection of every sample file that only three of the seven tools
 * report a Saenger classification at all — RNAview, mc-annotate, and x3dna-DSSR (per the
 * relator's own scope for this task) — and each of them genuinely reports a non-placeholder
 * value in the shared {@code 1YMO_A} sample, so no tool needed to be flagged as "not
 * representative". Each tool's raw format is preserved exactly as reported (RNAview/mc-annotate:
 * {@code "XIX"}; x3dna-DSSR: {@code "19-XIX"}, its own numeric-prefixed variant), with no
 * cross-tool harmonisation, and no value is ever derived from {@link BasePairInteraction#getNormalizedFamily()}
 * (Leontis-Westhof) — the two are distinct taxonomies. Each tool's own "not applicable" literal
 * ({@code "n/a"} for RNAview, {@code "--"} for x3dna-DSSR) maps to {@code null}, never to the
 * literal string. mc-annotate has no such literal: the {@code SAENGER} token is simply absent
 * from a base-pair line when there is no classification.
 */
@DisplayName("saengerClassification")
class SaengerClassificationTest {

    private InputStream resource(String path) {
        InputStream is = getClass().getClassLoader().getResourceAsStream(path);
        assertNotNull(is, "Resource not found: " + path);
        return is;
    }

    private EnrichedRNASecondaryStructure parseAndEnrich(RnaStructureParser parser, ToolType toolType, String path) throws Exception {
        ExtendedRNASecondaryStructure structure = parser.parse(resource(path));
        return RnaModelEnricher.enrich(structure, toolType, "2026-09-13T00:00:00Z");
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
    @DisplayName("RNAview 1YMO_A – real 'XIX' value (residues 1,29, canonical Watson-Crick pair)")
    void rnaviewRealNumeralValue() throws Exception {
        // Line "1_29, A: 1 G-C 29 A: +/+ cis XIX".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new RnaviewParser(), ToolType.RNAVIEW, "rna-output/rnaview/1YMO_A.pdb.out");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 1, 29);
        assertNotNull(bp, "Expected the 1_29 pair");
        assertEquals("XIX", bp.getSaengerClassification());
    }

    @Test
    @DisplayName("RNAview 1YMO_A – real 'n/a' literal maps to null, not the string 'n/a'")
    void rnaviewNotApplicableMapsToNull() throws Exception {
        // Line "5_35, A: 5 U-A 35 A: S/H cis n/a" - the same non-canonical pair used in EdgeTraceabilityTest.
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new RnaviewParser(), ToolType.RNAVIEW, "rna-output/rnaview/1YMO_A.pdb.out");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 5, 35);
        assertNotNull(bp, "Expected the 5_35 pair");
        assertNull(bp.getSaengerClassification());
    }

    @Test
    @DisplayName("RNAview 1YMO_A – real bifurcated notation '!(b_s)' preserved verbatim, not reformatted")
    void rnaviewBifurcatedNotationPreservedVerbatim() throws Exception {
        // Line "12_43, A: 12 C-C 43 A: S/H cis !(b_s)".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new RnaviewParser(), ToolType.RNAVIEW, "rna-output/rnaview/1YMO_A.pdb.out");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 12, 43);
        assertNotNull(bp, "Expected the 12_43 pair");
        assertEquals("!(b_s)", bp.getSaengerClassification());
    }

    @Test
    @DisplayName("mc-annotate 1YMO_A – real 'XIX' value (A1-A29, canonical Watson-Crick pair)")
    void mcAnnotateRealNumeralValue() throws Exception {
        // Line "A1-A29 : G-C Ww/Ww pairing antiparallel cis XIX".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/1YMO_A.txt");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 1, 29);
        assertNotNull(bp, "Expected the A1-A29 pair");
        assertEquals("XIX", bp.getSaengerClassification());
    }

    @Test
    @DisplayName("mc-annotate 1YMO_A – real base-pair line with no SAENGER token stays null, not guessed")
    void mcAnnotateMissingTokenStaysNull() throws Exception {
        // Line "A5-A35 : U-A Ws/Hw pairing parallel cis one_hbond 47" - no SAENGER token
        // (the same non-canonical pair used in EdgeTraceabilityTest and StrandOrientationTest, which reports an
        // orientation/edge count but not a Saenger classification).
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new McAnnotateParser(), ToolType.MCANNOTATE, "rna-output/mc-annotate/txt/1YMO_A.txt");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 5, 35);
        assertNotNull(bp, "Expected the A5-A35 pair");
        assertNull(bp.getSaengerClassification());
    }

    @Test
    @DisplayName("x3dna 1YMO_A_dssr.json – real '19-XIX' value (residues 1,29), own numeric-prefixed format preserved")
    void x3dnaRealNumericPrefixedValue() throws Exception {
        // Pair nt1="A.G1", nt2="A.C29", "Saenger": "19-XIX".
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new X3dnaParser(), ToolType.X3DNA, "rna-output/x3dna-dssr/1YMO_A_dssr.json");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 1, 29);
        assertNotNull(bp, "Expected the residue 1-29 pair");
        assertEquals("19-XIX", bp.getSaengerClassification());
    }

    @Test
    @DisplayName("x3dna 1YMO_A_dssr.json – real '--' placeholder maps to null, not the string '--'")
    void x3dnaPlaceholderMapsToNull() throws Exception {
        // Pair nt1="A.U5", nt2="A.A35", "Saenger": "--" - the same non-canonical pair used in
        // EdgeTraceabilityTest.
        EnrichedRNASecondaryStructure enriched = parseAndEnrich(new X3dnaParser(), ToolType.X3DNA, "rna-output/x3dna-dssr/1YMO_A_dssr.json");
        BasePairInteraction bp = findByAuthSeqIds(enriched, 5, 35);
        assertNotNull(bp, "Expected the residue 5-35 pair");
        assertNull(bp.getSaengerClassification());
    }
}
