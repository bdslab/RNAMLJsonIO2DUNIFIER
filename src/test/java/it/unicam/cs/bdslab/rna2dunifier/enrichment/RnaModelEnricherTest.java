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
import it.unicam.cs.bdslab.rna2dunifier.models.BaseTripleInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.models.StackingInteraction;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.McAnnotateParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.RnaviewParser;
import it.unicam.cs.bdslab.rna2dunifier.parser.impl.X3dnaParser;
import java.io.InputStream;
import java.util.List;
import java.util.Set;
import java.util.stream.Collectors;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for {@link RnaModelEnricher}, covering the provenance (tool name, tool version,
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

    /** The "full" JSON variant (as opposed to the pair-only one) — the only one with "metadata". */
    private ExtendedRNASecondaryStructure parseX3dnaFullSample() throws Exception {
        try (
            InputStream is = getClass().getClassLoader().getResourceAsStream("rna-output/x3dna-dssr/1YMO_A.json")
        ) {
            assertNotNull(is, "x3dna full sample resource not found");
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
    @DisplayName("x3dna PDB ID (metadata.str_id) propagates to every ResidueId.pdbId")
    void x3dnaPdbIdPropagated() throws Exception {
        ExtendedRNASecondaryStructure structure = parseX3dnaFullSample();
        assertEquals("1YMO", structure.getHeaderInfo().get("PDB ID"));

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA, "2026-09-05T00:00:00Z");

        assertFalse(enriched.getBasePairInteractions().isEmpty());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertEquals("1YMO", bp.getFirstResidue().getPdbId());
            assertEquals("1YMO", bp.getSecondResidue().getPdbId());
        }
    }

    @Test
    @DisplayName("cisTransOrientation is the one of the Leontis-Westhof family; for an unknown family, the one the tool reports or null")
    void cisTransOrientationOfKnownAndUnknownFamilies() throws Exception {
        // Counted on the file: 1244 pairs, 36 with an LW that is not a family, of which 8 start with 'c' and 9 with 't'
        ExtendedRNASecondaryStructure structure = parseSample(ToolType.X3DNA, "rna-output/x3dna-dssr/3J6B_A_A_dssr.json");

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA);

        assertEquals(1244, enriched.getBasePairInteractions().size());
        int cis = 0;
        int trans = 0;
        int none = 0;
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            if (bp.getNormalizedFamily().isCis()) {
                assertEquals("cis", bp.getCisTransOrientation());
            } else if (bp.getNormalizedFamily().isTrans()) {
                assertEquals("trans", bp.getCisTransOrientation());
            } else {
                assertEquals(BondType.UNKNOWN, bp.getNormalizedFamily());
                if ("cis".equals(bp.getCisTransOrientation())) cis++;
                else if ("trans".equals(bp.getCisTransOrientation())) trans++;
                else if (bp.getCisTransOrientation() == null) none++;
            }
        }
        assertEquals(List.of(8, 9, 19), List.of(cis, trans, none), "unknown pairs: cis, trans, no orientation");
    }

    @Test
    @DisplayName("a known family decides the orientation, whatever the pair says; the triples do not count an unknown pair with an orientation")
    void knownFamilyDecidesTheOrientation() {
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder()
            .setSequence("GCAU")
            .addPair(new Pair.Builder().setPos1(0).setPos2(1).setType(BondType.LEONTIS_WESTHOF_cWW).setCisTransOrientation("trans").build())
            .addPair(new Pair.Builder().setPos1(0).setPos2(2).setType(BondType.LEONTIS_WESTHOF_tWH).build())
            .addPair(new Pair.Builder().setPos1(0).setPos2(3).setType(BondType.UNKNOWN).setCisTransOrientation("trans").build())
            .build();

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA);

        assertEquals(
            List.of("cis", "trans", "trans"),
            enriched.getBasePairInteractions().stream().map(BasePairInteraction::getCisTransOrientation).toList()
        );
        assertEquals(BondType.UNKNOWN, enriched.getBasePairInteractions().get(2).getNormalizedFamily());
        assertEquals(1, enriched.getBaseTripleInteractions().size(), "only the triple of the two classified pairs");
    }

    @Test
    @DisplayName("getSource() returns the original structure unchanged")
    void sourceStructureIsPreserved() throws Exception {
        ExtendedRNASecondaryStructure structure = parseX3dnaSample();
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA);

        assertSame(structure, enriched.getSource());
    }

    @Test
    @DisplayName("x3dna sample yields real derived base triples (pivot 4 -> {4,20,26})")
    void x3dnaSampleYieldsDerivedTriples() throws Exception {
        // Real data (pair-only JSON): pivot pos 4 (U) has non-stacking, non-UNKNOWN partners
        // 20 and 26 -> triple {4,20,26}; pivot pos 5 (G) has partners 19 and 27 -> {5,19,27}.
        ExtendedRNASecondaryStructure structure = parseX3dnaSample();
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA, "2026-09-05T00:00:00Z");

        assertFalse(enriched.getBaseTripleInteractions().isEmpty());

        BaseTripleInteraction triple = findTripleByPositions(enriched, structure, Set.of(4, 20, 26));
        assertNotNull(triple, "Expected a derived triple for positions {4,20,26}");
        assertFalse(triple.isConfirmedByTool());
        assertTrue(triple.isDerivedFromPairs());
        assertEquals("base-triple", triple.getProvenance().getAnnotationType());
        assertEquals(3, triple.getResidues().size());
    }

    /**
     * Finds a derived triple by the zero-based positions of its three residues. Matches on the
     * structure's own resolved {@code authSeqId} for each position (looked up from any pair
     * that references it) rather than assuming {@code authSeqId == position + 1} — that
     * fallback only applies when no listener set a real one, which x3dna does,
     * and its pair-only JSON's position map is sparse (e.g. PDB residue 29 can land at a
     * zero-based index far from 28 — see X3dnaParserTest).
     */
    private BaseTripleInteraction findTripleByPositions(
        EnrichedRNASecondaryStructure enriched,
        ExtendedRNASecondaryStructure structure,
        Set<Integer> zeroBasedPositions
    ) {
        Set<Integer> expectedAuthSeqIds = zeroBasedPositions
            .stream()
            .map(p -> authSeqIdAtPosition(structure, p))
            .collect(Collectors.toSet());
        return enriched
            .getBaseTripleInteractions()
            .stream()
            .filter(t -> {
                Set<Integer> actual = t
                    .getResidues()
                    .stream()
                    .map(ResidueId::getAuthSeqId)
                    .collect(Collectors.toSet());
                return actual.equals(expectedAuthSeqIds);
            })
            .findFirst()
            .orElse(null);
    }

    private Integer authSeqIdAtPosition(ExtendedRNASecondaryStructure structure, int pos) {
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
    @DisplayName("x3dna sample has no STACKING pairs today, so its stacking list is empty")
    void x3dnaSampleHasNoStacking() throws Exception {
        ExtendedRNASecondaryStructure structure = parseX3dnaSample();
        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.X3DNA);

        assertTrue(structure.getPairs().stream().noneMatch(p -> p.getType() == BondType.STACKING));
        assertTrue(enriched.getStackingInteractions().isEmpty());
    }

    @Test
    @DisplayName("RNAview stacking pairs are classified as StackingInteraction, not BasePairInteraction")
    void rnaviewStackingClassifiedAsStackingInteraction() throws Exception {
        ExtendedRNASecondaryStructure structure;
        try (
            InputStream is = getClass()
                .getClassLoader()
                .getResourceAsStream("rna-output/rnaview/1YMO_A.pdb.out")
        ) {
            assertNotNull(is, "RNAview sample resource not found");
            structure = new RnaviewParser().parse(is);
        }

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.RNAVIEW, "2026-09-04T00:00:00Z");

        // The raw RNAview file has a known stacked pair at zero-based positions 6,35 (see
        // RnaviewParserTest#testParse1YMO_Raw_ContainsStackedAndNonCanonical). Its ResidueId
        // is not yet populated by the listener, so it falls back to authSeqId = pos+1.
        boolean hasExpectedStack = enriched
            .getStackingInteractions()
            .stream()
            .anyMatch(
                st ->
                    (st.getFirstResidue().getAuthSeqId() == 7 && st.getSecondResidue().getAuthSeqId() == 36) ||
                    (st.getFirstResidue().getAuthSeqId() == 36 && st.getSecondResidue().getAuthSeqId() == 7)
            );
        assertTrue(hasExpectedStack, "Expected a StackingInteraction for RNAview's stacked pair 7-36");

        // No STACKING pair should have leaked into the base-pair list.
        assertTrue(enriched.getBasePairInteractions().stream().allMatch(bp -> bp.getNormalizedFamily() != BondType.STACKING));
    }

    @Test
    @DisplayName("mc-annotate 'Adjacent stackings' now produce StackingInteraction")
    void mcAnnotateAdjacentStackingClassified() throws Exception {
        ExtendedRNASecondaryStructure structure;
        try (
            InputStream is = getClass()
                .getClassLoader()
                .getResourceAsStream("rna-output/mc-annotate/txt/1YMO_A.txt")
        ) {
            assertNotNull(is, "mc-annotate sample resource not found");
            structure = new McAnnotateParser().parse(is);
        }

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.MCANNOTATE, "2026-09-04T00:00:00Z");

        // "A2-A3 : adjacent_5p upward pairing" -> zero-based positions 1,2 -> authSeqId 2,3
        List<StackingInteraction> matches = enriched
            .getStackingInteractions()
            .stream()
            .filter(
                st ->
                    (st.getFirstResidue().getAuthSeqId() == 2 && st.getSecondResidue().getAuthSeqId() == 3) ||
                    (st.getFirstResidue().getAuthSeqId() == 3 && st.getSecondResidue().getAuthSeqId() == 2)
            )
            .toList();
        assertEquals(1, matches.size(), "Expected exactly one StackingInteraction for the adjacent pair A2-A3");
        assertEquals("stacking", matches.get(0).getProvenance().getAnnotationType());
    }

    @Test
    @DisplayName("FR3D's structure-level Chain ID/PDB ID propagate to every ResidueId")
    void fr3dChainAndPdbIdPropagatedFromHeaderInfo() throws Exception {
        // JSONFr3dListener does not set them on ResidueId: chain/PDB ID stay in headerInfo only
        // ("chain_id": "A", "pdb_id": "1YMO_A"), so the enricher's generic headerInfo-merge is
        // what makes them reach ResidueId here.
        ExtendedRNASecondaryStructure structure;
        try (
            InputStream is = getClass()
                .getClassLoader()
                .getResourceAsStream("rna-output/fr3d/1YMO_A_A_basepair.json")
        ) {
            assertNotNull(is, "FR3D sample resource not found");
            structure = new it.unicam.cs.bdslab.rna2dunifier.parser.impl.Fr3dParser().parse(is);
        }
        assertEquals("A", structure.getHeaderInfo().get("Chain ID"));
        assertEquals("1YMO_A", structure.getHeaderInfo().get("PDB ID"));

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(structure, ToolType.FR3D, "2026-09-04T00:00:00Z");

        assertFalse(enriched.getBasePairInteractions().isEmpty());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertEquals("A", bp.getFirstResidue().getAuthAsymId());
            assertEquals("A", bp.getSecondResidue().getAuthAsymId());
            assertEquals("1YMO_A", bp.getFirstResidue().getPdbId());
            assertEquals("1YMO_A", bp.getSecondResidue().getPdbId());
        }
    }

    // -------------------------------------------------------------------------
    // labelAsymId / labelSeqId are carried over, with no fallback
    // -------------------------------------------------------------------------

    private static EnrichedRNASecondaryStructure enrichSinglePair(ResidueId residue1, ResidueId residue2) {
        Pair pair = new Pair.Builder()
            .setPos1(17)
            .setPos2(29)
            .setNucleotide1("U")
            .setNucleotide2("A")
            .setType(BondType.LEONTIS_WESTHOF_cWW)
            .setResidue1(residue1)
            .setResidue2(residue2)
            .build();
        ExtendedRNASecondaryStructure structure = new ExtendedRNASecondaryStructure.Builder().addPair(pair).build();
        return RnaModelEnricher.enrich(structure, ToolType.FR3D, "2026-01-01T00:00:00Z");
    }

    @Test
    @DisplayName("labelAsymId and labelSeqId set by the listener are kept for both residues of the pair")
    void labelFieldsAreCarriedOver() {
        ResidueId first = new ResidueId.Builder().setAuthSeqId(17).setLabelAsymId("A").setLabelSeqId(18).build();
        ResidueId second = new ResidueId.Builder().setAuthSeqId(29).setLabelAsymId("A").setLabelSeqId(30).build();

        EnrichedRNASecondaryStructure enriched = enrichSinglePair(first, second);

        assertEquals(1, enriched.getBasePairInteractions().size());
        ResidueId first2 = enriched.getBasePairInteractions().get(0).getFirstResidue();
        ResidueId second2 = enriched.getBasePairInteractions().get(0).getSecondResidue();
        assertEquals("A", first2.getLabelAsymId());
        assertEquals(18, first2.getLabelSeqId());
        assertEquals("A", second2.getLabelAsymId());
        assertEquals(30, second2.getLabelSeqId());
        // the author numbers are untouched by the label fields
        assertEquals(17, first2.getAuthSeqId());
        assertEquals(29, second2.getAuthSeqId());
        // and the same instances are in residueByPosition (positions 17 and 29)
        assertSame(first2, enriched.getResidueByPosition().get(17));
        assertSame(second2, enriched.getResidueByPosition().get(29));
    }

    @Test
    @DisplayName("without label fields both stay null: no fallback to pos + 1 or to authSeqId, while authSeqId keeps its pos + 1 fallback")
    void labelFieldsHaveNoFallback() {
        // (1) no ResidueId at all on the pair: authSeqId falls back to pos + 1 (18 and 30), the label fields do not
        EnrichedRNASecondaryStructure noResidue = enrichSinglePair(null, null);
        ResidueId first = noResidue.getBasePairInteractions().get(0).getFirstResidue();
        ResidueId second = noResidue.getBasePairInteractions().get(0).getSecondResidue();
        assertEquals(18, first.getAuthSeqId(), "authSeqId keeps its pos + 1 fallback");
        assertEquals(30, second.getAuthSeqId());
        for (ResidueId r : List.of(first, second)) {
            assertNull(r.getLabelAsymId());
            assertNull(r.getLabelSeqId());
            assertNotEquals(r.getAuthSeqId(), r.getLabelSeqId());
        }

        // (2) a ResidueId with only the author fields: labelSeqId is not authSeqId (17) nor pos + 1 (18)
        ResidueId authOnly1 = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(17).build();
        ResidueId authOnly2 = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(29).build();
        EnrichedRNASecondaryStructure authOnly = enrichSinglePair(authOnly1, authOnly2);
        ResidueId f = authOnly.getBasePairInteractions().get(0).getFirstResidue();
        ResidueId s = authOnly.getBasePairInteractions().get(0).getSecondResidue();
        assertEquals(17, f.getAuthSeqId());
        assertEquals(29, s.getAuthSeqId());
        assertNull(f.getLabelSeqId());
        assertNull(s.getLabelSeqId());
        assertNull(f.getLabelAsymId());
        assertNull(s.getLabelAsymId());
        assertNotEquals(Integer.valueOf(18), f.getLabelSeqId(), "not pos + 1");
        assertNotEquals(f.getAuthSeqId(), f.getLabelSeqId(), "not authSeqId");
    }

    // -------------------------------------------------------------------------
    // The residue table of a reference
    // -------------------------------------------------------------------------

    private static java.io.File mmcifFile(String name) throws Exception {
        java.net.URL url = RnaModelEnricherTest.class.getClassLoader().getResource("mmcif/" + name);
        assertNotNull(url, "Resource not found: " + name);
        return new java.io.File(url.toURI());
    }

    private static ExtendedRNASecondaryStructure parseSample(ToolType tool, String path) throws Exception {
        try (InputStream is = RnaModelEnricherTest.class.getClassLoader().getResourceAsStream(path)) {
            assertNotNull(is, "Resource not found: " + path);
            return it.unicam.cs.bdslab.rna2dunifier.parser.ParserFactory.getParser(tool).parse(is);
        }
    }

    @Test
    @DisplayName("with a reference the table has one ResidueId per position 1..N, and the very same instance where an interaction references the position")
    void referenceTableReusesTheInteractionInstances() throws Exception {
        it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference reference =
            it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader.read(mmcifFile("4PLX.cif"), "B");
        ExtendedRNASecondaryStructure aligned = it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer.reindex(
            parseSample(ToolType.BPNET, "rna-output/bpnet/4PLX_B.4PLX_B.out"),
            ToolType.BPNET,
            reference
        );

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(aligned, ToolType.BPNET, reference, "2026-01-01T00:00:00Z");

        // 4PLX chain B has 76 positions (script on the downloaded file); keys are position - 1, with no gaps
        assertEquals(76, enriched.getReferenceResidues().size());
        assertEquals(0, enriched.getReferenceResidues().firstKey());
        assertEquals(75, enriched.getReferenceResidues().lastKey());
        assertFalse(enriched.getResidueByPosition().isEmpty());
        for (java.util.Map.Entry<Integer, ResidueId> e : enriched.getResidueByPosition().entrySet()) {
            assertSame(e.getValue(), enriched.getReferenceResidues().get(e.getKey()), "same instance at " + e.getKey());
        }
        // and every residue of every interaction is an instance of the table
        java.util.Set<ResidueId> table = java.util.Collections.newSetFromMap(new java.util.IdentityHashMap<>());
        table.addAll(enriched.getReferenceResidues().values());
        for (BasePairInteraction bp : enriched.getBasePairInteractions()) {
            assertTrue(table.contains(bp.getFirstResidue()));
            assertTrue(table.contains(bp.getSecondResidue()));
        }
        // positions 56, 57, 58 (keys 55, 56, 57) have no interaction and no coordinates: built from the reference
        for (int key : new int[] { 55, 56, 57 }) {
            assertFalse(enriched.getResidueByPosition().containsKey(key));
            ResidueId r = enriched.getReferenceResidues().get(key);
            assertNull(r.getAuthSeqId(), "no coordinates: no author number, and no pos + 1 fallback");
            assertNull(r.getInsertionCode());
            assertEquals("B", r.getAuthAsymId());
            assertEquals(key + 1, r.getLabelSeqId());
            assertEquals("B", r.getLabelAsymId());
            assertEquals(1, r.getModelId());
        }
        // residue names of the reference (script on _pdbx_poly_seq_scheme of 4PLX.cif): 56 U, 57 U, 58 A
        assertEquals("U", enriched.getReferenceResidues().get(55).getResidueName());
        assertEquals("U", enriched.getReferenceResidues().get(56).getResidueName());
        assertEquals("A", enriched.getReferenceResidues().get(57).getResidueName());
        assertThrows(
            NullPointerException.class,
            () -> RnaModelEnricher.enrich(aligned, ToolType.BPNET, (it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference) null, "2026-01-01T00:00:00Z")
        );
    }

    @Test
    @DisplayName("without a reference the table is empty, and getResidueByPosition() is the same with and without it")
    void withoutReferenceTheTableIsEmpty() throws Exception {
        it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference reference =
            it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader.read(mmcifFile("4PLX.cif"), "B");
        ExtendedRNASecondaryStructure aligned = it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer.reindex(
            parseSample(ToolType.BPNET, "rna-output/bpnet/4PLX_B.4PLX_B.out"),
            ToolType.BPNET,
            reference
        );

        EnrichedRNASecondaryStructure without = RnaModelEnricher.enrich(aligned, ToolType.BPNET, "2026-01-01T00:00:00Z");
        EnrichedRNASecondaryStructure with = RnaModelEnricher.enrich(aligned, ToolType.BPNET, reference, "2026-01-01T00:00:00Z");

        assertTrue(without.getReferenceResidues().isEmpty());
        assertTrue(RnaModelEnricher.enrich(aligned, ToolType.BPNET).getReferenceResidues().isEmpty());
        // getResidueByPosition(): same positions, same values (ResidueId has no equals: compare the printed fields)
        assertEquals(without.getResidueByPosition().keySet(), with.getResidueByPosition().keySet());
        for (Integer key : without.getResidueByPosition().keySet()) {
            assertEquals(without.getResidueByPosition().get(key).toString(), with.getResidueByPosition().get(key).toString());
        }
        assertEquals(without.getBasePairInteractions().size(), with.getBasePairInteractions().size());
        assertEquals(without.getBaseTripleInteractions().size(), with.getBaseTripleInteractions().size());
        // the table holds only the residues with interactions
        assertTrue(without.getResidueByPosition().size() < 76);
    }

    @Test
    @DisplayName("a residue of the table without interactions takes pdbId from the structure header, like the others")
    void tableResidueTakesPdbIdFromTheHeader() throws Exception {
        it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference reference =
            it.unicam.cs.bdslab.rna2dunifier.reference.ChainReferenceReader.read(mmcifFile("4PLX.cif"), "B");
        ExtendedRNASecondaryStructure fr3d = parseSample(ToolType.FR3D, "rna-output/fr3d/4PLX_B_B_basepair.json");
        String headerPdbId = fr3d.getHeaderInfo().get("PDB ID");
        assertNotNull(headerPdbId, "FR3D reports the structure id in its header");

        EnrichedRNASecondaryStructure enriched = RnaModelEnricher.enrich(
            it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer.reindex(fr3d, ToolType.FR3D, reference),
            ToolType.FR3D,
            reference,
            "2026-01-01T00:00:00Z"
        );
        // a residue with interactions has it (resolveResidueId), and the unmodelled 56 gets the same value
        ResidueId withInteractions = enriched.getResidueByPosition().values().iterator().next();
        assertEquals(headerPdbId, withInteractions.getPdbId());
        assertEquals(headerPdbId, enriched.getReferenceResidues().get(55).getPdbId());
        assertNull(enriched.getReferenceResidues().get(55).getAuthSeqId());
    }
}
