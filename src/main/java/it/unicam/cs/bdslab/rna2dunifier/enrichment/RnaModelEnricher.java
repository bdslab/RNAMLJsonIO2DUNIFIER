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

import it.unicam.cs.bdslab.rna2dunifier.models.AnalysisProvenance;
import it.unicam.cs.bdslab.rna2dunifier.models.BasePairInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.BaseTripleInteraction;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.EnrichedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.models.StackingInteraction;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import it.unicam.cs.bdslab.rna2dunifier.reference.ChainReference;
import it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceReindexer;
import it.unicam.cs.bdslab.rna2dunifier.reference.ReferenceResidue;
import java.time.Instant;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.TreeSet;

/**
 * Transforms an existing {@link ExtendedRNASecondaryStructure} (produced by any of the seven
 * supported parsers, unchanged) into a richer {@link EnrichedRNASecondaryStructure}, without
 * requiring any change to {@code RnaUnifier} or to the existing parsing pipeline.
 *
 * <p>The enrichment relies on two sources of data:
 * <ul>
 *   <li>the WP5 fields some listeners now populate directly on {@link Pair}
 *       ({@link Pair#getResidue1()}, {@link Pair#getResidue2()});</li>
 *   <li>structure‑level {@code headerInfo} entries (e.g. FR3D's {@code "PDB ID"} and
 *       {@code "Chain ID"}), used to fill in any {@link ResidueId} fields the listener could
 *       not set per‑residue.</li>
 * </ul>
 *
 * <p>This class is stateless; all methods are static.
 *
 * @author Leonardo Castignani
 * @see EnrichedRNASecondaryStructure
 */
public final class RnaModelEnricher {

    /** Header key used by {@code JSONX3dnaListener} to store the tool version (x3dna‑DSSR's {@code "program"} field). */
    private static final String TOOL_VERSION_HEADER = "Tool Version";

    /** Header key used by {@code JSONFr3dListener} to store the structure's PDB ID. */
    private static final String PDB_ID_HEADER = "PDB ID";

    /** Header key used by {@code JSONFr3dListener} to store the structure's chain ID. */
    private static final String CHAIN_ID_HEADER = "Chain ID";

    /**
     * WP4 task #9: none of the seven supported tools report an NMR model number, and the
     * relator (2026‑09‑07 meeting) decided {@link ResidueId#getModelId()} should default to
     * model 1 unconditionally — not merely as a missing‑value fallback — since with today's
     * tools it is, in practice, always 1 anyway. This is the only "invented" default value
     * authorised anywhere in this codebase; every other optional field stays {@code null} when
     * a tool does not report it. Do not reuse this pattern elsewhere without the same explicit
     * sign‑off.
     *
     * <p>Future note (not implemented here): once mmCIF/BioJava enrichment (WP3) is in place,
     * this may become a parameter of a pipeline that resolves {@code pdbId} + {@code authAsymId}
     * + {@code modelId} together against a real multi‑model structure, instead of a constant.
     */
    private static final int DEFAULT_MODEL_ID = 1;

    private RnaModelEnricher() {
        throw new UnsupportedOperationException("Utility class");
    }

    /**
     * Enriches a structure, generating the execution timestamp at call time.
     *
     * @param structure the already‑parsed structure to enrich
     * @param toolType  the tool that produced {@code structure} (determines the provenance's tool name)
     * @return the enriched view of {@code structure}
     */
    public static EnrichedRNASecondaryStructure enrich(ExtendedRNASecondaryStructure structure, ToolType toolType) {
        return enrich(structure, toolType, Instant.now().toString());
    }

    /**
     * Enriches a structure using an explicit execution timestamp (mainly for testing, so
     * assertions do not depend on wall‑clock time).
     *
     * @param structure     the already‑parsed structure to enrich
     * @param toolType      the tool that produced {@code structure} (determines the provenance's tool name)
     * @param executionDate the timestamp to record in every produced {@link AnalysisProvenance}
     * @return the enriched view of {@code structure}
     */
    public static EnrichedRNASecondaryStructure enrich(
        ExtendedRNASecondaryStructure structure,
        ToolType toolType,
        String executionDate
    ) {
        return enrichInternal(structure, toolType, null, executionDate);
    }

    /**
     * Enriches a structure that was aligned to a reference (see {@code ReferenceReindexer}), generating the
     * execution timestamp at call time. Besides what {@link #enrich(ExtendedRNASecondaryStructure, ToolType)}
     * gives, the result has the table of all the residues of the reference
     * ({@link EnrichedRNASecondaryStructure#getReferenceResidues()}).
     *
     * @param structure the already‑parsed and aligned structure to enrich
     * @param toolType  the tool that produced {@code structure}
     * @param reference the reference the structure was aligned to
     * @return the enriched view of {@code structure}, with the residues of the reference
     * @see #enrich(ExtendedRNASecondaryStructure, ToolType, ChainReference, String)
     */
    public static EnrichedRNASecondaryStructure enrich(
        ExtendedRNASecondaryStructure structure,
        ToolType toolType,
        ChainReference reference
    ) {
        return enrich(structure, toolType, reference, Instant.now().toString());
    }

    /**
     * Enriches a structure that was aligned to a reference, with an explicit execution timestamp.
     *
     * <p>The residue table of the result has one entry for every position {@code 1..N} of the reference
     * (key = position − 1). For a position that an interaction references, the entry is the very same
     * {@link ResidueId} instance that {@link EnrichedRNASecondaryStructure#getResidueByPosition()} holds. For any
     * other position, a new {@link ResidueId} is built from the reference residue
     * ({@link ReferenceReindexer#residueIdBuilder(ReferenceResidue, ChainReference)}): author chain, author number
     * and insertion code of the reference ({@code authSeqId} is {@code null} for a residue without coordinates, and
     * there is no {@code pos + 1} fallback, which applies only to the residues of the pairs without a reference),
     * residue name, label fields, plus {@code pdbId} from the structure header and {@code modelId} like the
     * other residues of the document (the model of the first residue with interactions, otherwise the default).
     *
     * @param structure     the already‑parsed and aligned structure to enrich
     * @param toolType      the tool that produced {@code structure}
     * @param reference     the reference the structure was aligned to
     * @param executionDate the timestamp to record in every produced {@link AnalysisProvenance}
     * @return the enriched view of {@code structure}, with the residues of the reference
     */
    public static EnrichedRNASecondaryStructure enrich(
        ExtendedRNASecondaryStructure structure,
        ToolType toolType,
        ChainReference reference,
        String executionDate
    ) {
        if (reference == null) {
            throw new NullPointerException("reference");
        }
        return enrichInternal(structure, toolType, reference, executionDate);
    }

    private static EnrichedRNASecondaryStructure enrichInternal(
        ExtendedRNASecondaryStructure structure,
        ToolType toolType,
        ChainReference reference,
        String executionDate
    ) {
        Map<String, String> headerInfo = structure.getHeaderInfo();
        String toolVersion = headerInfo.get(TOOL_VERSION_HEADER);

        AnalysisProvenance basePairProvenance = buildProvenance(toolType, toolVersion, executionDate, "base-pair");
        AnalysisProvenance stackingProvenance = buildProvenance(toolType, toolVersion, executionDate, "stacking");
        AnalysisProvenance tripleProvenance = buildProvenance(toolType, toolVersion, executionDate, "base-triple");
        // Document-level provenance (JSON/RNAML export task #17): unlike the three above, this
        // is not tied to an interaction's annotationType, so it is built and retained even when
        // the structure has zero interactions of every kind (toolType and executionDate are
        // always known at this point, independently of what structure.getPairs() contains).
        AnalysisProvenance documentProvenance = buildProvenance(toolType, toolVersion, executionDate, null);

        List<BasePairInteraction> basePairInteractions = new ArrayList<>();
        List<StackingInteraction> stackingInteractions = new ArrayList<>();
        // Position -> resolved identity, and position -> pairing partners (WP5 task #8 input):
        // only genuine, classified base-pairing interactions count as an "edge" for triple
        // derivation — STACKING (a different kind of interaction) and UNKNOWN (unclassifiable)
        // are excluded, matching the criterion validated against real data for all seven tools.
        Map<Integer, ResidueId> residueByPosition = new TreeMap<>();
        Map<Integer, Set<Integer>> pairingAdjacency = new TreeMap<>();

        for (Pair pair : structure.getPairs()) {
            // computeIfAbsent (not putIfAbsent after two unconditional resolveResidueId calls):
            // the first pair to touch a given position resolves and stores its ResidueId; every
            // later pair referencing the same position reuses that exact instance instead of
            // resolving an equal-but-distinct one. This makes residueByPosition a reliable
            // reverse index (by reference) from a ResidueId held by any interaction back to its
            // position — needed by the JSON/RNAML exporters — without requiring ResidueId to
            // define equals()/hashCode().
            ResidueId first = residueByPosition.computeIfAbsent(pair.getPos1(), pos -> resolveResidueId(pair, true, headerInfo));
            ResidueId second = residueByPosition.computeIfAbsent(pair.getPos2(), pos -> resolveResidueId(pair, false, headerInfo));

            if (pair.getType() == BondType.STACKING) {
                stackingInteractions.add(
                    new StackingInteraction.Builder()
                        .setProvenance(stackingProvenance)
                        .setFirstResidue(first)
                        .setSecondResidue(second)
                        .setTopology(pair.getStackingTopology())
                        .build()
                );
            } else {
                basePairInteractions.add(
                    new BasePairInteraction.Builder()
                        .setProvenance(basePairProvenance)
                        .setFirstResidue(first)
                        .setSecondResidue(second)
                        .setCisTransOrientation(cisTransOf(pair.getType()))
                        .setNormalizedFamily(pair.getType())
                        .setFirstEdge(pair.getFirstEdge())
                        .setSecondEdge(pair.getSecondEdge())
                        .setStrandOrientation(pair.getStrandOrientation())
                        .setSaengerClassification(pair.getSaengerClassification())
                        .build()
                );
                if (pair.getType() != BondType.UNKNOWN) {
                    pairingAdjacency.computeIfAbsent(pair.getPos1(), k -> new TreeSet<>()).add(pair.getPos2());
                    pairingAdjacency.computeIfAbsent(pair.getPos2(), k -> new TreeSet<>()).add(pair.getPos1());
                }
            }
        }

        List<BaseTripleInteraction> baseTripleInteractions = deriveBaseTriples(
            pairingAdjacency,
            residueByPosition,
            tripleProvenance
        );

        return new EnrichedRNASecondaryStructure.Builder()
            .setSource(structure)
            .setBasePairInteractions(basePairInteractions)
            .setStackingInteractions(stackingInteractions)
            .setBaseTripleInteractions(baseTripleInteractions)
            .setResidueByPosition(residueByPosition)
            .setReferenceResidues(reference == null ? Map.of() : referenceResidues(reference, residueByPosition, headerInfo))
            .setProvenance(documentProvenance)
            .build();
    }

    /**
     * The residue table of a reference: one {@link ResidueId} for every position, the same instance as in
     * {@code residueByPosition} where an interaction references the position.
     */
    private static Map<Integer, ResidueId> referenceResidues(
        ChainReference reference,
        Map<Integer, ResidueId> residueByPosition,
        Map<String, String> headerInfo
    ) {
        // Same rule as the residues of the pairs: the model of the document is the one of the residues
        // already resolved, the default when there is none
        Integer modelId = DEFAULT_MODEL_ID;
        if (!residueByPosition.isEmpty()) {
            // residueByPosition is sorted by position: the first value is the first residue with interactions
            Integer first = residueByPosition.values().iterator().next().getModelId();
            if (first != null) modelId = first;
        }
        String pdbId = headerInfo.get(PDB_ID_HEADER);

        Map<Integer, ResidueId> table = new TreeMap<>();
        for (ReferenceResidue residue : reference.residues()) {
            int key = residue.position() - 1;
            ResidueId interactionResidue = residueByPosition.get(key);
            table.put(
                key,
                interactionResidue != null
                    ? interactionResidue
                    : ReferenceReindexer.residueIdBuilder(residue, reference).setPdbId(pdbId).setModelId(modelId).build()
            );
        }
        return table;
    }

    /**
     * Derives base triples from the base‑pairing adjacency graph (WP5 task #8): for every
     * residue ("pivot") with at least two pairing partners, every unordered pair of its
     * partners forms a candidate triple — the two edges to the pivot are already 2 of the 3
     * possible pairs required by the "at least 2 of 3" criterion, regardless of whether the
     * third edge (between the two partners) also exists.
     *
     * <p>The same triple can be reached from more than one pivot (e.g. if all three residues
     * are mutually paired), so candidates are deduplicated on their sorted position triple
     * before being built.
     *
     * <p>None of the seven supported tools report explicit triples today, so every triple
     * produced here has {@code confirmedByTool = false} and {@code derivedFromPairs = true}.
     *
     * @param pairingAdjacency  position → set of positions it forms a classified (non‑stacking,
     *                          non‑{@link BondType#UNKNOWN}) base pair with
     * @param residueByPosition position → resolved {@link ResidueId}, covering every position
     *                          that appears in {@code pairingAdjacency}
     * @param provenance        the provenance to attach to every produced triple
     * @return the derived triples, in a deterministic but unspecified order
     */
    private static List<BaseTripleInteraction> deriveBaseTriples(
        Map<Integer, Set<Integer>> pairingAdjacency,
        Map<Integer, ResidueId> residueByPosition,
        AnalysisProvenance provenance
    ) {
        List<BaseTripleInteraction> triples = new ArrayList<>();
        Set<String> seenTriples = new HashSet<>();

        for (Map.Entry<Integer, Set<Integer>> entry : pairingAdjacency.entrySet()) {
            int pivot = entry.getKey();
            List<Integer> partners = new ArrayList<>(entry.getValue());

            for (int i = 0; i < partners.size(); i++) {
                for (int j = i + 1; j < partners.size(); j++) {
                    int[] triple = { pivot, partners.get(i), partners.get(j) };
                    Arrays.sort(triple);

                    String key = triple[0] + "_" + triple[1] + "_" + triple[2];
                    if (!seenTriples.add(key)) continue;

                    triples.add(
                        new BaseTripleInteraction.Builder()
                            .setProvenance(provenance)
                            .setResidues(
                                List.of(
                                    residueByPosition.get(triple[0]),
                                    residueByPosition.get(triple[1]),
                                    residueByPosition.get(triple[2])
                                )
                            )
                            .setConfirmedByTool(false)
                            .setDerivedFromPairs(true)
                            .build()
                    );
                }
            }
        }

        return triples;
    }

    private static AnalysisProvenance buildProvenance(
        ToolType toolType,
        String toolVersion,
        String executionDate,
        String annotationType
    ) {
        return new AnalysisProvenance.Builder()
            .setToolName(toolType.name())
            .setToolVersion(toolVersion)
            .setExecutionDate(executionDate)
            .setAnnotationType(annotationType)
            .build();
    }

    private static String cisTransOf(BondType type) {
        if (type.isCis()) return "cis";
        if (type.isTrans()) return "trans";
        return null;
    }

    /**
     * Resolves the {@link ResidueId} for one side of a pair: starts from what the listener
     * already populated on the {@link Pair} (if any), falling back field‑by‑field — not
     * all‑or‑nothing — to a position/nucleotide‑derived default for {@code authSeqId}/
     * {@code residueName}, and to structure‑level {@code headerInfo} for {@code authAsymId}/
     * {@code pdbId}, whenever the listener left that specific field unset (this is how FR3D's
     * structure‑level "Chain ID"/"PDB ID" reach {@link ResidueId} without any FR3D‑specific
     * branching here, and how a listener that only sets e.g. {@code authAsymId} still gets a
     * sensible {@code residueName} in the meantime). {@code modelId} follows the same
     * field‑by‑field fallback but to a fixed constant ({@link #DEFAULT_MODEL_ID}) rather than a
     * derived value — see that constant's Javadoc for why (WP4 task #9). {@code labelAsymId} and
     * {@code labelSeqId} are copied as they are (or stay {@code null}), with no fallback: any
     * derived value would be invented.
     */
    private static ResidueId resolveResidueId(Pair pair, boolean first, Map<String, String> headerInfo) {
        ResidueId base = first ? pair.getResidue1() : pair.getResidue2();
        int pos = first ? pair.getPos1() : pair.getPos2();
        String nucleotide = first ? pair.getNucleotide1() : pair.getNucleotide2();

        String pdbId = base != null ? base.getPdbId() : null;
        Integer modelId = (base != null && base.getModelId() != null) ? base.getModelId() : DEFAULT_MODEL_ID;
        String authAsymId = base != null ? base.getAuthAsymId() : null;
        Integer authSeqId = (base != null && base.getAuthSeqId() != null) ? base.getAuthSeqId() : (pos + 1);
        String insertionCode = base != null ? base.getInsertionCode() : null;
        String residueName = (base != null && base.getResidueName() != null) ? base.getResidueName() : nucleotide;
        String labelAsymId = base != null ? base.getLabelAsymId() : null;
        Integer labelSeqId = base != null ? base.getLabelSeqId() : null;

        if (authAsymId == null) authAsymId = headerInfo.get(CHAIN_ID_HEADER);
        if (pdbId == null) pdbId = headerInfo.get(PDB_ID_HEADER);

        return new ResidueId.Builder()
            .setPdbId(pdbId)
            .setModelId(modelId)
            .setAuthAsymId(authAsymId)
            .setAuthSeqId(authSeqId)
            .setInsertionCode(insertionCode)
            .setResidueName(residueName)
            .setLabelAsymId(labelAsymId)
            .setLabelSeqId(labelSeqId)
            .build();
    }
}
