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

package it.unicam.cs.bdslab.rna2dunifier.models;

import java.util.Collections;
import java.util.List;
import java.util.Map;
import java.util.SortedMap;
import java.util.TreeMap;

/**
 * A richer view of an {@link ExtendedRNASecondaryStructure}, adding base‑pair, stacking,
 * and base‑triple interactions enriched with residue identity and provenance metadata.
 *
 * <p>This class does not replace {@link ExtendedRNASecondaryStructure}: it wraps the
 * original structure (see {@link #getSource()}) and adds the new interaction lists
 * alongside it, so existing code that only needs {@code sequence}/{@code pairs}/
 * {@code canonical}/{@code headerInfo} keeps using the original class unchanged.
 *
 * <p>Instances are produced by
 * {@code it.unicam.cs.bdslab.rna2dunifier.enrichment.RnaModelEnricher}, not constructed
 * directly from parsed data; a {@link Builder} is provided for that purpose and for testing.
 *
 * @author Leonardo Castignani
 * @see ExtendedRNASecondaryStructure
 * @see BasePairInteraction
 * @see StackingInteraction
 * @see BaseTripleInteraction
 */
public final class EnrichedRNASecondaryStructure {

    private final ExtendedRNASecondaryStructure source;
    private final List<BasePairInteraction> basePairInteractions;
    private final List<StackingInteraction> stackingInteractions;
    private final List<BaseTripleInteraction> baseTripleInteractions;
    private final SortedMap<Integer, ResidueId> residueByPosition;
    private final SortedMap<Integer, ResidueId> referenceResidues;
    private final AnalysisProvenance provenance;

    private EnrichedRNASecondaryStructure(Builder builder) {
        this.source = builder.source;
        this.basePairInteractions = List.copyOf(builder.basePairInteractions);
        this.stackingInteractions = List.copyOf(builder.stackingInteractions);
        this.baseTripleInteractions = List.copyOf(builder.baseTripleInteractions);
        this.residueByPosition = Collections.unmodifiableSortedMap(new TreeMap<>(builder.residueByPosition));
        this.referenceResidues = Collections.unmodifiableSortedMap(new TreeMap<>(builder.referenceResidues));
        this.provenance = builder.provenance;
    }

    /**
     * Returns the original structure this enriched view was built from, unchanged.
     * Use it to access {@code sequence}, {@code pairs}, {@code canonical}, and
     * {@code headerInfo} exactly as {@code BpseqExporter} and existing code expect.
     *
     * @return the original {@link ExtendedRNASecondaryStructure}
     */
    public ExtendedRNASecondaryStructure getSource() {
        return source;
    }

    /**
     * Returns the base‑pair interactions (all non‑stacking {@link Pair} entries, including
     * the 12 Leontis‑Westhof families and {@link BondType#UNKNOWN}), enriched with residue
     * identity and provenance.
     *
     * @return an immutable list of {@link BasePairInteraction}
     */
    public List<BasePairInteraction> getBasePairInteractions() {
        return basePairInteractions;
    }

    /**
     * Returns the stacking interactions ({@link Pair} entries with
     * {@link BondType#STACKING}), enriched with residue identity and provenance.
     *
     * @return an immutable list of {@link StackingInteraction}
     */
    public List<StackingInteraction> getStackingInteractions() {
        return stackingInteractions;
    }

    /**
     * Returns the base triples derived from the base‑pair interactions (see
     * {@link BaseTripleInteraction}).
     *
     * @return an immutable list of {@link BaseTripleInteraction}
     */
    public List<BaseTripleInteraction> getBaseTripleInteractions() {
        return baseTripleInteractions;
    }

    /**
     * Returns the position → residue identity map built during enrichment
     * ({@code RnaModelEnricher.enrich()}), covering every position referenced by at least one
     * interaction — exactly the residues that also appear in {@link #getBasePairInteractions()},
     * {@link #getStackingInteractions()}, and {@link #getBaseTripleInteractions()}.
     *
     * <p>Keys are the same 0‑based internal ordinal as {@link Pair#getPos1()}/
     * {@link Pair#getPos2()} (add 1 for the 1‑based "position" used by {@code BpseqExporter}
     * and by the JSON export schema). The map is sorted by position, ascending.
     *
     * <p>For every interaction built by {@code RnaModelEnricher}, the {@link ResidueId} instance
     * stored here for a given position is the exact same object reference as the one returned by
     * that interaction's residue getter (e.g. {@link BasePairInteraction#getFirstResidue()}) —
     * {@code RnaModelEnricher} resolves a position's identity once and reuses that instance for
     * every later interaction that references the same position, rather than creating an
     * equal‑but-distinct {@link ResidueId} each time. An exporter can therefore recover a
     * residue's position from an interaction by looking it up here with reference equality
     * (e.g. an {@link java.util.IdentityHashMap}), with no need for {@code ResidueId} to define
     * {@code equals()}/{@code hashCode()}.
     *
     * @return an unmodifiable, position‑ascending map from 0‑based position to {@link ResidueId}
     */
    public SortedMap<Integer, ResidueId> getResidueByPosition() {
        return residueByPosition;
    }

    /**
     * Returns the table of all the residues of the reference sequence, one for every position
     * {@code 1..N} of the reference chain, or an empty map when the structure was enriched without
     * a reference.
     *
     * <p>Keys follow the same convention as {@link #getResidueByPosition()}: the 0‑based position
     * (the 1‑based position of the reference minus one). The map is sorted by position, ascending, and
     * has no gaps. It includes the residues of the reference that have no coordinates: for them
     * {@link ResidueId#getAuthSeqId()} is {@code null} and {@link ResidueId#getLabelSeqId()} is
     * the position (when the reference has the full sequence).
     *
     * <p>For every position that is also in {@link #getResidueByPosition()}, the value is the exact
     * same {@link ResidueId} instance, so an exporter that looks residues up by reference equality
     * (see {@link #getResidueByPosition()}) works the same with this table. {@link #getResidueByPosition()}
     * keeps its meaning: it covers only the positions referenced by an interaction.
     *
     * @return an unmodifiable, position‑ascending map from 0‑based position to {@link ResidueId};
     *         empty without a reference
     */
    public SortedMap<Integer, ResidueId> getReferenceResidues() {
        return referenceResidues;
    }

    /**
     * Returns the document‑level provenance for this enriched structure: which tool produced it,
     * which version (if reported), and when the unification pipeline processed it.
     *
     * <p>Unlike {@link Interaction#getProvenance()} (one {@link AnalysisProvenance} per
     * interaction, carrying an {@code annotationType} that distinguishes base‑pair/stacking/
     * base‑triple), this is a single value for the whole document — a single tool run always
     * produces the same {@code toolName}/{@code toolVersion}/{@code executionDate} for every
     * interaction it reports, so this is the non‑redundant place to record it once. Always
     * non‑null: {@code RnaModelEnricher} builds it from the {@code ToolType} and execution
     * timestamp it is always given, independently of whether the structure has any interaction
     * at all.
     *
     * @return the document's {@link AnalysisProvenance}
     */
    public AnalysisProvenance getProvenance() {
        return provenance;
    }

    /**
     * Builder class for {@link EnrichedRNASecondaryStructure}.
     */
    public static class Builder {

        private ExtendedRNASecondaryStructure source;
        private List<BasePairInteraction> basePairInteractions = List.of();
        private List<StackingInteraction> stackingInteractions = List.of();
        private List<BaseTripleInteraction> baseTripleInteractions = List.of();
        private Map<Integer, ResidueId> residueByPosition = Map.of();
        private Map<Integer, ResidueId> referenceResidues = Map.of();
        private AnalysisProvenance provenance;

        /**
         * Sets the original structure this enriched view is built from.
         *
         * @param source the original {@link ExtendedRNASecondaryStructure}
         * @return this builder
         */
        public Builder setSource(ExtendedRNASecondaryStructure source) {
            this.source = source;
            return this;
        }

        /**
         * Sets the base‑pair interactions.
         *
         * @param basePairInteractions the list of base‑pair interactions
         * @return this builder
         */
        public Builder setBasePairInteractions(List<BasePairInteraction> basePairInteractions) {
            this.basePairInteractions = basePairInteractions;
            return this;
        }

        /**
         * Sets the stacking interactions.
         *
         * @param stackingInteractions the list of stacking interactions
         * @return this builder
         */
        public Builder setStackingInteractions(List<StackingInteraction> stackingInteractions) {
            this.stackingInteractions = stackingInteractions;
            return this;
        }

        /**
         * Sets the base‑triple interactions.
         *
         * @param baseTripleInteractions the list of base‑triple interactions
         * @return this builder
         */
        public Builder setBaseTripleInteractions(List<BaseTripleInteraction> baseTripleInteractions) {
            this.baseTripleInteractions = baseTripleInteractions;
            return this;
        }

        /**
         * Sets the position → residue identity map (see {@link #getResidueByPosition()}).
         *
         * @param residueByPosition 0‑based position → resolved {@link ResidueId}
         * @return this builder
         */
        public Builder setResidueByPosition(Map<Integer, ResidueId> residueByPosition) {
            this.residueByPosition = residueByPosition;
            return this;
        }

        /**
         * Sets the table of the residues of the reference sequence (see {@link #getReferenceResidues()}).
         * Not setting it means no reference: the table is empty.
         *
         * @param referenceResidues 0‑based position → {@link ResidueId}, for every position of the reference
         * @return this builder
         */
        public Builder setReferenceResidues(Map<Integer, ResidueId> referenceResidues) {
            this.referenceResidues = referenceResidues;
            return this;
        }

        /**
         * Sets the document‑level provenance (see {@link #getProvenance()}).
         *
         * @param provenance the document's {@link AnalysisProvenance}
         * @return this builder
         */
        public Builder setProvenance(AnalysisProvenance provenance) {
            this.provenance = provenance;
            return this;
        }

        /**
         * Builds the {@link EnrichedRNASecondaryStructure} instance.
         *
         * @return a new immutable {@code EnrichedRNASecondaryStructure}
         */
        public EnrichedRNASecondaryStructure build() {
            return new EnrichedRNASecondaryStructure(this);
        }
    }
}
