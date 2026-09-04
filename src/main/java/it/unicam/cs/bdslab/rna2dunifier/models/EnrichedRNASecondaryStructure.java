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

package it.unicam.cs.bdslab.rna2dunifier.models;

import java.util.List;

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

    private EnrichedRNASecondaryStructure(Builder builder) {
        this.source = builder.source;
        this.basePairInteractions = List.copyOf(builder.basePairInteractions);
        this.stackingInteractions = List.copyOf(builder.stackingInteractions);
        this.baseTripleInteractions = List.copyOf(builder.baseTripleInteractions);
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
     * Builder class for {@link EnrichedRNASecondaryStructure}.
     */
    public static class Builder {

        private ExtendedRNASecondaryStructure source;
        private List<BasePairInteraction> basePairInteractions = List.of();
        private List<StackingInteraction> stackingInteractions = List.of();
        private List<BaseTripleInteraction> baseTripleInteractions = List.of();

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
         * Builds the {@link EnrichedRNASecondaryStructure} instance.
         *
         * @return a new immutable {@code EnrichedRNASecondaryStructure}
         */
        public EnrichedRNASecondaryStructure build() {
            return new EnrichedRNASecondaryStructure(this);
        }
    }
}
