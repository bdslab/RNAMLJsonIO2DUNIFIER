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

/**
 * A stacking interaction between two residues.
 *
 * <p>Built from {@link Pair} entries whose {@link BondType} is {@link BondType#STACKING} —
 * data already present in {@link ExtendedRNASecondaryStructure#getPairs()} today, but
 * excluded from {@code BpseqExporter}'s extended BPSEQ columns (which only cover the
 * 12 Leontis‑Westhof families). This class is where that data is finally kept instead of
 * discarded.
 *
 * <p>Instances are immutable; a {@link Builder} is provided for construction.
 *
 * @author Leonardo Castignani
 * @see BasePairInteraction
 * @see BaseTripleInteraction
 */
public final class StackingInteraction extends Interaction {

    private final ResidueId firstResidue;
    private final ResidueId secondResidue;
    private final String topology;

    private StackingInteraction(Builder builder) {
        super(builder.provenance);
        this.firstResidue = builder.firstResidue;
        this.secondResidue = builder.secondResidue;
        this.topology = builder.topology;
    }

    /**
     * Returns the identity of the first residue of the stack.
     *
     * @return the first residue's {@link ResidueId}
     */
    public ResidueId getFirstResidue() {
        return firstResidue;
    }

    /**
     * Returns the identity of the second residue of the stack.
     *
     * @return the second residue's {@link ResidueId}
     */
    public ResidueId getSecondResidue() {
        return secondResidue;
    }

    /**
     * Returns the topology of this stacking interaction, verbatim as reported by the source
     * tool — e.g. {@code "upward"}, {@code "downward"}, {@code "outward"}, or {@code "inward"}
     * (RNAPDBee terminology; WP4 task #13). mc‑annotate only today: it is the only one of the
     * seven tools that reports a per‑stack topology; confirmed by direct inspection of every
     * other tool's real sample data. Describes the relative orientation of the two stacked
     * bases' rings — <strong>not</strong> coaxial stacking between helices, which the relator
     * has explicitly excluded from this model as determinable downstream from individual
     * stacking interactions like this one.
     *
     * @return the raw stacking topology, or {@code null} if the source tool does not report
     *         one for this stacking interaction
     */
    public String getTopology() {
        return topology;
    }

    /**
     * Returns whether the two residues belong to different chains.
     * Computed on demand from {@link ResidueId#getAuthAsymId()} rather than stored,
     * to avoid the two ever falling out of sync.
     *
     * @return {@code true}/{@code false} if both residues report a chain identifier,
     *         or {@code null} if chain information is not available for either residue
     *         (e.g. Barnaba, RNApolis)
     */
    public Boolean isInterChain() {
        return BasePairInteraction.computeInterChain(firstResidue, secondResidue);
    }

    /**
     * Builder class for {@link StackingInteraction}.
     */
    public static class Builder {

        private AnalysisProvenance provenance;
        private ResidueId firstResidue;
        private ResidueId secondResidue;
        private String topology;

        /**
         * Sets the provenance of this interaction.
         *
         * @param provenance the {@link AnalysisProvenance}
         * @return this builder
         */
        public Builder setProvenance(AnalysisProvenance provenance) {
            this.provenance = provenance;
            return this;
        }

        /**
         * Sets the first residue.
         *
         * @param firstResidue the first residue's identity
         * @return this builder
         */
        public Builder setFirstResidue(ResidueId firstResidue) {
            this.firstResidue = firstResidue;
            return this;
        }

        /**
         * Sets the second residue.
         *
         * @param secondResidue the second residue's identity
         * @return this builder
         */
        public Builder setSecondResidue(ResidueId secondResidue) {
            this.secondResidue = secondResidue;
            return this;
        }

        /**
         * Sets the topology of this stacking interaction, verbatim as reported by the source
         * tool (WP4 task #13).
         *
         * @param topology e.g. {@code "upward"}, {@code "downward"}, {@code "outward"}, or
         *                 {@code "inward"}
         * @return this builder
         */
        public Builder setTopology(String topology) {
            this.topology = topology;
            return this;
        }

        /**
         * Builds the {@link StackingInteraction} instance.
         *
         * @return a new immutable {@code StackingInteraction}
         */
        public StackingInteraction build() {
            return new StackingInteraction(this);
        }
    }
}
