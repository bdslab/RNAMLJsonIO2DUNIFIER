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

import java.util.List;

/**
 * A base triple: three residues where at least two of the three possible pairwise
 * interactions exist.
 *
 * <p>None of the seven supported tools report base triples explicitly today, so every
 * triple produced by this session's enrichment logic has {@link #isConfirmedByTool()}
 * {@code == false} and {@link #isDerivedFromPairs()} {@code == true}. Should a tool start
 * reporting triples explicitly in the future, {@link #markConfirmed()} provides the hook to
 * flag a derived triple as tool‑confirmed without changing the derivation algorithm.
 *
 * <p>Instances are immutable; a {@link Builder} is provided for construction.
 *
 * @author Leonardo Castignani
 * @see BasePairInteraction
 */
public final class BaseTripleInteraction extends Interaction {

    private final List<ResidueId> residues;
    private final boolean confirmedByTool;
    private final boolean derivedFromPairs;

    private BaseTripleInteraction(Builder builder) {
        super(builder.provenance);
        this.residues = List.copyOf(builder.residues);
        this.confirmedByTool = builder.confirmedByTool;
        this.derivedFromPairs = builder.derivedFromPairs;
    }

    /**
     * Returns the three residues that make up this triple.
     *
     * @return an immutable list of exactly three {@link ResidueId} instances
     */
    public List<ResidueId> getResidues() {
        return residues;
    }

    /**
     * Returns whether the source tool explicitly reported this triple.
     *
     * @return {@code true} if confirmed by the tool, {@code false} if only derived
     */
    public boolean isConfirmedByTool() {
        return confirmedByTool;
    }

    /**
     * Returns whether this triple was derived from the pairwise base‑pair interactions
     * rather than read directly from the tool's output.
     *
     * @return {@code true} if derived from pairs
     */
    public boolean isDerivedFromPairs() {
        return derivedFromPairs;
    }

    /**
     * Returns a copy of this triple with {@link #isConfirmedByTool()} set to {@code true},
     * leaving this instance unchanged.
     *
     * @return a new {@code BaseTripleInteraction} identical to this one but tool‑confirmed
     */
    public BaseTripleInteraction markConfirmed() {
        return new Builder()
            .setProvenance(getProvenance())
            .setResidues(residues)
            .setConfirmedByTool(true)
            .setDerivedFromPairs(derivedFromPairs)
            .build();
    }

    /**
     * Builder class for {@link BaseTripleInteraction}.
     */
    public static class Builder {

        private AnalysisProvenance provenance;
        private List<ResidueId> residues;
        private boolean confirmedByTool;
        private boolean derivedFromPairs;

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
         * Sets the three residues of the triple.
         *
         * @param residues exactly three {@link ResidueId} instances
         * @return this builder
         */
        public Builder setResidues(List<ResidueId> residues) {
            this.residues = residues;
            return this;
        }

        /**
         * Sets whether the source tool explicitly reported this triple.
         *
         * @param confirmedByTool {@code true} if tool‑confirmed
         * @return this builder
         */
        public Builder setConfirmedByTool(boolean confirmedByTool) {
            this.confirmedByTool = confirmedByTool;
            return this;
        }

        /**
         * Sets whether this triple was derived from pairwise interactions.
         *
         * @param derivedFromPairs {@code true} if derived from pairs
         * @return this builder
         */
        public Builder setDerivedFromPairs(boolean derivedFromPairs) {
            this.derivedFromPairs = derivedFromPairs;
            return this;
        }

        /**
         * Builds the {@link BaseTripleInteraction} instance.
         *
         * @return a new immutable {@code BaseTripleInteraction}
         * @throws IllegalStateException if the residue list does not contain exactly three entries
         */
        public BaseTripleInteraction build() {
            if (residues == null || residues.size() != 3) {
                throw new IllegalStateException("A base triple must have exactly three residues");
            }
            return new BaseTripleInteraction(this);
        }
    }
}
