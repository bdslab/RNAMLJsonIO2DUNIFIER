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
 * A base‑pair interaction between two residues, enriched with the metadata that
 * {@link Pair} cannot carry without breaking backward compatibility (residue identity,
 * cis/trans orientation as an explicit string, the tool's original interaction label).
 *
 * <p><strong>WP4 task #10:</strong> {@link #getFirstEdge()}/{@link #getSecondEdge()} record
 * which Leontis‑Westhof edge each residue actually uses, preserving the association that
 * {@link #getNormalizedFamily()} alone cannot: {@link BondType#fromString} canonicalises a
 * pair's raw edge order (e.g. {@code "SW"} → {@code "WS"}) to resolve the symmetric 12‑family
 * classification, which silently discards which residue had which edge for any non‑canonical‑
 * order input — a real, observed case (e.g. FR3D's {@code "bp": "cSW"}, x3dna‑DSSR's
 * {@code "LW": "cHW"}). These two fields are populated directly from each listener's own raw
 * edge characters, from the same point where they already exist before that canonicalisation,
 * so {@link #getNormalizedFamily()}'s value is completely unaffected — unlike BPSEQE, which
 * has no way to keep this association at all.
 *
 * <p>Instances are immutable; a {@link Builder} is provided for construction.
 *
 * @author Leonardo Castignani
 * @see StackingInteraction
 * @see BaseTripleInteraction
 */
public final class BasePairInteraction extends Interaction {

    private final ResidueId firstResidue;
    private final ResidueId secondResidue;
    private final String cisTransOrientation;
    private final BondType normalizedFamily;
    private final String originalLabel;
    private final String firstEdge;
    private final String secondEdge;
    private final String strandOrientation;
    private final String saengerClassification;

    private BasePairInteraction(Builder builder) {
        super(builder.provenance);
        this.firstResidue = builder.firstResidue;
        this.secondResidue = builder.secondResidue;
        this.cisTransOrientation = builder.cisTransOrientation;
        this.normalizedFamily = builder.normalizedFamily;
        this.originalLabel = builder.originalLabel;
        this.firstEdge = builder.firstEdge;
        this.secondEdge = builder.secondEdge;
        this.strandOrientation = builder.strandOrientation;
        this.saengerClassification = builder.saengerClassification;
    }

    /**
     * Returns the identity of the first residue of the pair.
     *
     * @return the first residue's {@link ResidueId}
     */
    public ResidueId getFirstResidue() {
        return firstResidue;
    }

    /**
     * Returns the identity of the second residue of the pair.
     *
     * @return the second residue's {@link ResidueId}
     */
    public ResidueId getSecondResidue() {
        return secondResidue;
    }

    /**
     * Returns the cis/trans orientation of the pair, as {@code "cis"} or {@code "trans"}.
     * Derived from {@link #getNormalizedFamily()} (the {@code c}/{@code t} prefix of the
     * Leontis‑Westhof family); {@code null} for {@link BondType#UNKNOWN}.
     *
     * @return {@code "cis"}, {@code "trans"}, or {@code null}
     */
    public String getCisTransOrientation() {
        return cisTransOrientation;
    }

    /**
     * Returns the normalised Leontis‑Westhof bond family for this pair.
     *
     * @return the {@link BondType}
     */
    public BondType getNormalizedFamily() {
        return normalizedFamily;
    }

    /**
     * Returns the interaction label as reported verbatim by the source tool
     * (e.g. x3dna‑DSSR's {@code "name"} field, such as {@code "WC"} or {@code "Wobble"}).
     *
     * @return the original label, or {@code null} if the source tool does not report one
     */
    public String getOriginalLabel() {
        return originalLabel;
    }

    /**
     * Returns the raw Leontis‑Westhof edge used by {@link #getFirstResidue()}, exactly as
     * reported by the source tool — {@code "W"}, {@code "H"}, or {@code "S"} — without the
     * canonicalising reorder {@link #getNormalizedFamily()} applies (WP4 task #10).
     *
     * @return {@code "W"}, {@code "H"}, {@code "S"}, or {@code null} if the source tool does
     *         not report a recognisable edge for this residue
     */
    public String getFirstEdge() {
        return firstEdge;
    }

    /**
     * Returns the raw Leontis‑Westhof edge used by {@link #getSecondResidue()}. See
     * {@link #getFirstEdge()} for the full semantics.
     *
     * @return {@code "W"}, {@code "H"}, {@code "S"}, or {@code null} if not available
     */
    public String getSecondEdge() {
        return secondEdge;
    }

    /**
     * Returns the pair's strand orientation, verbatim as reported by the source tool — e.g.
     * {@code "antiparallel"} or {@code "parallel"} (WP4 task #11; mc‑annotate only today, from
     * its {@code ORIENTATION} grammar token). Unlike {@link #getFirstEdge()}/
     * {@link #getSecondEdge()}, this is a single, pair‑level value, not one per residue.
     *
     * @return the raw strand orientation, or {@code null} if the source tool does not report
     *         one for this pair
     */
    public String getStrandOrientation() {
        return strandOrientation;
    }

    /**
     * Returns the pair's Saenger classification, verbatim as reported by the source tool (WP4
     * task #12; only RNAview, mc‑annotate, and x3dna‑DSSR report one) — e.g. {@code "XIX"}
     * (RNAview/mc‑annotate) or {@code "19-XIX"} (x3dna‑DSSR). Each tool's own raw format is
     * preserved as‑is, with no reformatting or cross‑tool harmonisation, and no Saenger value
     * is ever derived from {@link #getNormalizedFamily()} — the two are distinct taxonomies.
     *
     * @return the raw Saenger classification, or {@code null} if the source tool does not
     *         report one for this pair
     */
    public String getSaengerClassification() {
        return saengerClassification;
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
        return computeInterChain(firstResidue, secondResidue);
    }

    static Boolean computeInterChain(ResidueId firstResidue, ResidueId secondResidue) {
        String chain1 = firstResidue != null ? firstResidue.getAuthAsymId() : null;
        String chain2 = secondResidue != null ? secondResidue.getAuthAsymId() : null;
        if (chain1 == null || chain2 == null) return null;
        return !chain1.equals(chain2);
    }

    /**
     * Builder class for {@link BasePairInteraction}.
     */
    public static class Builder {

        private AnalysisProvenance provenance;
        private ResidueId firstResidue;
        private ResidueId secondResidue;
        private String cisTransOrientation;
        private BondType normalizedFamily;
        private String originalLabel;
        private String firstEdge;
        private String secondEdge;
        private String strandOrientation;
        private String saengerClassification;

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
         * Sets the cis/trans orientation.
         *
         * @param cisTransOrientation {@code "cis"} or {@code "trans"}
         * @return this builder
         */
        public Builder setCisTransOrientation(String cisTransOrientation) {
            this.cisTransOrientation = cisTransOrientation;
            return this;
        }

        /**
         * Sets the normalised Leontis‑Westhof family.
         *
         * @param normalizedFamily the {@link BondType}
         * @return this builder
         */
        public Builder setNormalizedFamily(BondType normalizedFamily) {
            this.normalizedFamily = normalizedFamily;
            return this;
        }

        /**
         * Sets the tool's original interaction label.
         *
         * @param originalLabel the raw label reported by the source tool
         * @return this builder
         */
        public Builder setOriginalLabel(String originalLabel) {
            this.originalLabel = originalLabel;
            return this;
        }

        /**
         * Sets the raw (non‑canonicalised) Leontis‑Westhof edge used by the first residue
         * (WP4 task #10).
         *
         * @param firstEdge {@code "W"}, {@code "H"}, or {@code "S"}
         * @return this builder
         */
        public Builder setFirstEdge(String firstEdge) {
            this.firstEdge = firstEdge;
            return this;
        }

        /**
         * Sets the raw (non‑canonicalised) Leontis‑Westhof edge used by the second residue
         * (WP4 task #10).
         *
         * @param secondEdge {@code "W"}, {@code "H"}, or {@code "S"}
         * @return this builder
         */
        public Builder setSecondEdge(String secondEdge) {
            this.secondEdge = secondEdge;
            return this;
        }

        /**
         * Sets the pair's strand orientation, verbatim as reported by the source tool (WP4
         * task #11).
         *
         * @param strandOrientation e.g. {@code "antiparallel"} or {@code "parallel"}
         * @return this builder
         */
        public Builder setStrandOrientation(String strandOrientation) {
            this.strandOrientation = strandOrientation;
            return this;
        }

        /**
         * Sets the pair's Saenger classification, verbatim as reported by the source tool
         * (WP4 task #12).
         *
         * @param saengerClassification e.g. {@code "XIX"} or {@code "19-XIX"}
         * @return this builder
         */
        public Builder setSaengerClassification(String saengerClassification) {
            this.saengerClassification = saengerClassification;
            return this;
        }

        /**
         * Builds the {@link BasePairInteraction} instance.
         *
         * @return a new immutable {@code BasePairInteraction}
         */
        public BasePairInteraction build() {
            return new BasePairInteraction(this);
        }
    }
}
