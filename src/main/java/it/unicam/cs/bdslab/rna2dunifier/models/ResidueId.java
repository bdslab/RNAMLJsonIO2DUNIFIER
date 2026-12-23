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

/**
 * Identifies a single residue. The {@code auth*} fields (chain, residue number, insertion
 * code, residue name) come from the output of the seven annotation tools, with the numbering
 * the tool reports. The {@code label*} fields ({@link #getLabelAsymId()},
 * {@link #getLabelSeqId()}) exist for the mmCIF reference numbering: no tool reports them, so
 * they are {@code null} unless the alignment onto a reference numbering fills them in.
 *
 * <p>Every field is optional: a tool may not report a given piece of information,
 * in which case the corresponding accessor returns {@code null} rather than an
 * invented default (see the project's data‑fidelity policy).
 *
 * <p>Instances are immutable; a {@link Builder} is provided for construction.
 *
 * @author Leonardo Castignani
 * @see Pair
 */
public final class ResidueId {

    private final String pdbId;
    private final Integer modelId;
    private final String authAsymId;
    private final Integer authSeqId;
    private final String insertionCode;
    private final String residueName;
    private final String labelAsymId;
    private final Integer labelSeqId;

    private ResidueId(Builder builder) {
        this.pdbId = builder.pdbId;
        this.modelId = builder.modelId;
        this.authAsymId = builder.authAsymId;
        this.authSeqId = builder.authSeqId;
        this.insertionCode = builder.insertionCode;
        this.residueName = builder.residueName;
        this.labelAsymId = builder.labelAsymId;
        this.labelSeqId = builder.labelSeqId;
    }

    /**
     * Returns the PDB identifier of the structure this residue belongs to.
     * Among the seven supported tools, only the JSON output of FR3D (the {@code pdb_id} field) and the "full" JSON
     * output of x3dna-DSSR ({@code metadata.str_id}) report it; the value is read from the structure's header
     * information when the residue is resolved.
     *
     * @return the PDB ID, or {@code null} if not reported by the source tool
     */
    public String getPdbId() {
        return pdbId;
    }

    /**
     * Returns the NMR model number this residue was observed in.
     *
     * <p>Among the output formats of the seven supported tools, only the text format of FR3D has a
     * dedicated model‑number field (in its unit ids), which {@code Fr3dTextListener} reads. The
     * other listeners do not set this field. One near‑miss is x3dna‑DSSR's "full" JSON output, whose {@code chains} object keys are
     * prefixed {@code "m<N>_"} (e.g. {@code "m1_chain_A"}); that was deliberately not parsed
     * into this field, since every available sample is a single‑model structure ({@code "m1_"}
     * only) and no dedicated field exists to read instead of deriving the number from that
     * compound key — the same "don't derive from an indirect source" reasoning applied to
     * {@link #getPdbId()} for RNAview's file‑path header.
     *
     * <p><strong>Without a reference</strong>: per the relator's 2026‑09‑07 decision, an
     * {@code EnrichedRNASecondaryStructure} produced by {@code RnaModelEnricher} always
     * resolves this to model {@code 1} when no listener set it (that is, for every format but the
     * text format of FR3D) — see {@code RnaModelEnricher.DEFAULT_MODEL_ID}. This is the sole "invented"
     * default authorised in this codebase; it is applied only at that enrichment step, not by
     * this class itself, so a {@code ResidueId} built directly (e.g. by a listener, or in a
     * test) is unaffected and can still be {@code null} here.
     *
     * <p><strong>With a reference</strong>, it is the model of the reference that was read
     * ({@code modelNumber}, 1-based, 1 when omitted), for every residue produced by the pipeline: the residues of
     * the pairs and the residues of the reference without interactions.
     *
     * @return the model number ({@code null} unless explicitly set here, resolved to 1 by
     *         {@code RnaModelEnricher} without a reference, or the model of the reference with one)
     */
    public Integer getModelId() {
        return modelId;
    }

    /**
     * Returns the chain identifier "as used" by the source tool (i.e. {@code auth_asym_id}
     * in mmCIF terms, not {@code label_asym_id}).
     *
     * @return the chain identifier, or {@code null} if the tool's output format has no
     *         dedicated chain token (RNApolis), if the token is not read (Barnaba: the second
     *         integer of each residue is not read, see {@code BarnabaCustomListener}), or if
     *         the value could not be parsed
     */
    public String getAuthAsymId() {
        return authAsymId;
    }

    /**
     * Returns the residue number exactly as reported by the source tool
     * (its own numbering convention, not the zero‑based internal index used by {@link Pair}).
     *
     * @return the residue number, or {@code null} if not available
     */
    public Integer getAuthSeqId() {
        return authSeqId;
    }

    /**
     * Returns the PDB insertion code, if the source tool reports one.
     * It is set by the listeners of x3dna‑DSSR (suffix {@code ^X} of the identifier), mc‑annotate (after a
     * dot, as in {@code A190.A}) and the text format of FR3D, and by the Barnaba listener when the file has a
     * residue map; the other listeners (the JSON format of FR3D, RNAview, RNApolis) do not set it. bpnet's format has an insertion code column, but it
     * always holds the literal {@code "?"} meaning "no insertion code", which the bpnet listener
     * does not store.
     *
     * @return the insertion code, or {@code null} if the residue has none or the tool does not report
     *         it (see {@link ExtendedRNASecondaryStructure#reportsInsertionCodes()})
     */
    public String getInsertionCode() {
        return insertionCode;
    }

    /**
     * Returns the residue's chemical identity code exactly as reported by the source tool,
     * <strong>not</strong> normalised to {@code "N"} for modified/non‑standard residues
     * (unlike {@link Pair#getNucleotide1()}/{@link Pair#getNucleotide2()}, which remain
     * normalised for backward compatibility with {@code BpseqExporter}).
     *
     * @return the raw residue code, or {@code null} if not available
     */
    public String getResidueName() {
        return residueName;
    }

    /**
     * Returns the chain identifier in the entity model of the mmCIF reference
     * ({@code label_asym_id}), which can differ from {@link #getAuthAsymId()} (the author
     * identifier): in 5LZA the 16S rRNA is {@code label_asym_id} "A" and {@code auth_asym_id} "a".
     *
     * <p>No listener sets it, so it is {@code null} unless the alignment onto the reference numbering fills
     * it in, from an mmCIF reference.
     *
     * @return the label chain identifier, or {@code null} if not available
     */
    public String getLabelAsymId() {
        return labelAsymId;
    }

    /**
     * Returns the position of the residue in the full reference sequence of its chain
     * ({@code label_seq_id}, that is {@code _entity_poly_seq.num}, from 1 to the length of the
     * sequence), which is not the author number returned by {@link #getAuthSeqId()}.
     *
     * <p>No listener sets it, so it is {@code null} unless the alignment onto the reference numbering fills
     * it in, from an mmCIF reference with the full sequence. A residue of the reference sequence without
     * coordinates has a {@code labelSeqId} and no {@code authSeqId}.
     *
     * @return the position in the reference sequence, or {@code null} if not available
     */
    public Integer getLabelSeqId() {
        return labelSeqId;
    }

    @Override
    public String toString() {
        return (
            "ResidueId{pdbId=" +
            pdbId +
            ", modelId=" +
            modelId +
            ", authAsymId=" +
            authAsymId +
            ", authSeqId=" +
            authSeqId +
            ", insertionCode=" +
            insertionCode +
            ", residueName=" +
            residueName +
            ", labelAsymId=" +
            labelAsymId +
            ", labelSeqId=" +
            labelSeqId +
            "}"
        );
    }

    /**
     * Builder class for {@link ResidueId}.
     */
    public static class Builder {

        private String pdbId;
        private Integer modelId;
        private String authAsymId;
        private Integer authSeqId;
        private String insertionCode;
        private String residueName;
        private String labelAsymId;
        private Integer labelSeqId;

        /**
         * Sets the PDB identifier.
         *
         * @param pdbId the PDB ID
         * @return this builder
         */
        public Builder setPdbId(String pdbId) {
            this.pdbId = pdbId;
            return this;
        }

        /**
         * Sets the NMR model number.
         *
         * @param modelId the model number
         * @return this builder
         */
        public Builder setModelId(Integer modelId) {
            this.modelId = modelId;
            return this;
        }

        /**
         * Sets the chain identifier ("auth" numbering).
         *
         * @param authAsymId the chain identifier
         * @return this builder
         */
        public Builder setAuthAsymId(String authAsymId) {
            this.authAsymId = authAsymId;
            return this;
        }

        /**
         * Sets the residue number as reported by the source tool.
         *
         * @param authSeqId the residue number
         * @return this builder
         */
        public Builder setAuthSeqId(Integer authSeqId) {
            this.authSeqId = authSeqId;
            return this;
        }

        /**
         * Sets the PDB insertion code.
         *
         * @param insertionCode the insertion code
         * @return this builder
         */
        public Builder setInsertionCode(String insertionCode) {
            this.insertionCode = insertionCode;
            return this;
        }

        /**
         * Sets the raw (non‑normalised) residue chemical identity code.
         *
         * @param residueName the raw residue code
         * @return this builder
         */
        public Builder setResidueName(String residueName) {
            this.residueName = residueName;
            return this;
        }

        /**
         * Sets the label chain identifier ({@code label_asym_id} of the mmCIF reference).
         *
         * @param labelAsymId the label chain identifier
         * @return this builder
         */
        public Builder setLabelAsymId(String labelAsymId) {
            this.labelAsymId = labelAsymId;
            return this;
        }

        /**
         * Sets the position in the full reference sequence ({@code label_seq_id}).
         *
         * @param labelSeqId the position in the reference sequence
         * @return this builder
         */
        public Builder setLabelSeqId(Integer labelSeqId) {
            this.labelSeqId = labelSeqId;
            return this;
        }

        /**
         * Builds the {@link ResidueId} instance.
         *
         * @return a new immutable {@code ResidueId}
         */
        public ResidueId build() {
            return new ResidueId(this);
        }
    }
}
