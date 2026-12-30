/*
 * Copyright 2026 Francesco Palozzi, Federico Di Petta, Leonardo Castignani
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

import java.util.Arrays;
import java.util.Comparator;
import java.util.Objects;

/**
 * Represents a base pair in an RNA secondary structure,
 * including the position of the paired nucleotides, the type of bond,
 * and optionally the nucleotides themselves.
 *
 * <p>Instances are immutable. Two pairs are considered equal regardless
 * of the order of the two residues (i.e., (pos1,pos2) is the same as (pos2,pos1)).
 *
 * @author Federico di Petta, Francesco Palozzi
 * @author Leonardo Castignani
 * @see BondType
 */
public final class Pair {

    private final int pos1;
    private final int pos2;
    private final BondType type;
    private final String nucleotide1;
    private final String nucleotide2;

    // Optional enrichment fields: never set by the constructors below, only by
    // Builder#build(). Left out of equals()/hashCode()/toString() on purpose, so identity
    // and existing behavior (e.g. bpnet's Set<Pair> deduplication) are unaffected.
    private ResidueId residue1;
    private ResidueId residue2;
    private String firstEdge;
    private String secondEdge;
    private String cisTransOrientation;
    private String strandOrientation;
    private String saengerClassification;
    private String stackingTopology;

    /**
     * Constructs a Pair with the specified positions and bond type.
     *
     * @param pos1 The position of the first nucleotide in the pair.
     * @param pos2 The position of the second nucleotide in the pair.
     * @param type The type of bond between the nucleotides, as defined in the BondType enum.
     */
    public Pair(int pos1, int pos2, BondType type) {
        this.pos1 = pos1;
        this.pos2 = pos2;
        this.type = type != null ? type : BondType.UNKNOWN;
        this.nucleotide1 = null;
        this.nucleotide2 = null;
    }

    /**
     * Constructs a Pair with the specified positions and an unknown bond type.
     *
     * @param pos1 The position of the first nucleotide in the pair.
     * @param pos2 The position of the second nucleotide in the pair.
     */
    public Pair(int pos1, int pos2) {
        this(pos1, pos2, BondType.UNKNOWN);
    }

    /**
     * Constructs a Pair with the specified positions, nucleotides, and an unknown bond type.
     *
     * @param pos1        The position of the first nucleotide in the pair.
     * @param pos2        The position of the second nucleotide in the pair.
     * @param nucleotide1 The nucleotide at the first position (e.g., "A", "U", "C", "G").
     * @param nucleotide2 The nucleotide at the second position (e.g., "A", "U", "C", "G").
     */
    public Pair(int pos1, int pos2, String nucleotide1, String nucleotide2) {
        this.pos1 = pos1;
        this.pos2 = pos2;
        this.type = BondType.UNKNOWN;
        this.nucleotide1 = nucleotide1;
        this.nucleotide2 = nucleotide2;
    }

    /**
     * Constructs a Pair with the specified positions, nucleotides, and bond type.
     *
     * @param pos1        The position of the first nucleotide in the pair.
     * @param pos2        The position of the second nucleotide in the pair.
     * @param nucleotide1 The nucleotide at the first position (e.g., "A", "U", "C", "G").
     * @param nucleotide2 The nucleotide at the second position (e.g., "A", "U", "C", "G").
     * @param type        The type of bond between the nucleotides, as defined in the BondType enum.
     */
    public Pair(int pos1, int pos2, String nucleotide1, String nucleotide2, BondType type) {
        this.pos1 = pos1;
        this.pos2 = pos2;
        this.type = type;
        this.nucleotide1 = nucleotide1;
        this.nucleotide2 = nucleotide2;
    }

    /**
     * Returns the position of the first nucleotide.
     *
     * @return zero‑based index (or 1‑based depending on context)
     */
    public int getPos1() {
        return pos1;
    }

    /**
     * Returns the position of the second nucleotide.
     *
     * @return zero‑based index (or 1‑based depending on context)
     */
    public int getPos2() {
        return pos2;
    }

    /**
     * Returns the bond type.
     *
     * @return the {@link BondType} of this pair
     */
    public BondType getType() {
        return type;
    }

    /**
     * Returns the nucleotide at the first position.
     *
     * @return a single‑character string (e.g., "A", "U", "C", "G", "N"), may be {@code null}
     */
    public String getNucleotide1() {
        return nucleotide1;
    }

    /**
     * Returns the nucleotide at the second position.
     *
     * @return a single‑character string (e.g., "A", "U", "C", "G", "N"), may be {@code null}
     */
    public String getNucleotide2() {
        return nucleotide2;
    }

    /**
     * Returns the identity of the residue at {@link #getPos1()}, if the source listener
     * populated it (enrichment data: chain, raw residue name, tool‑reported numbering).
     *
     * @return the first residue's {@link ResidueId}, or {@code null} if not populated
     */
    public ResidueId getResidue1() {
        return residue1;
    }

    /**
     * Returns the identity of the residue at {@link #getPos2()}, if the source listener
     * populated it (enrichment data: chain, raw residue name, tool‑reported numbering).
     *
     * @return the second residue's {@link ResidueId}, or {@code null} if not populated
     */
    public ResidueId getResidue2() {
        return residue2;
    }

    /**
     * Returns the raw Leontis‑Westhof edge used by the residue at {@link #getPos1()}, exactly
     * as reported by the source tool — {@code "W"}, {@code "H"}, or {@code "S"} — <strong>not</strong>
     * reordered the way {@link #getType()} canonicalises the pair's edges when resolving its
     * symmetric 12‑family classification (see {@link BondType#extractRawEdges}).
     *
     * @return {@code "W"}, {@code "H"}, {@code "S"}, or {@code null} if the source tool does
     *         not report a recognisable edge for this side of the pair (e.g. a stacking
     *         interaction, or an edge token outside the W/H/S vocabulary)
     */
    public String getFirstEdge() {
        return firstEdge;
    }

    /**
     * Returns the raw Leontis‑Westhof edge used by the residue at {@link #getPos2()}. See
     * {@link #getFirstEdge()} for the full semantics.
     *
     * @return {@code "W"}, {@code "H"}, {@code "S"}, or {@code null} if not available
     */
    public String getSecondEdge() {
        return secondEdge;
    }

    /**
     * Returns the cis/trans orientation of the pair as read from the output of the source tool, {@code "cis"} or
     * {@code "trans"}, also when the bond type cannot be classified ({@link BondType#UNKNOWN}). Only the listeners of
     * x3dna‑DSSR, mc‑annotate and RNAview set it. It is not part of {@link #equals(Object)} and {@link #hashCode()}.
     *
     * @return {@code "cis"}, {@code "trans"}, or {@code null} if no orientation was read
     */
    public String getCisTransOrientation() {
        return cisTransOrientation;
    }

    /**
     * Returns the pair's strand orientation as reported verbatim by the source tool — e.g.
     * {@code "antiparallel"} or {@code "parallel"} — describing how the two residues' strands
     * run relative to each other. Unlike {@link #getFirstEdge()}/
     * {@link #getSecondEdge()}, this is a single, pair‑level value, not one per residue.
     *
     * @return the raw strand orientation, or {@code null} if the source tool does not report
     *         one for this pair
     */
    public String getStrandOrientation() {
        return strandOrientation;
    }

    /**
     * Returns the pair's Saenger classification, verbatim as reported by the source tool
     * — e.g. {@code "XIX"} (RNAview/mc‑annotate) or {@code "19-XIX"} (x3dna‑DSSR).
     * Each tool's own raw format is preserved as‑is, with no reformatting or cross‑tool
     * harmonisation. A tool's own "not applicable" marker (RNAview's {@code "n/a"},
     * x3dna‑DSSR's {@code "--"}) is treated as absent, i.e. mapped to {@code null} here rather
     * than stored as that literal string.
     *
     * @return the raw Saenger classification, or {@code null} if the source tool does not
     *         report one for this pair
     */
    public String getSaengerClassification() {
        return saengerClassification;
    }

    /**
     * Returns the topology of this stacking interaction, verbatim as reported by the source
     * tool — e.g. {@code "upward"}, {@code "downward"}, {@code "outward"}, or {@code "inward"}
     * (RNAPDBee terminology) — describing the relative orientation of the two
     * stacked bases' rings, not to be confused with coaxial stacking between helices (out of
     * scope, determinable downstream from individual stacking interactions). Only meaningful
     * when {@link #getType()} is {@link BondType#STACKING}; {@code null} for base‑pair lines,
     * which have no stacking‑topology concept.
     *
     * @return the raw stacking topology, or {@code null} if the source tool does not report
     *         one for this stacking interaction
     */
    public String getStackingTopology() {
        return stackingTopology;
    }

    /**
     * Returns a human‑readable string representation of the pair.
     *
     * @return string in the format "(type pos1:nuc1 pos2:nuc2)"
     */
    @Override
    public String toString() {
        return "(" + type + " " + pos1 + ":" + nucleotide1 + " " + pos2 + ":" + nucleotide2 + ")";
    }

    /**
     * Compares this pair with another object for equality.
     * Two pairs are considered equal if they represent the same unordered
     * residue pair (i.e., order of pos1/pos2 and nucleotide1/nucleotide2 does not matter)
     * and have the same bond type.
     *
     * @param o the object to compare with
     * @return {@code true} if the pairs are equivalent, {@code false} otherwise
     */
    @Override
    public boolean equals(Object o) {
        if (this == o) return true;
        if (!(o instanceof Pair)) return false;
        Pair pair = (Pair) o;

        // Positions must match as an unordered pair
        boolean positionsMatch = (pos1 == pair.pos1 && pos2 == pair.pos2) || (pos1 == pair.pos2 && pos2 == pair.pos1);

        // Nucleotides must match as an unordered pair, handling nulls
        return (
            positionsMatch &&
            type == pair.type &&
            nucleotidesEqualUnordered(nucleotide1, nucleotide2, pair.nucleotide1, pair.nucleotide2)
        );
    }

    private boolean nucleotidesEqualUnordered(String a1, String a2, String b1, String b2) {
        // Both null pairs
        if (a1 == null && a2 == null) {
            return b1 == null && b2 == null;
        }
        if (b1 == null && b2 == null) return false;

        // Compare unordered
        return (Objects.equals(a1, b1) && Objects.equals(a2, b2)) || (Objects.equals(a1, b2) && Objects.equals(a2, b1));
    }

    /**
     * Returns a hash code consistent with {@link #equals(Object)}.
     * The hash code is computed on the unordered pair of positions,
     * unordered nucleotides (lexicographically), and bond type.
     *
     * @return the hash code
     */
    @Override
    public int hashCode() {
        int p1 = Math.min(pos1, pos2);
        int p2 = Math.max(pos1, pos2);

        String[] nucs = { nucleotide1, nucleotide2 };
        Arrays.sort(nucs, Comparator.nullsFirst(Comparator.naturalOrder()));
        // nucs[0] is the smaller (null if any null), nucs[1] the larger

        return Objects.hash(p1, p2, nucs[0], nucs[1], type);
    }

    /**
     * Builder class for {@link Pair}.
     * Provides a fluent interface to create {@code Pair} instances incrementally.
     */
    public static class Builder {

        private int pos1;
        private int pos2;
        private BondType type;
        private String nucleotide1;
        private String nucleotide2;
        private ResidueId residue1;
        private ResidueId residue2;
        private String firstEdge;
        private String secondEdge;
        private String cisTransOrientation;
        private String strandOrientation;
        private String saengerClassification;
        private String stackingTopology;

        /**
         * Sets the position of the first nucleotide.
         *
         * @param pos1 zero‑based index (or 1‑based depending on context)
         * @return this builder
         */
        public Builder setPos1(int pos1) {
            this.pos1 = pos1;
            return this;
        }

        /**
         * Sets the position of the second nucleotide.
         *
         * @param pos2 zero‑based index (or 1‑based depending on context)
         * @return this builder
         */
        public Builder setPos2(int pos2) {
            this.pos2 = pos2;
            return this;
        }

        /**
         * Sets the bond type.
         *
         * @param type the {@link BondType} for the pair
         * @return this builder
         */
        public Builder setType(BondType type) {
            this.type = type;
            return this;
        }

        /**
         * Sets the nucleotide at the first position.
         *
         * @param nucleotide1 a single‑character string (e.g., "A", "U", "C", "G", "N")
         * @return this builder
         */
        public Builder setNucleotide1(String nucleotide1) {
            this.nucleotide1 = nucleotide1;
            return this;
        }

        /**
         * Sets the nucleotide at the second position.
         *
         * @param nucleotide2 a single‑character string (e.g., "A", "U", "C", "G", "N")
         * @return this builder
         */
        public Builder setNucleotide2(String nucleotide2) {
            this.nucleotide2 = nucleotide2;
            return this;
        }

        /**
         * Sets the identity of the residue at {@code pos1} (enrichment data).
         *
         * @param residue1 the first residue's {@link ResidueId}
         * @return this builder
         */
        public Builder setResidue1(ResidueId residue1) {
            this.residue1 = residue1;
            return this;
        }

        /**
         * Sets the identity of the residue at {@code pos2} (enrichment data).
         *
         * @param residue2 the second residue's {@link ResidueId}
         * @return this builder
         */
        public Builder setResidue2(ResidueId residue2) {
            this.residue2 = residue2;
            return this;
        }

        /**
         * Sets the raw (non‑canonicalised) Leontis‑Westhof edge used by the residue at
         * {@code pos1}.
         *
         * @param firstEdge {@code "W"}, {@code "H"}, or {@code "S"}
         * @return this builder
         */
        public Builder setFirstEdge(String firstEdge) {
            this.firstEdge = firstEdge;
            return this;
        }

        /**
         * Sets the raw (non‑canonicalised) Leontis‑Westhof edge used by the residue at
         * {@code pos2}.
         *
         * @param secondEdge {@code "W"}, {@code "H"}, or {@code "S"}
         * @return this builder
         */
        public Builder setSecondEdge(String secondEdge) {
            this.secondEdge = secondEdge;
            return this;
        }

        /**
         * Sets the cis/trans orientation read from the output of the source tool.
         *
         * @param cisTransOrientation {@code "cis"}, {@code "trans"}, or {@code null} if the tool does not report it
         * @return this builder
         */
        public Builder setCisTransOrientation(String cisTransOrientation) {
            this.cisTransOrientation = cisTransOrientation;
            return this;
        }

        /**
         * Sets the pair's strand orientation, verbatim as reported by the source tool.
         *
         * @param strandOrientation e.g. {@code "antiparallel"} or {@code "parallel"}
         * @return this builder
         */
        public Builder setStrandOrientation(String strandOrientation) {
            this.strandOrientation = strandOrientation;
            return this;
        }

        /**
         * Sets the pair's Saenger classification, verbatim as reported by the source tool.
         *
         * @param saengerClassification e.g. {@code "XIX"} or {@code "19-XIX"}
         * @return this builder
         */
        public Builder setSaengerClassification(String saengerClassification) {
            this.saengerClassification = saengerClassification;
            return this;
        }

        /**
         * Sets the topology of this stacking interaction, verbatim as reported by the source
         * tool.
         *
         * @param stackingTopology e.g. {@code "upward"}, {@code "downward"}, {@code "outward"},
         *                         or {@code "inward"}
         * @return this builder
         */
        public Builder setStackingTopology(String stackingTopology) {
            this.stackingTopology = stackingTopology;
            return this;
        }

        /**
         * Builds the {@link Pair} instance.
         *
         * @return a new immutable {@code Pair}
         */
        public Pair build() {
            Pair pair = new Pair(pos1, pos2, nucleotide1, nucleotide2, type);
            pair.residue1 = this.residue1;
            pair.residue2 = this.residue2;
            pair.firstEdge = this.firstEdge;
            pair.secondEdge = this.secondEdge;
            pair.cisTransOrientation = this.cisTransOrientation;
            pair.strandOrientation = this.strandOrientation;
            pair.saengerClassification = this.saengerClassification;
            pair.stackingTopology = this.stackingTopology;
            return pair;
        }
    }
}
