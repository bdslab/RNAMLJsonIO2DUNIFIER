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

package it.unicam.cs.bdslab.rna2dunifier.reference;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Objects;
import java.util.Optional;

/**
 * The reference numbering of one polymer chain of one model: the list of its residues, where the
 * position of a residue is its index plus one, and the way to go from an author residue number to
 * that position.
 *
 * <p>Instances are immutable, and {@link #residues()} is an unmodifiable list. They are produced by
 * {@link ChainReferenceReader}.
 */
public final class ChainReference {

    private record AuthorKey(int authSeqId, String insertionCode) {}

    private final String authChainId;
    private final String labelAsymId;
    private final int modelNumber;
    private final ReferenceSource source;
    private final List<ReferenceResidue> residues;
    private final String sequence;
    private final Map<AuthorKey, ReferenceResidue> byAuthor = new HashMap<>();

    /**
     * Creates a reference with no label chain identifier ({@link #labelAsymId()} is {@code null}).
     *
     * @param authChainId the author chain identifier ({@code auth_asym_id})
     * @param modelNumber     the 1-based model number
     * @param source      where the numbering comes from
     * @param residues    the residues; the position of each one must be its index plus one
     * @throws IllegalArgumentException if {@code modelNumber < 1} or a position is not index + 1
     */
    public ChainReference(String authChainId, int modelNumber, ReferenceSource source, List<ReferenceResidue> residues) {
        this(authChainId, modelNumber, source, residues, null);
    }

    /**
     * Creates a reference.
     *
     * @param authChainId the author chain identifier ({@code auth_asym_id})
     * @param modelNumber     the 1-based model number
     * @param source      where the numbering comes from
     * @param residues    the residues; the position of each one must be its index plus one
     * @param labelAsymId the label chain identifier ({@code label_asym_id}), {@code null} if there is none
     * @throws IllegalArgumentException if {@code modelNumber < 1} or a position is not index + 1
     */
    public ChainReference(
        String authChainId,
        int modelNumber,
        ReferenceSource source,
        List<ReferenceResidue> residues,
        String labelAsymId
    ) {
        this.authChainId = Objects.requireNonNull(authChainId, "authChainId");
        this.labelAsymId = labelAsymId;
        if (modelNumber < 1) {
            throw new IllegalArgumentException("modelNumber must be >= 1: " + modelNumber);
        }
        this.modelNumber = modelNumber;
        this.source = Objects.requireNonNull(source, "source");
        this.residues = List.copyOf(Objects.requireNonNull(residues, "residues"));

        StringBuilder sb = new StringBuilder(this.residues.size());
        for (int i = 0; i < this.residues.size(); i++) {
            ReferenceResidue r = this.residues.get(i);
            if (r.position() != i + 1) {
                throw new IllegalArgumentException("position " + r.position() + " at index " + i + ": expected " + (i + 1));
            }
            sb.append(r.letter());
            if (r.modelled()) {
                byAuthor.putIfAbsent(new AuthorKey(r.authSeqId(), r.insertionCode()), r);
            }
        }
        this.sequence = sb.toString();
    }

    /** @return the author chain identifier ({@code auth_asym_id}) */
    public String authChainId() {
        return authChainId;
    }

    /**
     * @return the label chain identifier ({@code label_asym_id}: in BioJava, {@code Chain.getId()}), which can
     *         differ from {@link #authChainId()}; {@code null} for a PDB file, which has none
     */
    public String labelAsymId() {
        return labelAsymId;
    }

    /** @return the 1-based model number */
    public int modelNumber() {
        return modelNumber;
    }

    /** @return where the numbering comes from */
    public ReferenceSource source() {
        return source;
    }

    /** @return the residues, as an unmodifiable list: the position of a residue is its index plus one */
    public List<ReferenceResidue> residues() {
        return residues;
    }

    /** @return the number of residues */
    public int length() {
        return residues.size();
    }

    /** @return the {@link ReferenceResidue#letter() letters} of the residues, in order */
    public String sequence() {
        return sequence;
    }

    /**
     * Returns the residue at a position.
     *
     * @param position the 1-based position
     * @return the residue
     * @throws IndexOutOfBoundsException if {@code position} is not in {@code 1..length()}
     */
    public ReferenceResidue residueAt(int position) {
        if (position < 1 || position > residues.size()) {
            throw new IndexOutOfBoundsException("position " + position + " not in 1.." + residues.size());
        }
        return residues.get(position - 1);
    }

    /**
     * Finds a modelled residue by author number and insertion code, with an exact key: a {@code null}
     * insertion code only matches a residue without insertion code. Residues without coordinates have
     * no author number and are never found.
     *
     * @param authSeqId     the author residue number
     * @param insertionCode the insertion code, {@code null} for none
     * @return the residue, or empty
     */
    public Optional<ReferenceResidue> findByAuthor(int authSeqId, String insertionCode) {
        return Optional.ofNullable(byAuthor.get(new AuthorKey(authSeqId, insertionCode)));
    }

    /**
     * Finds all the modelled residues with an author number, whatever their insertion code, in position
     * order. Which one to choose when there are several is not decided here.
     *
     * @param authSeqId the author residue number
     * @return the residues, possibly empty
     */
    public List<ReferenceResidue> findAllByAuthSeqId(int authSeqId) {
        List<ReferenceResidue> found = new ArrayList<>();
        for (ReferenceResidue r : residues) {
            if (r.modelled() && r.authSeqId() == authSeqId) {
                found.add(r);
            }
        }
        return List.copyOf(found);
    }

    @Override
    public String toString() {
        return "ChainReference{chain=" + authChainId + ", labelChain=" + labelAsymId + ", model=" + modelNumber + ", source=" + source + ", length=" + length() + "}";
    }
}
