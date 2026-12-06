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

import java.util.Objects;

/**
 * One residue of the reference numbering of a chain (see {@link ChainReference}).
 *
 * <p>Invariants, checked on construction ({@link IllegalArgumentException} otherwise):
 * <ul>
 *   <li>{@code position >= 1};</li>
 *   <li>if {@code modelled} is {@code false}, {@code authSeqId} and {@code insertionCode} are {@code null};</li>
 *   <li>if {@code modelled} is {@code true}, {@code authSeqId} is not {@code null}.</li>
 * </ul>
 *
 * @param position      1-based position in the reference numbering: {@code _entity_poly_seq.num} for
 *                      {@link ReferenceSource#MMCIF_WITH_SEQRES}, the ordinal among the residues with atoms otherwise
 * @param residueName   the residue name as BioJava returns it: the mmCIF component code of 1-3 characters
 *                      (for example {@code "G"}, {@code "GTP"}, {@code "2MG"})
 * @param letter        {@code A}, {@code C}, {@code G} or {@code U} when the residue is one of the four standard
 *                      ones; for a modified residue of a chain with the full sequence
 *                      ({@link ReferenceSource#MMCIF_WITH_SEQRES}), the letter that the canonical sequence of the entity
 *                      ({@code _entity_poly.pdbx_seq_one_letter_code_can}) has at the position of the residue, and, when
 *                      that gives none, the letter of its parent when the mmCIF file gives it in
 *                      {@code _pdbx_struct_mod_residue}; for a modified residue of a chain without the full sequence, the
 *                      letter of its parent only; {@code N} otherwise (see {@link ChainReferenceReader}). It is never
 *                      deduced from the name, and {@code residueName} keeps the original name
 * @param modelled      whether the residue has coordinates ({@code Group.has3D()}); always {@code true} for
 *                      {@link ReferenceSource#PDB} and {@link ReferenceSource#MMCIF_WITHOUT_SEQRES}
 * @param authSeqId     the author residue number, {@code null} if the residue is not modelled
 * @param insertionCode the insertion code, {@code null} if there is none or if the residue is not modelled
 */
public record ReferenceResidue(
    int position,
    String residueName,
    char letter,
    boolean modelled,
    Integer authSeqId,
    String insertionCode
) {
    public ReferenceResidue {
        if (position < 1) {
            throw new IllegalArgumentException("position must be >= 1: " + position);
        }
        Objects.requireNonNull(residueName, "residueName");
        if (!modelled && (authSeqId != null || insertionCode != null)) {
            throw new IllegalArgumentException(
                "an unmodelled residue has no author number nor insertion code: position " + position
            );
        }
        if (modelled && authSeqId == null) {
            throw new IllegalArgumentException("a modelled residue needs an author number: position " + position);
        }
    }
}
