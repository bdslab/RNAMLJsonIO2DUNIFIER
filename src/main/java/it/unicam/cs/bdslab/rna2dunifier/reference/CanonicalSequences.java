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

import java.util.HashMap;
import java.util.Map;
import java.util.Objects;
import org.rcsb.cif.model.CifFile;
import org.rcsb.cif.model.ValueKind;
import org.rcsb.cif.schema.StandardSchemata;
import org.rcsb.cif.schema.mm.EntityPoly;
import org.rcsb.cif.schema.mm.MmCifBlock;
import org.rcsb.cif.schema.mm.StructAsym;

/**
 * The canonical sequence of the chains of an mmCIF file: {@code _entity_poly.pdbx_seq_one_letter_code_can}, the sequence of
 * the entity in which every modified residue has the letter of its parent.
 *
 * <p>The sequence belongs to the <em>entity</em>, not to the chain: the chain is linked to its entity by
 * {@code _struct_asym} ({@code id} = {@code label_asym_id}, {@code entity_id}), so the chains of one entity (the three RNA
 * chains of 4PLX) share it. The categories are read with the CIF library that BioJava itself uses, through its typed
 * schema ({@link EntityPoly}, {@link StructAsym}), from the same {@link CifFile} that gave the structure; no text is parsed
 * here. The field can be a text field on several lines: the blanks and the line ends are taken out, and nothing else is
 * changed.
 *
 * <p>This class does not read {@code _pdbx_struct_mod_residue} ({@link ModifiedResidueParents} does), so the lack of that
 * category does not switch this reading off. A missing value ({@code ?} or {@code .}), a missing category, an entity that
 * is not found or an empty sequence give no sequence for the chain: the caller applies its fallback.
 */
final class CanonicalSequences {

    /** No information: a PDB file, or an mmCIF file without the categories. */
    static final CanonicalSequences NONE = new CanonicalSequences(Map.of());

    private final Map<String, String> byLabelAsymId;

    private CanonicalSequences(Map<String, String> byLabelAsymId) {
        this.byLabelAsymId = byLabelAsymId;
    }

    /**
     * Reads the canonical sequences of the first data block of an mmCIF file.
     *
     * @param cifFile the mmCIF file as read by the CIF library
     * @return the sequence of each chain ({@code label_asym_id}) whose entity has one, or {@link #NONE}
     */
    static CanonicalSequences from(CifFile cifFile) {
        Objects.requireNonNull(cifFile, "cifFile");
        var mmCif = cifFile.as(StandardSchemata.MMCIF);
        if (mmCif.getBlocks().isEmpty()) {
            return NONE;
        }
        MmCifBlock block = mmCif.getFirstBlock();
        EntityPoly entityPoly = block.getEntityPoly();
        StructAsym structAsym = block.getStructAsym();
        if (!entityPoly.isDefined() || !structAsym.isDefined()) {
            return NONE;
        }

        Map<String, String> byEntity = new HashMap<>();
        for (int row = 0; row < entityPoly.getRowCount(); row++) {
            if (entityPoly.getPdbxSeqOneLetterCodeCan().getValueKind(row) != ValueKind.PRESENT) {
                continue;
            }
            String sequence = withoutBlanks(entityPoly.getPdbxSeqOneLetterCodeCan().get(row));
            if (!sequence.isEmpty()) {
                byEntity.putIfAbsent(entityPoly.getEntityId().get(row), sequence);
            }
        }

        Map<String, String> byLabelAsymId = new HashMap<>();
        for (int row = 0; row < structAsym.getRowCount(); row++) {
            String sequence = byEntity.get(structAsym.getEntityId().get(row));
            if (sequence != null) {
                byLabelAsymId.putIfAbsent(structAsym.getId().get(row), sequence);
            }
        }
        return new CanonicalSequences(byLabelAsymId);
    }

    /** The text without its blanks and line ends. */
    private static String withoutBlanks(String text) {
        StringBuilder sequence = new StringBuilder(text.length());
        text.chars().filter(c -> !Character.isWhitespace(c)).forEach(sequence::appendCodePoint);
        return sequence.toString();
    }

    /**
     * The canonical sequence of the entity of a chain.
     *
     * @param labelAsymId the {@code label_asym_id} of the chain
     * @return the sequence, without blanks and line ends, or {@code null} if the file gives none for the chain
     */
    String forChain(String labelAsymId) {
        return byLabelAsymId.get(labelAsymId);
    }
}
