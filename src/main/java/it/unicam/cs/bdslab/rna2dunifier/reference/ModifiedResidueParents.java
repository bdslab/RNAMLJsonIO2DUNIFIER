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
import org.rcsb.cif.schema.mm.MmCifBlock;
import org.rcsb.cif.schema.mm.MmCifFile;
import org.rcsb.cif.schema.mm.PdbxStructModResidue;

/**
 * The letter of the parent of the modified residues of an mmCIF file, read from its category
 * {@code _pdbx_struct_mod_residue} (column {@code parent_comp_id}).
 *
 * <p>BioJava does not give the parent when it reads offline ({@code ChemComp.getMonNstdParentCompId()} is {@code null}
 * with the reduced provider), but the file says it for the modified residues of the model. The category is read with the
 * CIF library that BioJava itself uses, through its typed schema ({@link PdbxStructModResidue}); no text is parsed here.
 *
 * <p>Only a parent that is exactly {@code A}, {@code C}, {@code G} or {@code U} gives a letter. A missing parent
 * ({@code ?} or {@code .}), a parent that is not RNA ({@code DA}, an amino acid...) or any other value give nothing: the
 * caller then has no parent letter (it uses the canonical sequence of the entity first, see {@link CanonicalSequences}, and
 * {@code N} when neither gives a letter). Nothing is deduced from the name of the residue.
 *
 * <p>A row is found in two ways: by the position in the entity ({@code label_asym_id} and {@code label_seq_id}), or by
 * the author identifiers ({@code auth_asym_id}, {@code auth_seq_id} and {@code PDB_ins_code}, which is {@code null} when
 * absent). The model number of the row is not used: the parent of a residue does not depend on the model.
 */
final class ModifiedResidueParents {

    /** No information: a PDB file, or an mmCIF file without the category. */
    static final ModifiedResidueParents NONE = new ModifiedResidueParents(Map.of(), Map.of());

    private final Map<String, Character> byLabel;
    private final Map<String, Character> byAuthor;

    private ModifiedResidueParents(Map<String, Character> byLabel, Map<String, Character> byAuthor) {
        this.byLabel = byLabel;
        this.byAuthor = byAuthor;
    }

    /**
     * Reads {@code _pdbx_struct_mod_residue} of the first data block of an mmCIF file.
     *
     * @param cifFile the mmCIF file as read by the CIF library
     * @return the parents found, or {@link #NONE} if the category is not in the file
     */
    static ModifiedResidueParents from(CifFile cifFile) {
        Objects.requireNonNull(cifFile, "cifFile");
        MmCifFile mmCif = cifFile.as(StandardSchemata.MMCIF);
        if (mmCif.getBlocks().isEmpty()) {
            return NONE;
        }
        MmCifBlock block = mmCif.getFirstBlock();
        PdbxStructModResidue category = block.getPdbxStructModResidue();
        if (!category.isDefined()) {
            return NONE;
        }

        Map<String, Character> byLabel = new HashMap<>();
        Map<String, Character> byAuthor = new HashMap<>();
        for (int row = 0; row < category.getRowCount(); row++) {
            Character parent = parentLetter(category, row);
            if (parent == null) {
                continue;
            }
            if (isPresent(category.getLabelAsymId().getValueKind(row)) && isPresent(category.getLabelSeqId().getValueKind(row))) {
                byLabel.putIfAbsent(labelKey(category.getLabelAsymId().get(row), category.getLabelSeqId().get(row)), parent);
            }
            if (isPresent(category.getAuthAsymId().getValueKind(row)) && isPresent(category.getAuthSeqId().getValueKind(row))) {
                String insertionCode = isPresent(category.getPDBInsCode().getValueKind(row)) ? category.getPDBInsCode().get(row) : null;
                byAuthor.putIfAbsent(
                    authorKey(category.getAuthAsymId().get(row), category.getAuthSeqId().get(row), insertionCode),
                    parent
                );
            }
        }
        return new ModifiedResidueParents(byLabel, byAuthor);
    }

    /** The letter of the parent, or {@code null} if the value is missing or is not exactly A, C, G or U. */
    private static Character parentLetter(PdbxStructModResidue category, int row) {
        if (!isPresent(category.getParentCompId().getValueKind(row))) {
            return null;
        }
        return switch (category.getParentCompId().get(row)) {
            case "A" -> 'A';
            case "C" -> 'C';
            case "G" -> 'G';
            case "U" -> 'U';
            default -> null;
        };
    }

    private static boolean isPresent(ValueKind kind) {
        return kind == ValueKind.PRESENT;
    }

    /**
     * The letter of the parent of the residue at a position of an entity.
     *
     * @param labelAsymId the {@code label_asym_id} of the chain
     * @param labelSeqId  the position in the entity ({@code label_seq_id})
     * @return the letter, or {@code null} if the file gives none
     */
    Character byLabel(String labelAsymId, int labelSeqId) {
        return byLabel.get(labelKey(labelAsymId, labelSeqId));
    }

    /**
     * The letter of the parent of a residue given by its author identifiers.
     *
     * @param authAsymId    the author chain
     * @param authSeqId     the author residue number
     * @param insertionCode the insertion code, {@code null} if none
     * @return the letter, or {@code null} if the file gives none
     */
    Character byAuthor(String authAsymId, int authSeqId, String insertionCode) {
        return byAuthor.get(authorKey(authAsymId, authSeqId, insertionCode));
    }

    private static String labelKey(String labelAsymId, int labelSeqId) {
        return labelAsymId + "\u0000" + labelSeqId;
    }

    private static String authorKey(String authAsymId, int authSeqId, String insertionCode) {
        return authAsymId + "\u0000" + authSeqId + "\u0000" + (insertionCode == null ? "" : insertionCode);
    }
}
