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

import static org.junit.jupiter.api.Assertions.*;

import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for {@link BasePairInteraction} and {@link StackingInteraction}, focused on the
 * computed {@code isInterChain()} getter (fields not yet populated by any listener until
 * WP5 task #3, so these tests use synthetic {@link ResidueId} data).
 */
@DisplayName("BasePairInteraction / StackingInteraction")
class BasePairInteractionTest {

    @Test
    @DisplayName("isInterChain() is null when a chain identifier is missing on either side")
    void interChainNullWhenChainMissing() {
        ResidueId withChain = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(1).build();
        ResidueId withoutChain = new ResidueId.Builder().setAuthSeqId(2).build();

        BasePairInteraction bp = new BasePairInteraction.Builder()
            .setFirstResidue(withChain)
            .setSecondResidue(withoutChain)
            .setNormalizedFamily(BondType.LEONTIS_WESTHOF_cWW)
            .build();

        assertNull(bp.isInterChain());
    }

    @Test
    @DisplayName("isInterChain() is false when both residues share the same chain")
    void interChainFalseWhenSameChain() {
        ResidueId r1 = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(1).build();
        ResidueId r2 = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(29).build();

        BasePairInteraction bp = new BasePairInteraction.Builder()
            .setFirstResidue(r1)
            .setSecondResidue(r2)
            .setNormalizedFamily(BondType.LEONTIS_WESTHOF_cWW)
            .build();

        assertEquals(false, bp.isInterChain());
    }

    @Test
    @DisplayName("isInterChain() is true when residues belong to different chains")
    void interChainTrueWhenDifferentChains() {
        ResidueId r1 = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(1).build();
        ResidueId r2 = new ResidueId.Builder().setAuthAsymId("B").setAuthSeqId(1).build();

        StackingInteraction stacking = new StackingInteraction.Builder().setFirstResidue(r1).setSecondResidue(r2).build();

        assertEquals(true, stacking.isInterChain());
    }

    @Test
    @DisplayName("cisTransOrientation and normalizedFamily are set from the builder")
    void cisTransAndFamilySet() {
        BasePairInteraction bp = new BasePairInteraction.Builder()
            .setNormalizedFamily(BondType.LEONTIS_WESTHOF_tWH)
            .setCisTransOrientation("trans")
            .setOriginalLabel("Wobble")
            .build();

        assertEquals(BondType.LEONTIS_WESTHOF_tWH, bp.getNormalizedFamily());
        assertEquals("trans", bp.getCisTransOrientation());
        assertEquals("Wobble", bp.getOriginalLabel());
    }

    @Test
    @DisplayName("strandOrientation (WP4 task #11) defaults to null and is set from the builder")
    void strandOrientationSetFromBuilder() {
        BasePairInteraction withoutOrientation = new BasePairInteraction.Builder()
            .setNormalizedFamily(BondType.LEONTIS_WESTHOF_cWW)
            .build();
        assertNull(withoutOrientation.getStrandOrientation(), "never invent a value the tool did not report");

        BasePairInteraction withOrientation = new BasePairInteraction.Builder()
            .setNormalizedFamily(BondType.LEONTIS_WESTHOF_cWW)
            .setStrandOrientation("antiparallel")
            .build();
        assertEquals("antiparallel", withOrientation.getStrandOrientation());
    }

    @Test
    @DisplayName("saengerClassification (WP4 task #12) defaults to null and is set from the builder")
    void saengerClassificationSetFromBuilder() {
        BasePairInteraction withoutSaenger = new BasePairInteraction.Builder()
            .setNormalizedFamily(BondType.LEONTIS_WESTHOF_cWW)
            .build();
        assertNull(withoutSaenger.getSaengerClassification(), "never invent a value the tool did not report");

        BasePairInteraction withSaenger = new BasePairInteraction.Builder()
            .setNormalizedFamily(BondType.LEONTIS_WESTHOF_cWW)
            .setSaengerClassification("19-XIX")
            .build();
        assertEquals("19-XIX", withSaenger.getSaengerClassification());
    }
}
