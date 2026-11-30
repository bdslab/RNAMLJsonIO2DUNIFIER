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

import static org.junit.jupiter.api.Assertions.*;

import java.util.List;
import org.junit.jupiter.api.DisplayName;
import org.junit.jupiter.api.Test;

/**
 * Test for {@link BaseTripleInteraction}. The derivation algorithm itself (WP5 task #8)
 * is tested in {@code RnaModelEnricherTest}; this class only covers the value object's
 * own invariants.
 */
@DisplayName("BaseTripleInteraction")
class BaseTripleInteractionTest {

    private ResidueId residue(int authSeqId) {
        return new ResidueId.Builder().setAuthSeqId(authSeqId).build();
    }

    @Test
    @DisplayName("Builder rejects a residue list that is not exactly 3 residues")
    void buildRejectsWrongResidueCount() {
        BaseTripleInteraction.Builder builder = new BaseTripleInteraction.Builder().setResidues(
            List.of(residue(1), residue(2))
        );
        assertThrows(IllegalStateException.class, builder::build);
    }

    @Test
    @DisplayName("New triples default to confirmedByTool=false, derivedFromPairs=true")
    void defaultsMatchDerivedTriple() {
        BaseTripleInteraction triple = new BaseTripleInteraction.Builder()
            .setResidues(List.of(residue(1), residue(2), residue(3)))
            .setDerivedFromPairs(true)
            .build();

        assertFalse(triple.isConfirmedByTool());
        assertTrue(triple.isDerivedFromPairs());
        assertEquals(3, triple.getResidues().size());
    }

    @Test
    @DisplayName("markConfirmed() returns a new confirmed instance without mutating the original")
    void markConfirmedReturnsNewInstance() {
        BaseTripleInteraction original = new BaseTripleInteraction.Builder()
            .setResidues(List.of(residue(1), residue(2), residue(3)))
            .setDerivedFromPairs(true)
            .build();

        BaseTripleInteraction confirmed = original.markConfirmed();

        assertFalse(original.isConfirmedByTool());
        assertTrue(confirmed.isConfirmedByTool());
        assertTrue(confirmed.isDerivedFromPairs());
        assertEquals(original.getResidues(), confirmed.getResidues());
    }
}
