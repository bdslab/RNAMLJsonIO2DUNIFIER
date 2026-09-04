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
 * Test for {@link ResidueId}.
 */
@DisplayName("ResidueId")
class ResidueIdTest {

    @Test
    @DisplayName("Builder sets all fields correctly")
    void builderSetsAllFields() {
        ResidueId id = new ResidueId.Builder()
            .setPdbId("1YMO")
            .setModelId(1)
            .setAuthAsymId("A")
            .setAuthSeqId(29)
            .setInsertionCode("?")
            .setResidueName("GTP")
            .build();

        assertEquals("1YMO", id.getPdbId());
        assertEquals(1, id.getModelId());
        assertEquals("A", id.getAuthAsymId());
        assertEquals(29, id.getAuthSeqId());
        assertEquals("?", id.getInsertionCode());
        assertEquals("GTP", id.getResidueName());
    }

    @Test
    @DisplayName("Unset fields default to null, never to an invented value")
    void unsetFieldsDefaultToNull() {
        ResidueId id = new ResidueId.Builder().setAuthSeqId(5).setResidueName("G").build();

        assertNull(id.getPdbId());
        assertNull(id.getModelId());
        assertNull(id.getAuthAsymId());
        assertNull(id.getInsertionCode());
        assertEquals(5, id.getAuthSeqId());
        assertEquals("G", id.getResidueName());
    }

    @Test
    @DisplayName("toString does not throw and includes the field values")
    void toStringIncludesFields() {
        ResidueId id = new ResidueId.Builder().setAuthAsymId("B").setAuthSeqId(12).build();
        String s = id.toString();
        assertTrue(s.contains("B"));
        assertTrue(s.contains("12"));
    }
}
