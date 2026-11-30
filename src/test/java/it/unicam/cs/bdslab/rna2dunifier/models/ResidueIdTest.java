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

    // -------------------------------------------------------------------------
    // task #36: labelAsymId and labelSeqId
    // -------------------------------------------------------------------------

    @Test
    @DisplayName("Builder sets labelAsymId and labelSeqId, and the getters return them")
    void builderSetsLabelFields() {
        ResidueId id = new ResidueId.Builder().setLabelAsymId("A").setLabelSeqId(18).build();

        assertEquals("A", id.getLabelAsymId());
        assertEquals(18, id.getLabelSeqId());
    }

    @Test
    @DisplayName("labelAsymId and labelSeqId are null when not set, never an invented value")
    void labelFieldsDefaultToNull() {
        ResidueId id = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(17).setResidueName("U").build();

        assertNull(id.getLabelAsymId());
        assertNull(id.getLabelSeqId());
        // setting them to null explicitly is the same as not setting them
        ResidueId explicitNull = new ResidueId.Builder().setLabelAsymId(null).setLabelSeqId(null).build();
        assertNull(explicitNull.getLabelAsymId());
        assertNull(explicitNull.getLabelSeqId());
    }

    @Test
    @DisplayName("toString includes the values of labelAsymId and labelSeqId, after residueName")
    void toStringIncludesLabelFields() {
        ResidueId id = new ResidueId.Builder().setResidueName("U").setLabelAsymId("V").setLabelSeqId(18).build();
        String s = id.toString();
        assertTrue(s.contains("labelAsymId=V"), s);
        assertTrue(s.contains("labelSeqId=18"), s);
        assertTrue(s.indexOf("residueName=U") < s.indexOf("labelAsymId=V"), "the label fields come last: " + s);
        // unset: printed as null, like the other fields
        String unset = new ResidueId.Builder().build().toString();
        assertTrue(unset.contains("labelAsymId=null") && unset.contains("labelSeqId=null"), unset);
    }

    @Test
    @DisplayName("The label fields do not affect the auth fields, and the other way round")
    void labelFieldsAreIndependentFromAuthFields() {
        // insertion-code case of 5LZA chain v: reference position 18 is author number 17
        ResidueId id = new ResidueId.Builder()
            .setAuthAsymId("v")
            .setAuthSeqId(17)
            .setInsertionCode("A")
            .setLabelAsymId("V")
            .setLabelSeqId(18)
            .build();
        assertEquals(17, id.getAuthSeqId());
        assertEquals("v", id.getAuthAsymId());
        assertEquals("A", id.getInsertionCode());
        assertEquals(18, id.getLabelSeqId());
        assertEquals("V", id.getLabelAsymId());

        // only the label fields: the auth fields stay null
        ResidueId onlyLabel = new ResidueId.Builder().setLabelAsymId("A").setLabelSeqId(18).build();
        assertNull(onlyLabel.getAuthAsymId());
        assertNull(onlyLabel.getAuthSeqId());
        // only the auth fields: the label fields stay null
        ResidueId onlyAuth = new ResidueId.Builder().setAuthAsymId("A").setAuthSeqId(17).build();
        assertNull(onlyAuth.getLabelAsymId());
        assertNull(onlyAuth.getLabelSeqId());
    }
}
