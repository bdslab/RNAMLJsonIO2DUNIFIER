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
 * Test for {@link BondType}, focused on WP4 task #10's new static helpers
 * ({@link BondType#edgeLetterOrNull(char)}, {@link BondType#extractRawEdges(String)}) and on
 * confirming {@link BondType#fromString(String)}'s canonicalising behaviour — the actual "bug"
 * this task works around rather than changes — is completely unaffected by their addition.
 */
@DisplayName("BondType")
class BondTypeTest {

    @Test
    @DisplayName("edgeLetterOrNull recognises W/H/S case-insensitively")
    void edgeLetterOrNullRecognisesStandardLetters() {
        assertEquals("W", BondType.edgeLetterOrNull('W'));
        assertEquals("W", BondType.edgeLetterOrNull('w'));
        assertEquals("H", BondType.edgeLetterOrNull('H'));
        assertEquals("H", BondType.edgeLetterOrNull('h'));
        assertEquals("S", BondType.edgeLetterOrNull('S'));
        assertEquals("S", BondType.edgeLetterOrNull('s'));
    }

    @Test
    @DisplayName("edgeLetterOrNull returns null for anything else, never a guessed value")
    void edgeLetterOrNullRejectsEverythingElse() {
        assertNull(BondType.edgeLetterOrNull('.'));
        assertNull(BondType.edgeLetterOrNull('?'));
        assertNull(BondType.edgeLetterOrNull('-'));
        assertNull(BondType.edgeLetterOrNull('+'));
        assertNull(BondType.edgeLetterOrNull('B')); // e.g. mc-annotate's "Bifurcated" edge code
        assertNull(BondType.edgeLetterOrNull('O')); // e.g. an atom name truncated to one letter
    }

    @Test
    @DisplayName("extractRawEdges parses a cis/trans-prefixed code without BondType.fromString's reorder")
    void extractRawEdgesPreservesOrder() {
        assertArrayEquals(new String[] { "S", "W" }, BondType.extractRawEdges("cSW"));
        assertArrayEquals(new String[] { "H", "W" }, BondType.extractRawEdges("tHW"));
        assertArrayEquals(new String[] { "W", "H" }, BondType.extractRawEdges("cWH"));
    }

    @Test
    @DisplayName("extractRawEdges handles short, malformed, or partially-unknown codes without guessing")
    void extractRawEdgesHandlesMalformedInput() {
        assertArrayEquals(new String[] { null, null }, BondType.extractRawEdges(null));
        assertArrayEquals(new String[] { null, null }, BondType.extractRawEdges("c"));
        assertArrayEquals(new String[] { null, null }, BondType.extractRawEdges("--")); // x3dna's own placeholder
        assertArrayEquals(new String[] { "W", null }, BondType.extractRawEdges("cW.")); // x3dna partial value
    }

    @Test
    @DisplayName("fromString's canonicalisation is unaffected by the new helpers (WP4 task #10 changes nothing here)")
    void fromStringCanonicalisationUnchanged() {
        // These are the exact real, non-canonical-order values found in the test samples
        // (FR3D's "bp", x3dna's "LW", RNApolis' interaction type). fromString must keep
        // resolving them to the same symmetric family as before this task.
        assertEquals(BondType.LEONTIS_WESTHOF_cWS, BondType.fromString("cSW"));
        assertEquals(BondType.LEONTIS_WESTHOF_cWH, BondType.fromString("cHW"));
        assertEquals(BondType.LEONTIS_WESTHOF_cHS, BondType.fromString("cSH"));
        assertEquals(BondType.LEONTIS_WESTHOF_tHS, BondType.fromString("tSH"));
        assertEquals(BondType.LEONTIS_WESTHOF_tWS, BondType.fromString("tSW"));
    }
}
