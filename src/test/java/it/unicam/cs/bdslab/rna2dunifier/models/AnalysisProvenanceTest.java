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
 * Test for {@link AnalysisProvenance}.
 */
@DisplayName("AnalysisProvenance")
class AnalysisProvenanceTest {

    @Test
    @DisplayName("Builder sets all fields correctly")
    void builderSetsAllFields() {
        AnalysisProvenance provenance = new AnalysisProvenance.Builder()
            .setToolName("X3DNA")
            .setToolVersion("DSSR v2.8.1")
            .setExecutionDate("2026-09-04T10:00:00Z")
            .setAnnotationType("base-pair")
            .build();

        assertEquals("X3DNA", provenance.getToolName());
        assertEquals("DSSR v2.8.1", provenance.getToolVersion());
        assertEquals("2026-09-04T10:00:00Z", provenance.getExecutionDate());
        assertEquals("base-pair", provenance.getAnnotationType());
    }

    @Test
    @DisplayName("toolVersion defaults to null when the tool does not report it")
    void toolVersionDefaultsToNull() {
        AnalysisProvenance provenance = new AnalysisProvenance.Builder()
            .setToolName("RNAVIEW")
            .setExecutionDate("2026-09-04T10:00:00Z")
            .setAnnotationType("base-pair")
            .build();

        assertNull(provenance.getToolVersion());
    }
}
