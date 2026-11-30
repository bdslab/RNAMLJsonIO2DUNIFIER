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

/**
 * Base type for a single annotated interaction between residues (a base pair,
 * a stacking interaction, or a base triple), carrying the {@link AnalysisProvenance}
 * that describes where it came from.
 *
 * @author Leonardo Castignani
 * @see AnalysisProvenance
 * @see BasePairInteraction
 * @see StackingInteraction
 * @see BaseTripleInteraction
 */
public abstract class Interaction {

    private final AnalysisProvenance provenance;

    /**
     * Constructs an interaction with the given provenance.
     *
     * @param provenance the provenance describing the source of this interaction
     */
    protected Interaction(AnalysisProvenance provenance) {
        this.provenance = provenance;
    }

    /**
     * Returns the provenance of this interaction.
     *
     * @return the {@link AnalysisProvenance}
     */
    public AnalysisProvenance getProvenance() {
        return provenance;
    }
}
