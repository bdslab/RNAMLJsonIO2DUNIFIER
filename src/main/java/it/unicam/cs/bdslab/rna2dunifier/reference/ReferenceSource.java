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

/**
 * Where the numbering of a {@link ChainReference} comes from.
 *
 * @see ChainReferenceReader
 */
public enum ReferenceSource {
    /**
     * A local PDB file. There is no SEQRES: the positions are the ordinal (1..N) among the
     * nucleotide residues with atoms of the chain.
     */
    PDB,

    /**
     * A local mmCIF file with the full sequence ({@code _entity_poly_seq}) of the chain: the positions
     * are {@code _entity_poly_seq.num}, including the residues without coordinates.
     */
    MMCIF_WITH_SEQRES,

    /**
     * A local mmCIF file in which the chain has no full sequence (a polymer chain with atoms and no
     * SEQRES groups). It is treated like a PDB file: the positions are the ordinal among the
     * nucleotide residues with atoms.
     */
    MMCIF_WITHOUT_SEQRES,
}
