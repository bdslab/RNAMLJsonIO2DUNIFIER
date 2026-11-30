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

package it.unicam.cs.bdslab.rna2dunifier;

/**
 * Output formats that {@link RnaUnifier} can produce from a parsed RNA secondary structure.
 *
 * @see RnaUnifier
 */
public enum OutputFormat {
    /** Canonical BPSEQ: one row per position, with the partner of the canonical (cWW) pair, or 0 if unpaired. */
    BPSEQ,

    /** Extended BPSEQ: a header and, for every position, the partners for each Leontis-Westhof bond type. */
    BPSEQE,

    /** An RNAML document. */
    RNAML,

    /** A JSON document, following the current JSON export schema. */
    JSON,
}
