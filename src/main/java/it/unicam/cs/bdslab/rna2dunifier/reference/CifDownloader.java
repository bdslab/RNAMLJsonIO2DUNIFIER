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

import java.io.File;
import java.io.IOException;

/**
 * Obtains the mmCIF file of a PDB entry. It is the only place where the library may use the network, so that
 * it can be replaced (for instance in tests) by an implementation that does not.
 *
 * @see RcsbCifDownloader
 */
public interface CifDownloader {
    /**
     * Downloads the mmCIF file of a PDB entry into a temporary file.
     *
     * @param pdbId the PDB ID (four characters, such as {@code 4PLX}, or the extended form, such as {@code pdb_00004plx})
     * @return the temporary {@code .cif} file; the caller deletes it
     * @throws IllegalArgumentException if {@code pdbId} is not a valid PDB ID
     * @throws IOException              if the file cannot be downloaded or written
     */
    File download(String pdbId) throws IOException;
}
