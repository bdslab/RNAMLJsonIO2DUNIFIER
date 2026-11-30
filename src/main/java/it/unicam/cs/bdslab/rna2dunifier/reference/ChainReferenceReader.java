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
import java.io.FileInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;
import java.util.Objects;
import org.biojava.nbio.structure.Chain;
import org.biojava.nbio.structure.Group;
import org.biojava.nbio.structure.GroupType;
import org.biojava.nbio.structure.ResidueNumber;
import org.biojava.nbio.structure.Structure;
import org.biojava.nbio.structure.chem.ChemCompGroupFactory;
import org.biojava.nbio.structure.chem.ChemCompProvider;
import org.biojava.nbio.structure.chem.ReducedChemCompProvider;
import org.biojava.nbio.structure.io.FileParsingParameters;
import org.biojava.nbio.structure.io.PDBFileParser;
import org.biojava.nbio.structure.io.cif.CifStructureConverter;
import org.rcsb.cif.CifIO;
import org.rcsb.cif.model.CifFile;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Reads the reference numbering of one chain from a local structure file, with BioJava and
 * without any network access.
 *
 * <p>Three cases, told apart by the file type and by the content of the chain:
 * <ol>
 *   <li>{@code .pdb} / {@code .ent}: {@link ReferenceSource#PDB}. There is no SEQRES: the position is the
 *       ordinal (1..N) among the nucleotide residues with atoms of the chain, in file order.</li>
 *   <li>{@code .cif}, the chain has no full sequence ({@link ReferenceSource#MMCIF_WITHOUT_SEQRES}): a
 *       polymer chain whose {@code getSeqResGroups()} is empty while it has atoms. It is treated as
 *       a PDB file, and a {@code WARN} is logged. This is decided chain by chain.</li>
 *   <li>{@code .cif}, the chain has the full sequence ({@link ReferenceSource#MMCIF_WITH_SEQRES}): one position
 *       for every group of {@code getSeqResGroups()}, that is {@code _entity_poly_seq.num}, with the
 *       {@link ReferenceResidue#modelled() modelled} flag ({@code Group.has3D()}).</li>
 * </ol>
 *
 * <p><strong>Letter of the modified residues.</strong> A residue named exactly A, C, G or U has that letter. For any
 * other residue the letter is the one of its parent, only if the mmCIF file says it in
 * {@code _pdbx_struct_mod_residue} ({@code parent_comp_id} exactly A, C, G or U); otherwise it is {@code N}. The row of the
 * category is found by {@code label_asym_id} and {@code label_seq_id} (the position) when the chain has the full
 * sequence, also for a residue without coordinates, and by {@code auth_asym_id}, {@code auth_seq_id} and insertion code
 * for a chain without it. A PDB file has no such category: its modified residues are always {@code N}. The letter is
 * never deduced from the name of the residue ({@code residueName} is not changed). BioJava does not give the parent
 * when it reads offline, so the category is read with the CIF library it uses ({@link ModifiedResidueParents}).
 *
 * <p>The chain is selected by its <em>author</em> name ({@code auth_asym_id}, {@code Chain.getName()}), never by
 * {@code label_asym_id}: in 5LZA the id "A" is the 16S rRNA while the name "A" is the 23S rRNA. For an mmCIF file
 * the {@code label_asym_id} of the chain ({@code Chain.getId()}) is kept in {@link ChainReference#labelAsymId()};
 * a PDB file has none.
 *
 * <p><strong>Provisional rule for the nucleotide residues</strong> (cases 1 and 2, which count residues with atoms):
 * a group is a nucleotide residue if its BioJava type is {@code NUCLEOTIDE}, or if it is {@code HETATM} and contains
 * the atom {@code C1'}. Waters, ions and ligands without {@code C1'} are left out. The rule may change.
 * {@code getAlignedResIndex} is deliberately not used in these cases: without SEQRES it falls back silently to the
 * author number.
 *
 * <p><strong>Offline and thread safety.</strong> BioJava's default chemical component provider downloads from
 * RCSB while a structure is read. This class sets a {@link ReducedChemCompProvider} before reading and restores the
 * previous provider in a {@code finally}. That provider is global to the JVM: the access is serialised with a static
 * lock, but this class is not thread-safe with respect to other code that uses BioJava at the same time.
 */
public final class ChainReferenceReader {

    private static final Logger logger = LoggerFactory.getLogger(ChainReferenceReader.class);

    /** Guards the swap of BioJava's global chemical component provider. */
    private static final Object BIOJAVA_LOCK = new Object();

    private ChainReferenceReader() {
        throw new UnsupportedOperationException("Utility class");
    }

    /**
     * Reads the reference of a chain, model 1.
     *
     * @param structureFile the {@code .cif}, {@code .pdb} or {@code .ent} file
     * @param authChainId   the author chain identifier ({@code auth_asym_id})
     * @return the reference of the chain
     * @throws IOException              if the file does not exist, cannot be read or cannot be parsed
     * @throws IllegalArgumentException if the extension is unknown or the chain is not a polymer chain of the file
     * @see #read(File, String, int)
     */
    public static ChainReference read(File structureFile, String authChainId) throws IOException {
        return read(structureFile, authChainId, 1);
    }

    /**
     * Reads the reference of a chain of a model.
     *
     * @param structureFile the {@code .cif}, {@code .pdb} or {@code .ent} file (extension case-insensitive)
     * @param authChainId   the author chain identifier ({@code auth_asym_id})
     * @param modelNumber       the 1-based model number
     * @return the reference of the chain
     * @throws IOException              if the file does not exist, cannot be read, BioJava cannot parse it, or it holds no model
     * @throws IllegalArgumentException if the extension is unknown, {@code modelNumber} is out of range (the message
     *                                  gives the number of models), or the chain is not a polymer chain of the model
     *                                  (the message lists the author chains available)
     */
    public static ChainReference read(File structureFile, String authChainId, int modelNumber) throws IOException {
        Objects.requireNonNull(structureFile, "structureFile");
        Objects.requireNonNull(authChainId, "authChainId");
        boolean mmcif = isMmcif(structureFile);
        if (modelNumber < 1) {
            throw new IllegalArgumentException("modelNumber must be >= 1: " + modelNumber);
        }

        synchronized (BIOJAVA_LOCK) {
            ChemCompProvider previous = ChemCompGroupFactory.getChemCompProvider();
            ChemCompGroupFactory.setChemCompProvider(new ReducedChemCompProvider());
            try {
                Parsed parsed = parse(structureFile, mmcif);
                return extract(parsed.structure(), parsed.parents(), structureFile, authChainId, modelNumber, mmcif);
            } finally {
                ChemCompGroupFactory.setChemCompProvider(previous);
            }
        }
    }

    private static boolean isMmcif(File file) {
        String name = file.getName().toLowerCase(Locale.ROOT);
        if (name.endsWith(".cif")) {
            return true;
        }
        if (name.endsWith(".pdb") || name.endsWith(".ent")) {
            return false;
        }
        throw new IllegalArgumentException("Unknown file type (expected .cif, .pdb or .ent): " + file.getName());
    }

    /** The structure, and the parents of the modified residues (none for a PDB file). */
    private record Parsed(Structure structure, ModifiedResidueParents parents) {}

    private static Parsed parse(File file, boolean mmcif) throws IOException {
        FileParsingParameters params = new FileParsingParameters();
        try {
            if (mmcif) {
                // the file is read once: the same CifFile gives the structure and _pdbx_struct_mod_residue
                CifFile cifFile = CifIO.readFromPath(file.toPath());
                return new Parsed(CifStructureConverter.fromCifFile(cifFile, params), ModifiedResidueParents.from(cifFile));
            }
            PDBFileParser parser = new PDBFileParser();
            parser.setFileParsingParameters(params);
            try (InputStream is = new FileInputStream(file)) {
                return new Parsed(parser.parsePDBFile(is), ModifiedResidueParents.NONE);
            }
        } catch (RuntimeException e) {
            throw new IOException("Cannot parse " + file.getName() + ": " + e, e);
        }
    }

    private static ChainReference extract(
        Structure structure,
        ModifiedResidueParents parents,
        File file,
        String authChainId,
        int modelNumber,
        boolean mmcif
    ) throws IOException {
        if (structure.nrModels() == 0) {
            // BioJava's PDB parser does not fail on a file with no usable record: it returns an empty structure
            throw new IOException("No model found in " + file.getName() + ": not a readable structure file");
        }
        if (modelNumber > structure.nrModels()) {
            throw new IllegalArgumentException(
                "Model " + modelNumber + " not available in " + file.getName() + ": the structure has " + structure.nrModels() + " model(s)"
            );
        }
        int modelIdx = modelNumber - 1;
        List<Chain> polyChains = structure.getPolyChains(modelIdx);
        List<Chain> matching = polyChains.stream().filter(c -> authChainId.equals(c.getName())).toList();
        if (matching.isEmpty()) {
            List<String> available = polyChains.stream().map(Chain::getName).distinct().toList();
            throw new IllegalArgumentException(
                "Author chain '" + authChainId + "' is not a polymer chain of " + file.getName() + " (model " + modelNumber
                    + "). Author chains available: " + available
            );
        }
        if (matching.size() > 1) {
            throw new IllegalArgumentException(
                "Author chain '" + authChainId + "' is ambiguous in " + file.getName() + ": " + matching.size() + " polymer chains share it"
            );
        }
        Chain chain = matching.get(0);

        if (mmcif && !chain.getSeqResGroups().isEmpty()) {
            return new ChainReference(authChainId, modelNumber, ReferenceSource.MMCIF_WITH_SEQRES, fromSeqRes(chain, parents), chain.getId());
        }
        List<ReferenceResidue> residues = fromAtoms(chain, authChainId, parents);
        if (!mmcif) {
            // a PDB file has no label_asym_id
            return new ChainReference(authChainId, modelNumber, ReferenceSource.PDB, residues, null);
        }
        if (residues.isEmpty()) {
            throw new IllegalArgumentException(
                "Chain '" + authChainId + "' of " + file.getName() + " has neither a full sequence nor nucleotide residues with atoms"
            );
        }
        logger.warn(
            "Chain {} of {} has no SEQRES (no _entity_poly_seq): the reference numbering is the ordinal among the {} nucleotide residues with atoms",
            authChainId,
            file.getName(),
            residues.size()
        );
        return new ChainReference(authChainId, modelNumber, ReferenceSource.MMCIF_WITHOUT_SEQRES, residues, chain.getId());
    }

    /**
     * Case 3: one position per SEQRES group, in {@code _entity_poly_seq} order. The parent of a modified residue is
     * found by {@code label_asym_id} and {@code label_seq_id} (= the position), whether the residue has coordinates or not.
     */
    private static List<ReferenceResidue> fromSeqRes(Chain chain, ModifiedResidueParents parents) {
        List<Group> seqRes = chain.getSeqResGroups();
        List<ReferenceResidue> residues = new ArrayList<>(seqRes.size());
        for (int i = 0; i < seqRes.size(); i++) {
            Group g = seqRes.get(i);
            boolean modelled = g.has3D();
            Integer authSeqId = null;
            String insertionCode = null;
            if (modelled) {
                ResidueNumber rn = g.getResidueNumber();
                authSeqId = rn.getSeqNum();
                insertionCode = insertionCodeOf(rn);
            }
            String name = g.getPDBName().trim();
            Character parent = isStandardName(name) ? null : parents.byLabel(chain.getId(), i + 1);
            residues.add(new ReferenceResidue(i + 1, name, letterOf(name, parent), modelled, authSeqId, insertionCode));
        }
        return residues;
    }

    /**
     * Cases 1 and 2: ordinal among the nucleotide residues with atoms, in file order. For a chain of an mmCIF file
     * without the full sequence the parent of a modified residue is found by author chain, author number and insertion
     * code; a PDB file has no parents ({@link ModifiedResidueParents#NONE}).
     */
    private static List<ReferenceResidue> fromAtoms(Chain chain, String authChainId, ModifiedResidueParents parents) {
        List<ReferenceResidue> residues = new ArrayList<>();
        for (Group g : chain.getAtomGroups()) {
            if (!isNucleotideResidue(g)) {
                continue;
            }
            ResidueNumber rn = g.getResidueNumber();
            String name = g.getPDBName().trim();
            String insertionCode = insertionCodeOf(rn);
            Character parent = isStandardName(name) ? null : parents.byAuthor(authChainId, rn.getSeqNum(), insertionCode);
            residues.add(
                new ReferenceResidue(residues.size() + 1, name, letterOf(name, parent), true, rn.getSeqNum(), insertionCode)
            );
        }
        return residues;
    }

    /** Provisional rule: type NUCLEOTIDE, or HETATM containing the atom C1'. */
    private static boolean isNucleotideResidue(Group g) {
        return g.getType() == GroupType.NUCLEOTIDE || (g.getType() == GroupType.HETATM && g.hasAtom("C1'"));
    }

    private static String insertionCodeOf(ResidueNumber rn) {
        Character c = rn.getInsCode();
        return (c == null || c == ' ') ? null : String.valueOf(c);
    }

    private static boolean isStandardName(String residueName) {
        return residueName.equals("A") || residueName.equals("C") || residueName.equals("G") || residueName.equals("U");
    }

    /**
     * The letter of a residue: its own name if it is exactly A, C, G or U; otherwise the letter of the parent given by
     * the file, or {@code N} when the file gives none.
     */
    private static char letterOf(String residueName, Character parent) {
        if (isStandardName(residueName)) {
            return residueName.charAt(0);
        }
        return parent != null ? parent : 'N';
    }
}
