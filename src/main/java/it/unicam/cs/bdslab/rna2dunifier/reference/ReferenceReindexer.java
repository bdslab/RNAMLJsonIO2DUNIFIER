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

import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rna2dunifier.parser.ToolType;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Objects;
import java.util.Set;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Moves the positions of a parsed structure onto the reference numbering of a chain: the position of a
 * residue in the full reference sequence ({@code _entity_poly_seq.num}, 1..N, with the residues without
 * coordinates included), instead of the numbering of the annotation tool.
 *
 * <p>The result is a new {@link ExtendedRNASecondaryStructure}; the input is not modified. It is meant to be
 * produced before the enrichment and the exporters. Its sequence is {@link ChainReference#sequence()}, so the
 * residues of the reference without coordinates are in the sequence and in no pair.
 *
 * <p><strong>Six tools (FR3D, x3dna, mc-annotate, RNAview, Barnaba, bpnet): by author number.</strong> Each side of
 * each pair is looked up in the reference by its author number ({@link ResidueId#getAuthSeqId()}) and insertion code
 * ({@link ResidueId#getInsertionCode()}), among the modelled residues of the reference
 * ({@link ChainReference#findByAuthor(int, String)}). A pair is discarded, with one {@code WARN} that gives the
 * reason, if one of its two residues:
 * <ul>
 *   <li>has no {@code ResidueId} or no author number;</li>
 *   <li>has an author chain ({@link ResidueId#getAuthAsymId()}, when not {@code null}) different from
 *       {@link ChainReference#authChainId()} (several chains are not defined);</li>
 *   <li>cannot be identified in the reference by the rules below.</li>
 * </ul>
 *
 * <p><strong>Insertion codes.</strong> Whether a residue without a code has none, or the code is simply unknown,
 * depends on the tool: see {@link ExtendedRNASecondaryStructure#reportsInsertionCodes()}.
 * <ul>
 *   <li>A residue <em>with</em> a code is looked up by the exact key (number, code), whatever the tool. It is not
 *       identified if the reference has no modelled residue with that number and code.</li>
 *   <li>A residue without a code, from a tool that reports the codes, is looked up by the exact key (number, no
 *       code). It is not identified if there is none, also when the number exists with codes only.</li>
 *   <li>A residue without a code, from a tool that does not report the codes, is identified only if its number is
 *       not ambiguous: it is not if the number does not exist, if it exists with codes only, or if it exists both
 *       without and with a code (no residue is then preferred; a {@code WARN} is also logged, once per such
 *       number).</li>
 * </ul>
 *
 * <p><strong>RNApolis: by modelled flags.</strong> It has only the dot-bracket, with no author numbers: the compacted
 * index of a residue (its ordinal among the residues with coordinates) is mapped to the reference position of the
 * corresponding modelled residue. The number of modelled residues of the reference must equal the length of the
 * sequence of the structure, otherwise an {@link IllegalArgumentException} is thrown.
 *
 * <p>Every pair that is kept is rebuilt with all its fields, only the positions and the two {@link ResidueId} changing.
 * The nucleotides of the pair stay those of the tool. If the tool letter and the reference letter are both one of
 * A, C, G, U and differ, a {@code WARN} is logged (wrong numbering or chain), and the pair is kept.
 *
 * <p>The new {@link ResidueId}s copy the fields of the original, then set {@code labelSeqId} (the reference position)
 * only for {@link ReferenceSource#MMCIF_WITH_SEQRES}, and {@code labelAsymId} from
 * {@link ChainReference#labelAsymId()}; what is not available stays {@code null}. Their {@code modelId} is always the
 * model of the reference ({@link ChainReference#modelNumber()}), whatever the original says: the positions and the
 * author numbers come from that model, so the residues are residues of that model.
 */
public final class ReferenceReindexer {

    private static final Logger logger = LoggerFactory.getLogger(ReferenceReindexer.class);

    private ReferenceReindexer() {
        throw new UnsupportedOperationException("Utility class");
    }

    /**
     * Reindexes a structure onto the reference numbering.
     *
     * @param structure the structure parsed from the output of a tool; not modified
     * @param toolType  the tool that produced it (RNApolis is aligned by modelled flags, every other tool by author number)
     * @param reference the reference numbering of the chain
     * @return a new structure with the positions of the reference, without the pairs that cannot be aligned
     * @throws NullPointerException     if an argument is {@code null}
     * @throws IllegalArgumentException for RNApolis, if the number of modelled residues of the reference differs from
     *                                  the length of the sequence of the structure
     */
    public static ExtendedRNASecondaryStructure reindex(
        ExtendedRNASecondaryStructure structure,
        ToolType toolType,
        ChainReference reference
    ) {
        Objects.requireNonNull(structure, "structure");
        Objects.requireNonNull(toolType, "toolType");
        Objects.requireNonNull(reference, "reference");

        ExtendedRNASecondaryStructure.Builder builder = new ExtendedRNASecondaryStructure.Builder()
            .setSequence(reference.sequence());
        structure.getHeaderInfo().forEach(builder::addHeaderInfo);

        int kept = toolType == ToolType.RNAPOLIS
            ? reindexByModelledFlags(structure, reference, builder)
            : reindexByAuthorNumber(structure, toolType, reference, builder);

        int total = structure.getPairs().size();
        logger.info(
            "Reindexed {} on chain {}: {} pairs in, {} kept, {} discarded",
            toolType,
            reference.authChainId(),
            total,
            kept,
            total - kept
        );
        return builder.build();
    }

    // ------------------------------------------------------------------ //
    //  Six tools: by author number                                        //
    // ------------------------------------------------------------------ //

    /** The outcome of the lookup of one side of a pair: the reference residue, or the reason why there is none. */
    private record Lookup(ReferenceResidue residue, String failure) {}

    private static int reindexByAuthorNumber(
        ExtendedRNASecondaryStructure structure,
        ToolType toolType,
        ChainReference reference,
        ExtendedRNASecondaryStructure.Builder builder
    ) {
        Set<Integer> ambiguousLogged = new HashSet<>();
        boolean reportsCodes = structure.reportsInsertionCodes();
        int kept = 0;
        for (Pair pair : structure.getPairs()) {
            Lookup first = lookup(pair.getResidue1(), reportsCodes, reference, toolType, ambiguousLogged);
            Lookup second = first.failure() != null
                ? null
                : lookup(pair.getResidue2(), reportsCodes, reference, toolType, ambiguousLogged);
            String failure = first.failure() != null ? first.failure() : second.failure();
            if (failure != null) {
                logger.warn(
                    "{}: pair ({}, {}) discarded: {}",
                    toolType,
                    describe(pair.getResidue1()),
                    describe(pair.getResidue2()),
                    failure
                );
                continue;
            }
            builder.addPair(rebuild(pair, first.residue(), second.residue(), pair.getResidue1(), pair.getResidue2(), reference, toolType));
            kept++;
        }
        return kept;
    }

    private static Lookup lookup(
        ResidueId id,
        boolean reportsInsertionCodes,
        ChainReference reference,
        ToolType toolType,
        Set<Integer> ambiguousLogged
    ) {
        if (id == null) {
            return new Lookup(null, "no residue identity");
        }
        Integer number = id.getAuthSeqId();
        if (number == null) {
            return new Lookup(null, "no author number");
        }
        if (id.getAuthAsymId() != null && !id.getAuthAsymId().equals(reference.authChainId())) {
            return new Lookup(
                null,
                "chain " + id.getAuthAsymId() + " is not the reference chain " + reference.authChainId()
            );
        }
        String code = id.getInsertionCode();
        List<ReferenceResidue> sameNumber = reference.findAllByAuthSeqId(number);
        ReferenceResidue found = reference.findByAuthor(number, code).orElse(null);
        if (code != null) {
            return found != null ? new Lookup(found, null) : new Lookup(null, missingCode(number, code, sameNumber));
        }
        if (found == null) {
            if (sameNumber.isEmpty()) {
                return new Lookup(null, "number " + number + " is not a modelled residue of the reference");
            }
            return new Lookup(null, "number " + number + " exists in the reference only with an insertion code");
        }
        boolean ambiguous = sameNumber.stream().anyMatch(r -> r.insertionCode() != null);
        if (reportsInsertionCodes || !ambiguous) {
            return new Lookup(found, null);
        }
        if (ambiguousLogged.add(number)) {
            logger.warn(
                "{}: author number {} is ambiguous in the reference (also with an insertion code) and the tool does not report the code: the pairs that use it are discarded",
                toolType,
                number
            );
        }
        return new Lookup(null, "number " + number + " is ambiguous in the reference and the tool does not report the insertion code");
    }

    /** Why a residue given with an insertion code is not in the reference, and which residues have its number. */
    private static String missingCode(int number, String code, List<ReferenceResidue> sameNumber) {
        String reason = "residue " + number + "^" + code + " is not a modelled residue of the reference";
        if (sameNumber.isEmpty()) {
            return reason + " (no residue has number " + number + ")";
        }
        List<String> codes = sameNumber.stream().map(r -> r.insertionCode() == null ? "none" : r.insertionCode()).toList();
        return reason + " (number " + number + " exists with insertion code: " + String.join(", ", codes) + ")";
    }

    private static String describe(ResidueId id) {
        if (id == null || id.getAuthSeqId() == null) {
            return "?";
        }
        return id.getInsertionCode() == null ? String.valueOf(id.getAuthSeqId()) : id.getAuthSeqId() + "^" + id.getInsertionCode();
    }

    // ------------------------------------------------------------------ //
    //  RNApolis: by modelled flags                                        //
    // ------------------------------------------------------------------ //

    private static int reindexByModelledFlags(
        ExtendedRNASecondaryStructure structure,
        ChainReference reference,
        ExtendedRNASecondaryStructure.Builder builder
    ) {
        List<ReferenceResidue> modelled = new ArrayList<>();
        for (ReferenceResidue r : reference.residues()) {
            if (r.modelled()) {
                modelled.add(r);
            }
        }
        String sequence = structure.getSequence();
        int sequenceLength = sequence == null ? 0 : sequence.length();
        if (sequenceLength == 0) {
            throw new IllegalArgumentException(
                "The RNApolis structure has no sequence, so it cannot be aligned: the reference has " + modelled.size()
                    + " modelled residues"
            );
        }
        if (modelled.size() != sequenceLength) {
            throw new IllegalArgumentException(
                "The RNApolis sequence has " + sequenceLength + " residues but the reference (chain "
                    + reference.authChainId() + ") has " + modelled.size() + " modelled residues"
            );
        }

        int kept = 0;
        for (Pair pair : structure.getPairs()) {
            int i1 = pair.getPos1();
            int i2 = pair.getPos2();
            if (i1 < 0 || i1 >= modelled.size() || i2 < 0 || i2 >= modelled.size()) {
                logger.warn(
                    "{}: pair ({}, {}) discarded: position out of the sequence of {} residues",
                    ToolType.RNAPOLIS,
                    i1 + 1,
                    i2 + 1,
                    modelled.size()
                );
                continue;
            }
            builder.addPair(rebuild(pair, modelled.get(i1), modelled.get(i2), pair.getResidue1(), pair.getResidue2(), reference, ToolType.RNAPOLIS));
            kept++;
        }
        return kept;
    }

    // ------------------------------------------------------------------ //
    //  Common                                                             //
    // ------------------------------------------------------------------ //

    private static Pair rebuild(
        Pair pair,
        ReferenceResidue ref1,
        ReferenceResidue ref2,
        ResidueId original1,
        ResidueId original2,
        ChainReference reference,
        ToolType toolType
    ) {
        checkLetter(pair.getNucleotide1(), ref1, toolType);
        checkLetter(pair.getNucleotide2(), ref2, toolType);
        boolean fromReference = toolType == ToolType.RNAPOLIS;
        return new Pair.Builder()
            .setPos1(ref1.position() - 1)
            .setPos2(ref2.position() - 1)
            .setType(pair.getType())
            .setNucleotide1(pair.getNucleotide1())
            .setNucleotide2(pair.getNucleotide2())
            .setFirstEdge(pair.getFirstEdge())
            .setSecondEdge(pair.getSecondEdge())
            .setStrandOrientation(pair.getStrandOrientation())
            .setSaengerClassification(pair.getSaengerClassification())
            .setStackingTopology(pair.getStackingTopology())
            .setResidue1(residueId(original1, ref1, reference, fromReference))
            .setResidue2(residueId(original2, ref2, reference, fromReference))
            .build();
    }

    /**
     * Builds the new {@link ResidueId}. With the author numbering of the tool ({@code fromReference == false}) it
     * copies the original; for RNApolis, which reports no residue identity, the author data come from the reference
     * residue (they are real data of the reference).
     */
    private static ResidueId residueId(
        ResidueId original,
        ReferenceResidue refResidue,
        ChainReference reference,
        boolean fromReference
    ) {
        ResidueId.Builder b = fromReference ? residueIdBuilder(refResidue, reference) : new ResidueId.Builder();
        if (original != null) {
            b.setPdbId(original.getPdbId());
            if (!fromReference) {
                b
                    .setAuthAsymId(original.getAuthAsymId())
                    .setAuthSeqId(original.getAuthSeqId())
                    .setInsertionCode(original.getInsertionCode())
                    .setResidueName(original.getResidueName());
            }
        }
        if (!fromReference) {
            setLabels(b, refResidue, reference);
        }
        // the model of the reference wins over the one of the original (no tool reports one today)
        b.setModelId(reference.modelNumber());
        return b.build();
    }

    /**
     * Returns a {@link ResidueId.Builder} already filled with what the reference says about a residue: the author
     * chain of the reference, the author number and insertion code of the residue ({@code null} if it has no
     * coordinates), its residue name, the label fields ({@code labelSeqId} is the position only for
     * {@link ReferenceSource#MMCIF_WITH_SEQRES}) and the model of the reference ({@code modelId} is
     * {@link ChainReference#modelNumber()}). The caller can add what the reference does not know ({@code pdbId})
     * and build it.
     *
     * <p>It is the single place where a {@link ResidueId} is built from a {@link ReferenceResidue}: the reindexer
     * uses it for RNApolis, and the enrichment uses it for the residues of the reference without interactions.
     *
     * @param residue   the residue of the reference
     * @param reference the reference the residue belongs to
     * @return a builder with the fields above set
     */
    public static ResidueId.Builder residueIdBuilder(ReferenceResidue residue, ChainReference reference) {
        Objects.requireNonNull(residue, "residue");
        Objects.requireNonNull(reference, "reference");
        ResidueId.Builder b = new ResidueId.Builder()
            .setAuthAsymId(reference.authChainId())
            .setAuthSeqId(residue.authSeqId())
            .setInsertionCode(residue.insertionCode())
            .setResidueName(residue.residueName())
            .setModelId(reference.modelNumber());
        setLabels(b, residue, reference);
        return b;
    }

    private static void setLabels(ResidueId.Builder b, ReferenceResidue residue, ChainReference reference) {
        // The label position exists only when the reference has the full sequence (_entity_poly_seq)
        b
            .setLabelSeqId(reference.source() == ReferenceSource.MMCIF_WITH_SEQRES ? residue.position() : null)
            .setLabelAsymId(reference.labelAsymId());
    }

    private static void checkLetter(String toolNucleotide, ReferenceResidue refResidue, ToolType toolType) {
        if (toolNucleotide == null || toolNucleotide.length() != 1) {
            return;
        }
        char tool = toolNucleotide.charAt(0);
        char ref = refResidue.letter();
        if (isStandard(tool) && isStandard(ref) && tool != ref) {
            logger.warn(
                "{}: the tool says {} but the reference position {} is {}: wrong numbering or chain?",
                toolType,
                tool,
                refResidue.position(),
                ref
            );
        }
    }

    private static boolean isStandard(char c) {
        return c == 'A' || c == 'C' || c == 'G' || c == 'U';
    }
}
