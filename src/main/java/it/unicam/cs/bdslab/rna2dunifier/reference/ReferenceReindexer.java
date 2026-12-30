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
import java.util.Locale;
import java.util.Objects;
import java.util.Set;
import java.util.SortedMap;
import java.util.TreeMap;
import java.util.stream.Collectors;
import java.util.stream.Stream;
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
 * <p>What a tool says about a residue decides how it is found in the reference. There are three families. In all of
 * them only the modelled residues (the ones with coordinates) can be found, and a pair that cannot be aligned is
 * discarded as a whole, with one {@code WARN} that gives the reason.
 *
 * <p><strong>1. By author number and insertion code (FR3D, x3dna, mc-annotate, Barnaba).</strong> Each side of each
 * pair is looked up in the reference by its author number ({@link ResidueId#getAuthSeqId()}) and insertion code
 * ({@link ResidueId#getInsertionCode()}) ({@link ChainReference#findByAuthor(int, String)}). A pair is discarded if
 * one of its two residues:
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
 *   <li>A residue <em>with</em> a code is looked up by the exact key (number, code), whether or not the tool reports
 *       the codes. It is not identified if the reference has no modelled residue with that number and code.</li>
 *   <li>A residue without a code, from a tool that reports the codes, is looked up by the exact key (number, no
 *       code). It is not identified if there is none, also when the number exists with codes only.</li>
 *   <li>A residue without a code, from a tool that does not report the codes, is identified only if its number is
 *       not ambiguous: it is not if the number does not exist, if it exists with codes only, or if it exists both
 *       without and with a code (no residue is then preferred; a {@code WARN} is also logged, once per such
 *       number).</li>
 * </ul>
 *
 * <p><strong>2. By compacted index, with checks (RNAview, bpnet).</strong> The position of a residue in the parsed
 * structure ({@link Pair#getPos1()}, {@link Pair#getPos2()}: the assigned number of RNAview, the serial number of
 * bpnet) is already an exact identification: it is the ordinal of the residue among the modelled residues of the
 * chain. The author number printed by the tool does not carry the insertion code, so it cannot identify the residue,
 * but with the author chain it checks the index. A pair is discarded if one of its two residues:
 * <ul>
 *   <li>has an author chain ({@link ResidueId#getAuthAsymId()}, when not {@code null}) that is not accepted for the
 *       reference chain (see below);</li>
 *   <li>has a position beyond the modelled residues of the reference;</li>
 *   <li>has no {@code ResidueId} or no author number;</li>
 *   <li>has an author number different from the one of the modelled residue at that index (wrong numbering or
 *       chain).</li>
 * </ul>
 * For each side the chain is checked first, and the {@code WARN} gives the first check that fails.
 *
 * <p><strong>Author chain in this family.</strong> bpnet writes it in full: it must be equal to
 * {@link ChainReference#authChainId()}, with the same case. RNAview writes the chain in upper case (the chain
 * {@code v} of 5LZA is written {@code V}), so for RNAview the comparison ignores the case, both in the equality and in
 * the rule below. RNAview can also write the chain shortened: it is accepted if it is equal to the one of the
 * reference, or if the one of the reference ends with it. The only shortened chain observed is {@code V} for
 * {@code AV} (4V9D): the rule by ending is inferred from that example, it is not a guaranteed behaviour of RNAview.
 * So, with RNAview only, a reference of another chain whose name also ends with the chain read ({@code BV} when the
 * output is the one of {@code AV}) passes the chain check, and if the two chains have the same numbering they cannot
 * be told apart with certainty: when the chain read is accepted only because it is shortened, one {@code WARN} for the
 * structure gives the two chains. A chain that differs only by the case gives none. If the reference file has two
 * chains that differ only by the case (such as {@code v} and {@code V} of 5LZA), the chain of the reference is always the one that the caller asks for, and the file of RNAview is taken to
 * describe that single chain. A {@code null} chain is not compared. Neither the sequence of the structure nor its
 * length is used.
 *
 * <p><strong>3. By modelled flags (RNApolis).</strong> It has only the dot-bracket, with no author numbers: the
 * compacted index of a residue (its ordinal among the residues with coordinates) is mapped to the reference position
 * of the corresponding modelled residue. There is nothing to check the index against, so the number of modelled
 * residues of the reference must equal the length of the sequence of the structure, otherwise an
 * {@link IllegalArgumentException} is thrown.
 *
 * <p>Every pair that is kept is rebuilt with all its fields, only the positions and the two {@link ResidueId} changing.
 * The nucleotides of the pair stay those of the tool.
 *
 * <p><strong>Check of the letters.</strong> For every tool, at the end, the letters of the tool are compared with the ones
 * of the reference, on the pairs that are kept. The compared residues are the distinct reference positions where both
 * letters are one of A, C, G, U; a position is different if at least one pair gives it a letter that is not the one of
 * the reference, and it counts once.
 * <ul>
 *   <li>No different residue: nothing is reported.</li>
 *   <li>At least 10 compared residues, and at least 20% of them different: the numbering, the chain or the structure is
 *       probably wrong, and an {@link IllegalArgumentException} is thrown. An example is the output of Barnaba on a PDB file that
 *       was renumbered, without its residue map: its indices are taken for author numbers.</li>
 *   <li>Otherwise one {@code WARN} gives the same numbers and the first different positions, and the pairs are kept.</li>
 * </ul>
 *
 * <p>The new {@link ResidueId}s keep the {@code pdbId} of the original. Their author data are:
 * <ul>
 *   <li>family 1: chain, number, insertion code and residue name of the original;</li>
 *   <li>family 2: chain, number (the one the tool printed) and insertion code of the reference residue, with the
 *       residue name of the original;</li>
 *   <li>family 3: chain, number, insertion code and residue name of the reference residue.</li>
 * </ul>
 * Then {@code labelSeqId} (the reference position) is set only for {@link ReferenceSource#MMCIF_WITH_SEQRES}, and
 * {@code labelAsymId} comes from {@link ChainReference#labelAsymId()}; what is not available stays {@code null}.
 * Their {@code modelId} is always the model of the reference ({@link ChainReference#modelNumber()}), whatever the
 * original says: the positions and the author data come from that model, so the residues are residues of that model.
 */
public final class ReferenceReindexer {

    private static final Logger logger = LoggerFactory.getLogger(ReferenceReindexer.class);

    /**
     * The least number of compared residues for which different letters can reject the structure: with fewer residues
     * the percentage says little, and they are only reported.
     */
    private static final int MIN_COMPARED_RESIDUES = 10;

    /** The percentage of different residues, among the compared ones, from which the structure is rejected. */
    private static final int REJECTED_DIFFERENT_PERCENT = 20;

    /** How many different positions the warning lists. */
    private static final int MAX_LISTED_POSITIONS = 10;

    private ReferenceReindexer() {
        throw new UnsupportedOperationException("Utility class");
    }

    /** How the residues of a tool are found in the reference: the three families described above. */
    private enum Alignment {
        AUTHOR_NUMBER,
        COMPACT_INDEX,
        MODELLED_FLAGS
    }

    private static Alignment alignmentOf(ToolType toolType) {
        return switch (toolType) {
            case FR3D, X3DNA, MCANNOTATE, BARNABA -> Alignment.AUTHOR_NUMBER;
            case RNAVIEW, BPNET -> Alignment.COMPACT_INDEX;
            case RNAPOLIS -> Alignment.MODELLED_FLAGS;
        };
    }

    /**
     * Reindexes a structure onto the reference numbering.
     *
     * @param structure the structure parsed from the output of a tool; not modified
     * @param toolType  the tool that produced it, which decides how the residues are found: FR3D, x3dna, mc-annotate
     *                  and Barnaba by author number and insertion code; RNAview and bpnet by compacted index, checked
     *                  against the author chain and number; RNApolis by compacted index and modelled flags
     * @param reference the reference numbering of the chain
     * @return a new structure with the positions of the reference, without the pairs that cannot be aligned
     * @throws NullPointerException     if an argument is {@code null}
     * @throws IllegalArgumentException for RNApolis, if the number of modelled residues of the reference differs from
     *                                  the length of the sequence of the structure; for every tool, if at least 10
     *                                  residues of the kept pairs can be compared with the reference and at least 20% of
     *                                  them have a different letter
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

        int kept = switch (alignmentOf(toolType)) {
            case AUTHOR_NUMBER -> reindexByAuthorNumber(structure, toolType, reference, builder);
            case COMPACT_INDEX -> reindexByCompactIndex(structure, toolType, reference, builder);
            case MODELLED_FLAGS -> reindexByModelledFlags(structure, reference, builder);
        };

        int total = structure.getPairs().size();
        logger.info(
            "Reindexed {} on chain {}: {} pairs in, {} kept, {} discarded",
            toolType,
            reference.authChainId(),
            total,
            kept,
            total - kept
        );
        ExtendedRNASecondaryStructure reindexed = builder.build();
        checkLetters(reindexed, toolType, reference);
        return reindexed;
    }

    // ------------------------------------------------------------------ //
    //  By author number and insertion code                                //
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
                warnDiscarded(toolType, pair, failure);
                continue;
            }
            builder.addPair(rebuild(pair, first.residue(), second.residue(), pair.getResidue1(), pair.getResidue2(), reference, toolType));
            kept++;
        }
        return kept;
    }

    private static void warnDiscarded(ToolType toolType, Pair pair, String failure) {
        logger.warn(
            "{}: pair ({}, {}) discarded: {}",
            toolType,
            describe(pair.getResidue1()),
            describe(pair.getResidue2()),
            failure
        );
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
    //  By compacted index, with checks on the author chain and number     //
    // ------------------------------------------------------------------ //

    private static int reindexByCompactIndex(
        ExtendedRNASecondaryStructure structure,
        ToolType toolType,
        ChainReference reference,
        ExtendedRNASecondaryStructure.Builder builder
    ) {
        warnShortenedChain(structure, toolType, reference);
        List<ReferenceResidue> modelled = modelledResidues(reference);
        int kept = 0;
        for (Pair pair : structure.getPairs()) {
            Lookup first = lookupByIndex(pair.getPos1(), pair.getResidue1(), modelled, reference, toolType);
            Lookup second = first.failure() != null
                ? null
                : lookupByIndex(pair.getPos2(), pair.getResidue2(), modelled, reference, toolType);
            String failure = first.failure() != null ? first.failure() : second.failure();
            if (failure != null) {
                warnDiscarded(toolType, pair, failure);
                continue;
            }
            builder.addPair(rebuild(pair, first.residue(), second.residue(), pair.getResidue1(), pair.getResidue2(), reference, toolType));
            kept++;
        }
        return kept;
    }

    /**
     * The modelled residue at a zero-based compacted index, if the tool gave for it an author chain accepted for the
     * reference chain and the same author number. The messages count from 1, as the tools do.
     */
    private static Lookup lookupByIndex(
        int index,
        ResidueId id,
        List<ReferenceResidue> modelled,
        ChainReference reference,
        ToolType toolType
    ) {
        if (id != null && !acceptsChain(toolType, id.getAuthAsymId(), reference.authChainId())) {
            return new Lookup(null, wrongChain(toolType, id.getAuthAsymId(), reference.authChainId()));
        }
        if (index < 0 || index >= modelled.size()) {
            return new Lookup(null, "position " + (index + 1) + " is out of the " + modelled.size() + " modelled residues of the reference");
        }
        if (id == null) {
            return new Lookup(null, "no residue identity");
        }
        ReferenceResidue found = modelled.get(index);
        Integer number = id.getAuthSeqId();
        if (number == null) {
            return new Lookup(
                null,
                "modelled residue " + (index + 1) + ": the tool gives no author number, the reference has " + found.authSeqId()
            );
        }
        if (!number.equals(found.authSeqId())) {
            return new Lookup(
                null,
                "modelled residue " + (index + 1) + ": the tool gives author number " + number + ", the reference has "
                    + found.authSeqId() + " (wrong numbering or chain?)"
            );
        }
        return new Lookup(found, null);
    }

    /**
     * Whether the author chain read by a tool of the compacted index can be the reference chain: not read, equal, or,
     * for RNAview only, the end of the reference chain (inferred from {@code V} written for {@code AV}). RNAview
     * writes the chain in upper case, so for RNAview only both comparisons ignore the case; for bpnet the chain must
     * be exactly the one of the reference.
     */
    private static boolean acceptsChain(ToolType toolType, String read, String referenceChain) {
        if (read == null) {
            return true;
        }
        if (toolType == ToolType.RNAVIEW) {
            String readChain = read.toUpperCase(Locale.ROOT);
            String reference = referenceChain.toUpperCase(Locale.ROOT);
            return reference.equals(readChain) || reference.endsWith(readChain);
        }
        return read.equals(referenceChain);
    }

    /** One warning if a chain of the structure is accepted only as the end of the name of the reference chain. */
    private static void warnShortenedChain(ExtendedRNASecondaryStructure structure, ToolType toolType, ChainReference reference) {
        String referenceChain = reference.authChainId();
        structure
            .getPairs()
            .stream()
            .flatMap(pair -> Stream.of(pair.getResidue1(), pair.getResidue2()).filter(Objects::nonNull))
            .map(ResidueId::getAuthAsymId)
            .filter(read -> read != null && acceptsChain(toolType, read, referenceChain) && !read.equalsIgnoreCase(referenceChain))
            .findFirst()
            .ifPresent(read ->
                logger.warn(
                    "{}: the tool output has chain {} and the reference chain is {}: {} is accepted as its shortened name, but it can also be another chain, and the two cannot be told apart with certainty",
                    toolType,
                    read,
                    referenceChain,
                    read
                )
            );
    }

    private static String wrongChain(ToolType toolType, String read, String referenceChain) {
        return toolType == ToolType.RNAVIEW
            ? "chain " + read + " is neither the reference chain " + referenceChain + " nor its ending"
            : "chain " + read + " is not the reference chain " + referenceChain;
    }

    // ------------------------------------------------------------------ //
    //  RNApolis: by modelled flags                                        //
    // ------------------------------------------------------------------ //

    private static int reindexByModelledFlags(
        ExtendedRNASecondaryStructure structure,
        ChainReference reference,
        ExtendedRNASecondaryStructure.Builder builder
    ) {
        List<ReferenceResidue> modelled = modelledResidues(reference);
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

    /** The residues of the reference with coordinates, in order: the index in this list is the compacted index. */
    private static List<ReferenceResidue> modelledResidues(ChainReference reference) {
        List<ReferenceResidue> modelled = new ArrayList<>();
        for (ReferenceResidue r : reference.residues()) {
            if (r.modelled()) {
                modelled.add(r);
            }
        }
        return modelled;
    }

    private static Pair rebuild(
        Pair pair,
        ReferenceResidue ref1,
        ReferenceResidue ref2,
        ResidueId original1,
        ResidueId original2,
        ChainReference reference,
        ToolType toolType
    ) {
        Alignment alignment = alignmentOf(toolType);
        return new Pair.Builder()
            .setPos1(ref1.position() - 1)
            .setPos2(ref2.position() - 1)
            .setType(pair.getType())
            .setNucleotide1(pair.getNucleotide1())
            .setNucleotide2(pair.getNucleotide2())
            .setFirstEdge(pair.getFirstEdge())
            .setSecondEdge(pair.getSecondEdge())
            .setCisTransOrientation(pair.getCisTransOrientation())
            .setStrandOrientation(pair.getStrandOrientation())
            .setSaengerClassification(pair.getSaengerClassification())
            .setStackingTopology(pair.getStackingTopology())
            .setResidue1(residueId(original1, ref1, reference, alignment))
            .setResidue2(residueId(original2, ref2, reference, alignment))
            .build();
    }

    /**
     * Builds the new {@link ResidueId}. By author number it copies the author data of the original, which are what
     * identified the residue. Otherwise the author data come from the reference residue, which was identified by its
     * index: for RNAview and bpnet the residue name stays the one of the tool; RNApolis reports no residue identity.
     */
    private static ResidueId residueId(
        ResidueId original,
        ReferenceResidue refResidue,
        ChainReference reference,
        Alignment alignment
    ) {
        boolean byAuthorNumber = alignment == Alignment.AUTHOR_NUMBER;
        ResidueId.Builder b = byAuthorNumber ? new ResidueId.Builder() : residueIdBuilder(refResidue, reference);
        if (original != null) {
            b.setPdbId(original.getPdbId());
            if (byAuthorNumber) {
                b
                    .setAuthAsymId(original.getAuthAsymId())
                    .setAuthSeqId(original.getAuthSeqId())
                    .setInsertionCode(original.getInsertionCode());
            }
            if (alignment != Alignment.MODELLED_FLAGS) {
                b.setResidueName(original.getResidueName());
            }
        }
        if (byAuthorNumber) {
            setLabels(b, refResidue, reference);
        }
        // the model of the reference wins over the one of the original (only the text format of FR3D reports a model, and a
        // file with more than one model is rejected)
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
     * uses it for the residues identified by their index (RNAview, bpnet, RNApolis), and the enrichment uses it for
     * the residues of the reference without interactions.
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

    /**
     * Compares the letters of the kept pairs with the ones of the reference, by distinct reference position: too many
     * different ones reject the structure, some of them are reported with one warning.
     */
    private static void checkLetters(ExtendedRNASecondaryStructure reindexed, ToolType toolType, ChainReference reference) {
        Set<Integer> compared = new HashSet<>();
        SortedMap<Integer, String> different = new TreeMap<>();
        for (Pair pair : reindexed.getPairs()) {
            compareLetter(pair.getNucleotide1(), reference.residueAt(pair.getPos1() + 1), compared, different);
            compareLetter(pair.getNucleotide2(), reference.residueAt(pair.getPos2() + 1), compared, different);
        }
        if (different.isEmpty()) {
            return;
        }
        String counts = toolType + " on chain " + reference.authChainId() + ": " + different.size() + " of the " + compared.size()
            + " compared residues have a letter different from the one of the reference";
        if (compared.size() >= MIN_COMPARED_RESIDUES && different.size() * 100 >= compared.size() * REJECTED_DIFFERENT_PERCENT) {
            throw new IllegalArgumentException(
                counts + ". Probable cause: wrong numbering, chain or structure"
                    + (toolType == ToolType.BARNABA ? ", or a PDB file renumbered before running Barnaba, with no residue map in the output" : "")
            );
        }
        String positions = different.values().stream().limit(MAX_LISTED_POSITIONS).collect(Collectors.joining(", "));
        int others = different.size() - MAX_LISTED_POSITIONS;
        logger.warn(
            "{} (wrong numbering, chain or structure?). The pairs are kept. Positions: {}{}",
            counts,
            positions,
            others > 0 ? " and " + others + " more" : ""
        );
    }

    private static void compareLetter(
        String toolNucleotide,
        ReferenceResidue refResidue,
        Set<Integer> compared,
        SortedMap<Integer, String> different
    ) {
        if (toolNucleotide == null || toolNucleotide.length() != 1) {
            return;
        }
        char tool = toolNucleotide.charAt(0);
        char ref = refResidue.letter();
        if (!isStandard(tool) || !isStandard(ref)) {
            return;
        }
        int position = refResidue.position();
        compared.add(position);
        if (tool != ref) {
            different.putIfAbsent(position, position + " (tool " + tool + ", reference " + ref + ")");
        }
    }

    private static boolean isStandard(char c) {
        return c == 'A' || c == 'C' || c == 'G' || c == 'U';
    }
}
