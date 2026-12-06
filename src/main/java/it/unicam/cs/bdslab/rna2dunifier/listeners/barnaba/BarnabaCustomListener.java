/*
 * Copyright 2026 Francesco Palozzi, Leonardo Castignani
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

package it.unicam.cs.bdslab.rna2dunifier.listeners.barnaba;

import it.unicam.cs.bdslab.barnaba.BarnabaGrammarBaseListener;
import it.unicam.cs.bdslab.barnaba.BarnabaGrammarParser;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import java.text.ParseException;
import java.util.*;
import org.antlr.v4.runtime.Token;
import org.antlr.v4.runtime.misc.ParseCancellationException;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Custom ANTLR listener for parsing Barnaba output files.
 *
 * <p>This listener processes Barnaba grammar parse events to build an
 * {@link ExtendedRNASecondaryStructure} object. It handles:
 * <ul>
 *   <li>Residue specifications (nucleotide type and position mapping)</li>
 *   <li>Interaction lines (base‑pair and stacking annotations)</li>
 *   <li>Comment lines containing sequence information, PDB file names,
 *       skipping directives for uncommon residues and the residue map</li>
 * </ul>
 * The listener rebuilds the RNA sequence from the "# sequence" comment (only the residues
 * listed there are appended: residues that Barnaba skipped get no placeholder, so positions
 * are ordinal over the listed residues) and builds a list of base‑pair interactions with
 * appropriate bond types. Every residue takes one letter of the sequence: a name of more than one
 * character becomes {@code N}, while {@code ResidueId.residueName} keeps the name read.
 *
 * <p>A residue is written {@code name_index_chain}. A file may carry a residue map, one line
 * {@code # residue-map <index> <number> [<code>]} per residue, for a PDB file that was compacted before
 * running Barnaba:
 * <ul>
 *   <li>without map lines, the index of a residue is its author number;</li>
 *   <li>with at least one map line, the index only links the lines of the file: {@code authSeqId} and
 *       {@code insertionCode} come from the map, and the structure declares
 *       {@code reportsInsertionCodes} (a residue without a code has none).</li>
 * </ul>
 * A malformed map line, an index that appears twice in the map, an index of the sequence or of an
 * interaction line without a map entry, or an index that is not an integer in the range of {@code int} rejects the file: the walk ends with a
 * {@link ParseCancellationException} whose cause is a {@link ParseException}, with a message
 * {@code line L:C <description>}, and no structure is built.
 *
 * @author Francesco Palozzi
 * @author Leonardo Castignani
 * @see ExtendedRNASecondaryStructure
 * @see BondType
 */
public class BarnabaCustomListener extends BarnabaGrammarBaseListener {

    private static final Logger logger = LoggerFactory.getLogger(BarnabaCustomListener.class);

    /** Builder for the final RNA secondary structure. */
    private ExtendedRNASecondaryStructure.Builder structureBuilder;

    /** Builder for the current base pair being processed. */
    private Pair.Builder pairBuilder;

    /** The final built structure. */
    private ExtendedRNASecondaryStructure structure;

    /** The author number and insertion code ({@code null} if none) that the residue map gives to an index. */
    private record MappedResidue(int number, String insertionCode) {}

    /** A residue as written in the file; {@code index} is the number that precedes the chain index. */
    private record ResidueText(String name, int index) {}

    /** The residue map of the file, by index; empty if the file has no map line. */
    private final Map<Integer, MappedResidue> residueMap = new HashMap<>();

    /**
     * Maps the residue indices of the file to zero‑based positions in the reconstructed sequence. The position
     * is only an ordinal over the listed residues.
     */
    private final Map<Integer, Integer> nucleotidePositionMap = new HashMap<>();

    /** StringBuilder for the sequence being built. */
    private final StringBuilder sequenceBuilder = new StringBuilder();

    /** Number of uncommon residues skipped so far. */
    private int uncommonResidues = 0;

    /** Flag indicating whether the first nucleotide of the current pair has been set. */
    private boolean nt1Viewed = false;

    /** Set when a residue of the current interaction line is missing from the sequence mapping: the pair is discarded. */
    private boolean skipCurrentPair = false;

    /**
     * Returns the parsed RNA secondary structure.
     *
     * @return the built {@link ExtendedRNASecondaryStructure}
     */
    public ExtendedRNASecondaryStructure getStructure() {
        return structure;
    }

    /**
     * Called when entering the root {@code barnabaFile} rule.
     * Initialises the structure builder and reads the residue map, so that it is complete before any residue is read.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterBarnabaFile(BarnabaGrammarParser.BarnabaFileContext ctx) {
        this.structureBuilder = new ExtendedRNASecondaryStructure.Builder();
        ctx.commentLine().forEach(line -> readMapLine(line.COMMENT().getSymbol()));
        if (!residueMap.isEmpty()) {
            structureBuilder.setReportsInsertionCodes(true);
        }
    }

    private void readMapLine(Token comment) {
        String[] fields = comment.getText().substring(1).strip().split("\\s+");
        if (!fields[0].equals("residue-map")) {
            return;
        }
        if (fields.length < 3 || fields.length > 4 || (fields.length == 4 && fields[3].length() != 1)) {
            throw malformedMapLine(comment);
        }
        int index;
        int number;
        try {
            index = Integer.parseInt(fields[1]);
            number = Integer.parseInt(fields[2]);
        } catch (NumberFormatException e) {
            throw malformedMapLine(comment);
        }
        if (residueMap.put(index, new MappedResidue(number, fields.length == 4 ? fields[3] : null)) != null) {
            throw rejection(comment, "index " + index + " appears twice in the residue map");
        }
    }

    private static ParseCancellationException malformedMapLine(Token comment) {
        return rejection(
            comment,
            "malformed residue-map line, expected '# residue-map <index> <number> [<code>]': " + comment.getText().strip()
        );
    }

    /** An integer of the file: a number that is not one, or is out of the range of {@code int}, rejects the file. */
    private static int integer(String text, Token token, String what) {
        try {
            return Integer.parseInt(text);
        } catch (NumberFormatException e) {
            throw rejection(token, what + " '" + text + "' is not an integer in the range of int");
        }
    }

    private static ParseCancellationException rejection(Token token, String description) {
        int column = token.getCharPositionInLine();
        String message = "line " + token.getLine() + ":" + column + " " + description;
        return new ParseCancellationException(new ParseException(message, column));
    }

    /** With a residue map every index of the file must have an entry. */
    private void requireMapEntry(int index, Token token) {
        if (!residueMap.isEmpty() && !residueMap.containsKey(index)) {
            throw rejection(token, "index " + index + " has no residue-map entry");
        }
    }

    /**
     * Called when exiting the root {@code barnabaFile} rule.
     * Builds the final structure.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitBarnabaFile(BarnabaGrammarParser.BarnabaFileContext ctx) {
        if (uncommonResidues > 0) {
            logger.info("Total uncommon residues skipped: {}", uncommonResidues);
        }
        this.structure = structureBuilder.build();
    }

    /**
     * Called when entering a {@code commentLine} rule.
     * Processes three types of comments:
     * <ul>
     *   <li>"Skipping" – increments the counter of uncommon residues</li>
     *   <li>"sequence" – rebuilds the RNA sequence from the listed residues (no placeholder is inserted for skipped residues)</li>
     *   <li>"PDB" – stores the PDB file name as header information</li>
     * </ul>
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterCommentLine(BarnabaGrammarParser.CommentLineContext ctx) {
        String comment = ctx.COMMENT().getText().replace("#", "").trim();
        String[] parts = comment.split(" ");
        if (parts.length == 0) return;

        switch (parts[0]) {
            case "Skipping":
                uncommonResidues++;
                logger.warn("{} (no placeholder inserted)", comment);
                break;
            case "sequence":
                if (parts.length > 1) {
                    String seqRaw = parts[1];
                    // the '-' between two elements is never preceded by '_', unlike the sign of a negative number
                    Arrays.stream(seqRaw.split("(?<!_)-")).forEach(element -> processSequenceElement(element, ctx.COMMENT().getSymbol()));
                    structureBuilder.setSequence(sequenceBuilder.toString());
                }
                break;
            case "PDB":
                if (parts.length > 1) {
                    structureBuilder.addHeaderInfo("File name", parts[1]);
                }
                break;
        }
    }

    private void processSequenceElement(String element, Token comment) {
        String[] fields = element.split("_");
        if (fields.length != 3 || fields[0].isEmpty()) {
            logger.warn("Malformed sequence element: {}", element);
            return;
        }
        int index = integer(fields[1], comment, "residue index");
        requireMapEntry(index, comment);
        if (fields[0].length() > 1) {
            logger.warn("Uncommon residue '{}' – transforming to 'N'", fields[0]);
        }
        // one letter per residue: the length is the number of residues already read
        nucleotidePositionMap.put(index, sequenceBuilder.length());
        sequenceBuilder.append(oneLetter(fields[0]));
    }

    /** The letter that stands for a residue in the sequence and in a pair. */
    private static String oneLetter(String name) {
        return name.length() > 1 ? "N" : name;
    }

    /** Takes apart {@code name_index_chain}: the name is all that precedes the last but one {@code _}. */
    private static ResidueText residueText(String text, Token token) {
        int chain = text.lastIndexOf('_');
        int index = text.lastIndexOf('_', chain - 1);
        return new ResidueText(text.substring(0, index), integer(text.substring(index + 1, chain), token, "residue index"));
    }

    /**
     * Called when entering an {@code interactionLine} rule.
     * Creates a new {@link Pair.Builder} and sets its bond type from the annotation.
     * Also resets the flag that marks the line's pair as to be discarded.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterInteractionLine(BarnabaGrammarParser.InteractionLineContext ctx) {
        this.pairBuilder = new Pair.Builder();
        AnnotationMapper.EdgeConversion conversion = AnnotationMapper.convert(ctx.ANNOTATION().getText());
        this.pairBuilder.setType(conversion.type()).setFirstEdge(conversion.firstEdge()).setSecondEdge(conversion.secondEdge());
        this.nt1Viewed = false;
        this.skipCurrentPair = false;
    }

    /**
     * Called when exiting an {@code interactionLine} rule.
     * Adds the completed pair to the structure builder, unless a residue of the line was not
     * found in the sequence mapping (the pair is then discarded) or the pair is an adjacent
     * stacking interaction (see {@code shouldSkipPair}).
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitInteractionLine(BarnabaGrammarParser.InteractionLineContext ctx) {
        if (skipCurrentPair) {
            return;
        }
        Pair pair = pairBuilder.build();
        if (!shouldSkipPair(pair)) {
            structureBuilder.addPair(pair);
        }
    }

    /**
     * Called when entering a {@code residueSpec} rule (a single nucleotide specification).
     * Sets either the first or second nucleotide of the current pair based on the {@code nt1Viewed} flag.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterResidueSpec(BarnabaGrammarParser.ResidueSpecContext ctx) {
        ResidueText text = residueText(ctx.RESIDUE().getText(), ctx.RESIDUE().getSymbol());
        // The integer after the last '_' (the "_0" suffix in e.g. "A_1_0") is intentionally not read. It is the
        // Barnaba chain index (confirmed by the speaker in the meeting of 07/09/2026) and is not required by the
        // current workflow; it is always "_0" in the current samples. ResidueId.authAsymId is therefore left unset
        // for Barnaba.
        requireMapEntry(text.index(), ctx.RESIDUE().getSymbol());
        Integer position = nucleotidePositionMap.get(text.index());
        if (position == null) {
            logger.warn("Residue {} not found in sequence mapping. Skipping pair.", text.index());
            skipCurrentPair = true;
            return;
        }
        // the position set below is only the ordinal in the sequence; the residue is identified by the author
        // number, which is the index of the file unless a residue map gives another one
        MappedResidue mapped = residueMap.get(text.index());
        ResidueId residue = new ResidueId.Builder()
            .setAuthSeqId(mapped == null ? text.index() : mapped.number())
            .setInsertionCode(mapped == null ? null : mapped.insertionCode())
            .setResidueName(text.name())
            .build();
        if (!nt1Viewed) {
            this.pairBuilder.setNucleotide1(oneLetter(text.name()));
            this.pairBuilder.setPos1(position);
            this.pairBuilder.setResidue1(residue);
            nt1Viewed = true;
        } else {
            this.pairBuilder.setNucleotide2(oneLetter(text.name()));
            this.pairBuilder.setPos2(position);
            this.pairBuilder.setResidue2(residue);
            nt1Viewed = false;
        }
    }

    private boolean shouldSkipPair(Pair pair) {
        // Skip only adjacent stacking interactions
        return Math.abs(pair.getPos1() - pair.getPos2()) == 1 && pair.getType() == BondType.STACKING;
    }

    // ----------------------------------------------------------------------
    // Helper class for annotation conversion
    // ----------------------------------------------------------------------
    private static final class AnnotationMapper {

        private static final Map<String, BondType> ANNOTATION_MAP = new HashMap<>();

        static {
            // Stacking annotations
            ANNOTATION_MAP.put(">>", BondType.STACKING);
            ANNOTATION_MAP.put("<<", BondType.STACKING);
            ANNOTATION_MAP.put("<>", BondType.STACKING);
            ANNOTATION_MAP.put("><", BondType.STACKING);
            // Canonical and wobble pairs
            ANNOTATION_MAP.put("WCc", BondType.fromString("cWW"));
            ANNOTATION_MAP.put("GUc", BondType.fromString("cWW"));
        }

        /**
         * The result of converting a Barnaba annotation: the resolved {@link BondType}, plus
         * the raw, position‑faithful edge letters — which residue (first vs second, per
         * {@code interactionLine}'s residue order) had which edge.
         *
         * @param type       the resolved {@link BondType}, exactly as before this task
         * @param firstEdge  the raw edge for the first residue ("W"/"H"/"S"), or {@code null}
         * @param secondEdge the raw edge for the second residue ("W"/"H"/"S"), or {@code null}
         */
        record EdgeConversion(BondType type, String firstEdge, String secondEdge) {}

        static EdgeConversion convert(String annotation) {
            // Check predefined mappings
            BondType bt = ANNOTATION_MAP.get(annotation);
            if (bt != null) {
                // "WCc"/"GUc" are canonical Watson-Crick/wobble shorthands, not raw edge
                // letters - both edges are Watson-Crick by definition (same interpretation
                // already applied below when resolving these to cWW). Stacking has no edges.
                return bt == BondType.STACKING ? new EdgeConversion(bt, null, null) : new EdgeConversion(bt, "W", "W");
            }
            // Handle dynamic patterns like "WHc", "HSt", etc.
            if (annotation.matches("[WHS][WHS][ct]")) {
                String edges = annotation.substring(0, 2);
                String orientation = annotation.substring(2);
                // "WHc" -> "cWH"
                String transformed = orientation + edges;
                BondType dynamicType = BondType.fromString(transformed);
                if (dynamicType != BondType.UNKNOWN) {
                    return new EdgeConversion(
                        dynamicType,
                        BondType.edgeLetterOrNull(edges.charAt(0)),
                        BondType.edgeLetterOrNull(edges.charAt(1))
                    );
                }
            }
            // Unknown annotation
            logger.warn("Unknown annotation: '{}' – mapped to UNKNOWN", annotation);
            return new EdgeConversion(BondType.UNKNOWN, null, null);
        }
    }
}
