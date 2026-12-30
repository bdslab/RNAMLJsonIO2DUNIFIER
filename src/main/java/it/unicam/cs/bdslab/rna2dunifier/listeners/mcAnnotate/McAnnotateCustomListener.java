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

package it.unicam.cs.bdslab.rna2dunifier.listeners.mcAnnotate;

import it.unicam.cs.bdslab.mcannotate.McAnnotateGrammarBaseListener;
import it.unicam.cs.bdslab.mcannotate.McAnnotateGrammarParser;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import java.text.ParseException;
import java.util.HashMap;
import java.util.Map;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import org.antlr.v4.runtime.Token;
import org.antlr.v4.runtime.misc.ParseCancellationException;
import org.antlr.v4.runtime.tree.TerminalNode;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Custom ANTLR listener for parsing mc‑annotate output files.
 *
 * <p>This listener processes mc‑annotate grammar parse events to build an
 * {@link ExtendedRNASecondaryStructure} object. It handles:
 * <ul>
 *   <li>Residue section – reconstructs the RNA sequence and builds a position map</li>
 *   <li>Adjacent and non‑adjacent stacking lines – creates stacking interactions</li>
 *   <li>Base‑pair lines – creates base‑pair interactions with proper bond types</li>
 *   <li>Base‑pair lines – reads the pair's strand orientation ({@code "antiparallel"}/
 *       {@code "parallel"}) from the same {@code ORIENTATION} token already used for
 *       cis/trans</li>
 *   <li>Base‑pair lines – reads the pair's Saenger classification from the optional
 *       trailing {@code SAENGER} token</li>
 *   <li>Adjacent and non‑adjacent stacking lines – reads the stacking topology from the
 *       {@code DIRECTION} token ({@code "upward"}/{@code "downward"}/{@code "outward"}/
 *       {@code "inward"})</li>
 * </ul>
 * The listener reconstructs the sequence from the residue lines and identifies every residue by chain,
 * number (zero and negative numbers included) and insertion code, written after a dot ({@code A190.A}).
 * The position of a residue is its ordinal among the residue lines; a residue that is listed twice rejects the input
 * with a {@link ParseException}. mc-annotate writes the code of every
 * residue that has one, so the structure declares
 * {@link ExtendedRNASecondaryStructure#reportsInsertionCodes()}.
 *
 * @author Francesco Palozzi
 * @author Leonardo Castignani
 * @see ExtendedRNASecondaryStructure
 * @see BondType
 */
public class McAnnotateCustomListener extends McAnnotateGrammarBaseListener {

    private static final Logger logger = LoggerFactory.getLogger(McAnnotateCustomListener.class);

    /** Builder for the final RNA secondary structure. */
    private ExtendedRNASecondaryStructure.Builder structureBuilder;

    /** The final built structure. */
    private ExtendedRNASecondaryStructure structure;

    /** StringBuilder for efficient sequence accumulation. */
    private final StringBuilder sequenceBuilder = new StringBuilder();

    /** A residue, written in the file as e.g. {@code A190}, {@code A190.A}, {@code '3'1} or {@code A-3}. */
    private record ResidueKey(String chain, int number, String insertionCode) {}

    private static final String RESIDUE = "(?:'[^']+'|[A-Za-z])-?\\d+(?:\\.[A-Za-z0-9])?";

    /** Two residues joined by {@code -}, which can also be the sign of a number (e.g. {@code A-3-A5}). */
    private static final Pattern PAIR_IDENTIFIER = Pattern.compile("(" + RESIDUE + ")-(" + RESIDUE + ")");

    /** Maps the residues of the residue section to zero‑based positions. */
    private final Map<ResidueKey, Integer> positionMap = new HashMap<>();

    /**
     * Maps zero‑based indices to the raw (non‑normalised) nucleotide token read from the
     * residue section (e.g. "ADE"), before {@link #normalizeNucleotide(String)} collapses it
     * to a single letter or "N".
     */
    private final Map<Integer, String> rawResidueNameByIndex = new HashMap<>();

    /**
     * Returns the parsed RNA secondary structure.
     *
     * @return the built {@link ExtendedRNASecondaryStructure}
     */
    public ExtendedRNASecondaryStructure getStructure() {
        return structure;
    }

    /**
     * Called when entering the root {@code mcAnnotateFile} rule.
     * Initialises the structure builder.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterMcAnnotateFile(McAnnotateGrammarParser.McAnnotateFileContext ctx) {
        // a residue without a code has none
        this.structureBuilder = new ExtendedRNASecondaryStructure.Builder().setReportsInsertionCodes(true);
        if (logger.isDebugEnabled()) logger.debug("Started parsing mc-annotate file");
    }

    /**
     * Called when exiting the root {@code mcAnnotateFile} rule.
     * Builds the final structure.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitMcAnnotateFile(McAnnotateGrammarParser.McAnnotateFileContext ctx) {
        this.structure = structureBuilder.build();
        logger.info("Sequence length: {}, total pairs: {}", sequenceBuilder.length(), structure.getPairs().size());
    }

    // ----------------------------------------------------------------------
    // Residue section – build sequence and position map
    // ----------------------------------------------------------------------

    /**
     * Called when entering the {@code residueSection} rule.
     * Initialises the sequence accumulator and tracking variables.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterResidueSection(McAnnotateGrammarParser.ResidueSectionContext ctx) {
        sequenceBuilder.setLength(0);
        positionMap.clear();
        rawResidueNameByIndex.clear();
        if (logger.isDebugEnabled()) logger.debug("Entering residue section");
    }

    /**
     * Called when exiting the {@code residueSection} rule.
     * Sets the reconstructed sequence in the structure builder.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitResidueSection(McAnnotateGrammarParser.ResidueSectionContext ctx) {
        structureBuilder.setSequence(sequenceBuilder.toString());
        logger.info("Reconstructed sequence of length {}", sequenceBuilder.length());
    }

    /**
     * Called when entering a {@code residueLine} rule.
     * Extracts the nucleotide and the residue, appends the nucleotide to the sequence,
     * and updates the position map.
     * <p>
     * The first {@code IDENTIFIER} contains the residue identifier (e.g., "A1" or "A190.A"),
     * the second {@code IDENTIFIER} contains the nucleotide type.
     * <p>
     * A residue is the chain, the number and the insertion code together: the same number with another insertion code,
     * or in another chain, is another residue. A residue that is already in the position map makes the input be
     * rejected, before the sequence or the map change: the walk ends with a {@link ParseCancellationException} whose cause
     * is a {@link ParseException}, with the message {@code line L:C the residue 'A1' appears twice in the residue list},
     * where {@code L:C} is the position of the identifier of the second occurrence.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterResidueLine(McAnnotateGrammarParser.ResidueLineContext ctx) {
        if (ctx.IDENTIFIER().size() < 2) return;
        String residueId = ctx.IDENTIFIER(0).getText(); // e.g., "A1"
        String nucleotideToken = ctx.IDENTIFIER(1).getText(); // e.g., "A" or "ADE"
        String nucleotide = normalizeNucleotide(nucleotideToken);

        ResidueKey residue = parseResidue(residueId, ctx.IDENTIFIER(0).getSymbol());
        if (positionMap.containsKey(residue)) {
            Token token = ctx.IDENTIFIER(0).getSymbol();
            int column = token.getCharPositionInLine();
            throw new ParseCancellationException(
                new ParseException(
                    "line " + token.getLine() + ":" + column + " the residue '" + residueId + "' appears twice in the residue list",
                    column
                )
            );
        }
        sequenceBuilder.append(nucleotide);

        int index = sequenceBuilder.length() - 1;
        positionMap.put(residue, index);
        rawResidueNameByIndex.put(index, nucleotideToken); // Raw, pre-normalisation
        if (logger.isTraceEnabled()) logger.trace("Mapped {} -> index {}", residueId, index);
    }

    private String normalizeNucleotide(String token) {
        if (token == null || token.isEmpty()) {
            return "N";
        }
        if (token.length() == 1) {
            return token;
        }
        if (logger.isDebugEnabled()) logger.debug("Unknown nucleotide token '{}' -> 'N'", token);
        return "N";
    }

    /**
     * Takes apart a residue identifier: the insertion code after the dot, if any, then the number (the final
     * digits, with their sign) and the chain before it.
     *
     * @param residueId the residue identifier (e.g. "A1", "A190.A", "'3'1" or "A-3")
     * @return the residue
     * @throws ParseCancellationException (with a {@link ParseException} as cause) if the identifier has no number or its number
     *         is out of the range of {@code int}
     */
    private ResidueKey parseResidue(String residueId, Token token) {
        String id = residueId;
        String insertionCode = null;
        int dot = id.length() - 2;
        if (dot > 0 && id.charAt(dot) == '.') {
            insertionCode = id.substring(dot + 1);
            id = id.substring(0, dot);
        }
        int number = id.length();
        while (number > 0 && Character.isDigit(id.charAt(number - 1))) number--;
        if (number > 0 && id.charAt(number - 1) == '-') number--;
        String digits = id.substring(number);
        int value;
        try {
            value = Integer.parseInt(digits);
        } catch (NumberFormatException e) {
            int column = token.getCharPositionInLine();
            String reason = digits.chars().anyMatch(Character::isDigit) ? "its number is out of the range of int" : "it has no number";
            throw new ParseCancellationException(
                new ParseException("line " + token.getLine() + ":" + column + " the residue identifier '" + residueId + "' is not valid: " + reason, column)
            );
        }
        return new ResidueKey(parseChain(id.substring(0, number), residueId), value, insertionCode);
    }

    /**
     * Extracts the chain identifier from what precedes the number of a residue: either a quoted chain
     * (e.g. {@code '3'} → chain {@code "3"}) or the chain itself (e.g. {@code C}).
     *
     * @param prefix    the part of the identifier before the number
     * @param residueId the whole identifier, for the messages
     * @return the chain identifier, or {@code null} if it could not be parsed
     */
    private String parseChain(String prefix, String residueId) {
        if (prefix.isEmpty()) {
            logger.warn("No chain prefix found in residue id '{}'", residueId);
            return null;
        }
        if (prefix.charAt(0) == '\'') {
            int closingQuote = prefix.indexOf('\'', 1);
            if (closingQuote < 0) {
                logger.warn("Malformed quoted chain in residue id '{}'", residueId);
                return null;
            }
            return prefix.substring(1, closingQuote);
        }
        return prefix;
    }

    // ----------------------------------------------------------------------
    // Stacking and base-pair lines – build pairs
    // ----------------------------------------------------------------------

    /**
     * Called when entering an {@code adjacentLine} rule (the "Adjacent stackings" section,
     * i.e. stacking between consecutive bases). Creates a stacking pair (bond type
     * "stacking") and adds it to the structure builder, exactly like
     * {@link #enterNonAdjacentLine(McAnnotateGrammarParser.NonAdjacentLineContext)} does for
     * the "Non-Adjacent stackings" section.
     *
     * <p>Also reads the stacking topology from the line's {@code DIRECTION}
     * token (e.g. {@code "upward"}) — mandatory in the grammar, so always present for a
     * well‑formed line, but the value itself is read verbatim rather than assumed.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterAdjacentLine(McAnnotateGrammarParser.AdjacentLineContext ctx) {
        String pairId = ctx.PAIR_ID().getText();
        String stackingTopology = ctx.DIRECTION() != null ? ctx.DIRECTION().getText() : null;
        Pair p = buildPair(ctx.PAIR_ID().getSymbol(), pairId, BondType.STACKING, stackingTopology);
        structureBuilder.addPair(p);
    }

    /**
     * Called when entering a {@code nonAdjacentLine} rule.
     * Creates a stacking pair (bond type "stacking") and adds it to the structure builder.
     *
     * <p>Also reads the stacking topology from the line's {@code DIRECTION}
     * token, same semantics as {@link #enterAdjacentLine(McAnnotateGrammarParser.AdjacentLineContext)}.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterNonAdjacentLine(McAnnotateGrammarParser.NonAdjacentLineContext ctx) {
        String pairId = ctx.PAIR_ID().getText();
        String stackingTopology = ctx.DIRECTION() != null ? ctx.DIRECTION().getText() : null;
        Pair p = buildPair(ctx.PAIR_ID().getSymbol(), pairId, BondType.STACKING, stackingTopology);
        structureBuilder.addPair(p);
    }

    /**
     * Called when entering a {@code basePairLine} rule.
     * Creates a base‑pair interaction with the appropriate bond type and adds it to the structure builder.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterBasePairLine(McAnnotateGrammarParser.BasePairLineContext ctx) {
        String bondText = (ctx.BOND() != null && !ctx.BOND().isEmpty()) ? ctx.BOND().getFirst().getText() : null;
        TerminalNode orientation = null;
        // The grammar's ORIENTATION token also carries the pair's strand
        // orientation ("antiparallel"/"parallel"), is captured here
        // alongside cis/trans, from the same token list (a basePairLine can have both).
        String strandOrientation = null;
        if (ctx.ORIENTATION() != null) {
            for (TerminalNode o : ctx.ORIENTATION()) {
                String t = o.getText();
                if (t.equals("cis") || t.equals("trans")) {
                    orientation = o;
                } else if (t.equals("antiparallel") || t.equals("parallel")) {
                    strandOrientation = t;
                }
            }
        }
        // Saenger classification, e.g. "XIX" - not every base-pair line has one
        // (absent for non-standard/atom-contact interactions, and sometimes for classified
        // pairs too), so this stays null rather than guessed when the token is missing.
        String saengerClassification = (ctx.SAENGER() != null && !ctx.SAENGER().isEmpty())
            ? ctx.SAENGER().getFirst().getText()
            : null;

        BondEdges bondEdges = getBondType(orientation, bondText);
        Pair p = buildPair(
            ctx.PAIR_ID().getSymbol(),
            ctx.PAIR_ID().getText(),
            bondEdges.type(),
            bondEdges.cisTransOrientation(),
            bondEdges.firstEdge(),
            bondEdges.secondEdge(),
            strandOrientation,
            saengerClassification,
            null
        );
        structureBuilder.addPair(p);
    }

    /**
     * The result of resolving a base‑pair line's bond: the {@link BondType} family, plus the
     * orientation and the raw, position‑faithful edge letters that {@link BondType#fromString}
     * alone cannot preserve.
     *
     * @param type                the resolved {@link BondType}, a symmetric family that does not keep the order of the edges
     * @param cisTransOrientation {@code "cis"}/{@code "trans"}, or {@code null} if the line does not report it
     * @param firstEdge           the raw edge for the first residue ("W"/"H"/"S"), or {@code null}
     * @param secondEdge          the raw edge for the second residue ("W"/"H"/"S"), or {@code null}
     */
    private record BondEdges(BondType type, String cisTransOrientation, String firstEdge, String secondEdge) {}

    /**
     * Converts an orientation and bond string into an internal {@link BondType}, preserving
     * the raw per‑residue edges alongside it.
     * <p>
     * The bond format is {@code edge1/edge2} (e.g., "W/W"). Orientation is either
     * "cis" (converted to 'c') or "trans" (converted to 't').
     * <p>
     * Without an orientation the bond cannot be classified, but the edges of its first contact are read by the same
     * rule: {@code "O2'/Hh"} gives no edge for the first residue and {@code "H"} for the second.
     *
     * @param orientation the orientation token (may be null)
     * @param bond        the bond string (e.g., "W/W")
     * @return the resolved bond, its orientation and its raw edges; {@link BondEdges#type()} is
     *         {@link BondType#UNKNOWN} if the orientation is missing, or if the bond is malformed or not recognised
     */
    private BondEdges getBondType(TerminalNode orientation, String bond) {
        String cisTrans = null;
        if (orientation == null || orientation.getText().isEmpty()) {
            logger.warn("Missing orientation for bond '{}' -> UNKNOWN", bond);
        } else {
            cisTrans = orientation.getText().equals("cis") ? "cis" : "trans";
        }

        String cleanBond = bond.split("\\s+")[0];
        String[] edges = cleanBond.split("/");

        if (edges.length < 2) {
            logger.warn("Malformed bond string '{}' - UNKNOWN", bond);
            return new BondEdges(BondType.UNKNOWN, cisTrans, null, null);
        }

        // Edges here may be atom names rather than LW edge letters for non-standard
        // interactions (e.g. mc-annotate's "O2'/C8" for an adjacent-residue contact) - in that
        // case BondType.edgeLetterOrNull correctly yields null for the raw edge below, rather
        // than storing the truncated, meaningless first character.
        String edge1 = edges[0].isEmpty() ? "?" : edges[0].substring(0, 1);
        String edge2 = edges[1].isEmpty() ? "?" : edges[1].substring(0, 1);

        BondType type = cisTrans == null ? BondType.UNKNOWN : BondType.fromString(cisTrans.charAt(0) + edge1 + edge2);
        return new BondEdges(type, cisTrans, BondType.edgeLetterOrNull(edge1.charAt(0)), BondType.edgeLetterOrNull(edge2.charAt(0)));
    }

    /**
     * Builds a {@link Pair} object from a pair identifier string and a bond type.
     * <p>
     * The pair identifier format is {@code A1-A2}, where the first part is the
     * first residue and the second part is the second residue (e.g. {@code A187-A190.L}).
     * Each residue is mapped through {@code positionMap} to its zero‑based position.
     * Nucleotides are retrieved from the reconstructed sequence.
     *
     * @param token             the token of the pair identifier, where a rejection of the input is reported
     * @param pos               the pair identifier (e.g., "A1-U2")
     * @param bondType          the type of interaction (always {@link BondType#STACKING} for
     *                          the two call sites that use this overload)
     * @param stackingTopology  the raw stacking topology (e.g. {@code "upward"}),
     *                          or {@code null}
     * @return a new {@code Pair} with resolved positions and nucleotides
     */
    private Pair buildPair(Token token, String pos, BondType bondType, String stackingTopology) {
        return buildPair(token, pos, bondType, null, null, null, null, null, stackingTopology);
    }

    /**
     * Builds a {@link Pair} object from a pair identifier string, a bond type, the cis/trans
     * orientation and the raw per‑residue edges (all {@code null} for stacking lines, which
     * have neither), the pair's strand orientation ({@code null} for
     * stacking lines, and for base‑pair lines where mc‑annotate itself does not report one),
     * its Saenger classification (same null‑when‑absent rule), and its stacking
     * topology ({@code null} for base‑pair lines, which have no stacking‑topology
     * concept).
     *
     * @param token             the token of the pair identifier, where a rejection of the input is reported
     * @param pos                    the pair identifier (e.g., "A1-U2")
     * @param bondType               the type of interaction
     * @param cisTransOrientation    {@code "cis"}/{@code "trans"}, or {@code null}
     * @param firstEdge              the raw edge for the first residue ("W"/"H"/"S"), or {@code null}
     * @param secondEdge             the raw edge for the second residue ("W"/"H"/"S"), or {@code null}
     * @param strandOrientation      {@code "antiparallel"}/{@code "parallel"}, or {@code null}
     * @param saengerClassification  e.g. {@code "XIX"}, or {@code null}
     * @param stackingTopology       e.g. {@code "upward"}, or {@code null}
     * @return a new {@code Pair} with resolved positions and nucleotides
     */
    private Pair buildPair(
        Token token,
        String pos,
        BondType bondType,
        String cisTransOrientation,
        String firstEdge,
        String secondEdge,
        String strandOrientation,
        String saengerClassification,
        String stackingTopology
    ) {
        Matcher identifiers = PAIR_IDENTIFIER.matcher(pos);
        if (!identifiers.matches()) {
            logger.warn("Invalid pair identifier '{}' - cannot build pair", pos);
            return null;
        }

        ResidueKey first = parseResidue(identifiers.group(1), token);
        ResidueKey second = parseResidue(identifiers.group(2), token);

        Integer zero1 = positionMap.get(first);
        Integer zero2 = positionMap.get(second);
        if (zero1 == null || zero2 == null) {
            logger.warn("Residues not found in the residue section: {} or {} - skipping pair", identifiers.group(1), identifiers.group(2));
            return null;
        }

        String seq = sequenceBuilder.toString();

        String nt1 = String.valueOf(seq.charAt(zero1));
        String nt2 = String.valueOf(seq.charAt(zero2));

        if (logger.isTraceEnabled()) logger.trace(
            "Built pair: {}-{} ({}-{}) type {}",
            zero1,
            zero2,
            nt1,
            nt2,
            bondType
        );
        // Raw (non-normalised) nucleotide token, e.g. "ADE" instead of the "N" that
        // nt1/nt2 above collapse to via the sequence reconstructed by normalizeNucleotide().
        return new Pair.Builder()
            .setPos1(zero1)
            .setPos2(zero2)
            .setNucleotide1(nt1)
            .setNucleotide2(nt2)
            .setType(bondType)
            .setCisTransOrientation(cisTransOrientation)
            .setFirstEdge(firstEdge)
            .setSecondEdge(secondEdge)
            .setStrandOrientation(strandOrientation)
            .setSaengerClassification(saengerClassification)
            .setStackingTopology(stackingTopology)
            .setResidue1(residueId(first, zero1))
            .setResidue2(residueId(second, zero2))
            .build();
    }

    private ResidueId residueId(ResidueKey residue, int position) {
        return new ResidueId.Builder()
            .setAuthAsymId(residue.chain())
            .setAuthSeqId(residue.number())
            .setInsertionCode(residue.insertionCode())
            .setResidueName(rawResidueNameByIndex.get(position))
            .build();
    }
}
