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

package it.unicam.cs.bdslab.rna2dunifier.listeners.bpnet;

import it.unicam.cs.bdslab.bpnet.BpnetGrammarBaseListener;
import it.unicam.cs.bdslab.bpnet.BpnetGrammarParser;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import java.text.ParseException;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.Map;
import org.antlr.v4.runtime.Token;
import org.antlr.v4.runtime.misc.ParseCancellationException;
import org.antlr.v4.runtime.tree.TerminalNode;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Custom ANTLR listener for parsing bpnet output files.
 *
 * <p>This listener processes bpnet grammar parse events to build an
 * {@link ExtendedRNASecondaryStructure} object. It handles:
 * <ul>
 *   <li>Header lines containing a position and nucleotide (building the sequence)</li>
 *   <li>Header and pair lines' chain identifier (second {@code TEXT} token) into a
 *       {@link ResidueId} per residue, (the insertion code column, always {@code "?"} in the file, is left {@code null})</li>
 *   <li>Pair lines containing two positions and a bond specification</li>
 *   <li>Conversion of bpnet bond notations into internal {@link BondType} format</li>
 * </ul>
 * The listener reconstructs the RNA sequence in order and builds a set of
 * base‑pair interactions.
 *
 * @author Francesco Palozzi
 * @author Leonardo Castignani
 * @see ExtendedRNASecondaryStructure
 * @see BondType
 */
public class BpnetParserCustomListener extends BpnetGrammarBaseListener {

    private static final Logger logger = LoggerFactory.getLogger(BpnetParserCustomListener.class);

    private static final Map<Character, Character> EDGE_MAP = new HashMap<>();

    static {
        // Direct mapping case‑insensitive for W, H, S
        EDGE_MAP.put('W', 'W');
        EDGE_MAP.put('w', 'W');
        EDGE_MAP.put('H', 'H');
        EDGE_MAP.put('h', 'H');
        EDGE_MAP.put('S', 'S');
        EDGE_MAP.put('s', 'S');
        // Special cases
        EDGE_MAP.put('+', 'W');
        EDGE_MAP.put('z', 'S');
        EDGE_MAP.put('g', 'H');
    }

    /** Builder for the final RNA secondary structure. */
    private ExtendedRNASecondaryStructure.Builder structureBuilder;

    /**
     * Pairs collected during parsing, by key (see {@link #pairKey(Pair)}): the first occurrence of a pair is kept.
     * It is a {@link LinkedHashMap} so that the order of reading of the file is preserved: the iteration order of
     * a {@code HashSet} or {@code HashMap} would depend on {@link Pair#hashCode()}, which includes the
     * {@link BondType} (an enum, whose hash code is the identity hash of the object and changes at every execution
     * of the JVM), and the order of the pairs in the output would not be reproducible.
     *
     * <p>The key is not {@link Pair#equals(Object)}: bpnet lists every bond twice, once from each residue (with the
     * edges swapped, as {@code W:HC} and {@code H:WC}), and the two nucleotide labels of a {@code Pair} are not the
     * same in the two directions when a residue has a name of more than one character (the label of the residue of
     * the line is {@code N}, the label of the partner is its name as it is: {@code A23}). The two directions of a
     * pair with a modified residue would then not be equal and the pair would be in the model twice.
     */
    private final Map<String, Pair> pairs = new LinkedHashMap<>();

    /** Accumulator for the nucleotide sequence. */
    private final StringBuilder sequence = new StringBuilder();

    /** Current position (1‑based index) from the most recent header line. */
    private int currentPosition;

    /** Current nucleotide character from the most recent header line. */
    private String currentNucleotide;

    /** Identity of the residue described by the most recent header line. */
    private ResidueId currentResidue;

    /**
     * Returns the parsed RNA secondary structure.
     *
     * @return the built {@link ExtendedRNASecondaryStructure}
     */
    public ExtendedRNASecondaryStructure getStructure() {
        return structureBuilder.build();
    }

    /**
     * Called when entering the root {@code bpnetFile} rule.
     * Initialises the structure builder.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterBpnetFile(BpnetGrammarParser.BpnetFileContext ctx) {
        structureBuilder = new ExtendedRNASecondaryStructure.Builder();
        if (logger.isDebugEnabled()) logger.debug("Started parsing bpnet file");
    }

    /**
     * Called when exiting the root {@code bpnetFile} rule.
     * Sets the reconstructed sequence and adds the collected pairs to the structure builder, in the order of reading.
     * A pair with a position outside the sequence (a serial number below 1 or above the number of residues) is skipped
     * with a warning.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitBpnetFile(BpnetGrammarParser.BpnetFileContext ctx) {
        structureBuilder.setSequence(sequence.toString());
        int length = sequence.length();
        int added = 0;
        for (Pair pair : pairs.values()) {
            if (pair.getPos1() < 0 || pair.getPos2() < 0 || pair.getPos1() >= length || pair.getPos2() >= length) {
                logger.warn(
                    "Skipping pair {}-{}: a serial number is outside the sequence of {} residues (the serial numbers go from 1 to {})",
                    pair.getPos1() + 1,
                    pair.getPos2() + 1,
                    length,
                    length
                );
                continue;
            }
            structureBuilder.addPair(pair);
            added++;
        }
        logger.info("Finished bpnet file: sequence length = {}, total pairs = {}", length, added);
    }

    /**
     * Called when entering a {@code pairs} rule (a header line).
     * Extracts the current position and nucleotide, then appends the nucleotide
     * to the sequence builder.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterPairs(BpnetGrammarParser.PairsContext ctx) {
        // bpnet lines start with TWO integers: the progressive serial number of the residue in the
        // file (INT(0), the dense index that drives the 0-based positions) and the residue number
        // as in the PDB, i.e. the author sequence number (INT(1), used as authSeqId).
        currentPosition = integer(ctx.INT().getFirst());
        int currentAuthSeqId = integer(ctx.INT(1));
        String currentNucleotideRaw = ctx.TEXT().getFirst().getText();
        currentNucleotide = currentNucleotideRaw.length() > 1 ? "N" : currentNucleotideRaw;

        // Chain identifier is the second TEXT token (after the '?' separator);
        // the insertion code column is always the literal "?" in the file, meaning "no insertion
        // code" (never a real one): it is not stored, so insertionCode stays null.
        // residueName keeps the raw token (currentNucleotideRaw), unlike
        // currentNucleotide above which stays "N"-truncated.
        String currentChain = ctx.TEXT().size() > 1 ? ctx.TEXT(1).getText() : null;
        currentResidue = new ResidueId.Builder()
            .setAuthAsymId(currentChain)
            .setAuthSeqId(currentAuthSeqId)
            .setResidueName(currentNucleotideRaw)
            .build();

        sequence.append(currentNucleotide);
        if (logger.isTraceEnabled()) logger.trace("Added residue {}: {}", currentPosition, currentNucleotide);
    }

    /**
     * Called when entering a {@code pair} rule (a bond line).
     * Creates a new {@link Pair} from the current header context and the bond line,
     * then adds it to the internal map, if the same pair (same two residues and same bond type) has not been
     * added before.
     * <p>
     * Positions are converted from 1‑based (input) to 0‑based (internal model).
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterPair(BpnetGrammarParser.PairContext ctx) {
        String bond = ctx.BOND().getText();
        BondType type = getType(bond);
        // Same two-integer layout as the header: serial number (INT(0), drives pos2) and
        // PDB residue number (INT(1), the partner's authSeqId).
        int partnerPosition = integer(ctx.INT().getFirst());
        int partnerAuthSeqId = integer(ctx.INT(1));
        if (type == null) {
            logger.warn("Bond type is null for pair {}‑{} (bond={})", currentPosition, partnerPosition, bond);
        }

        // Same per-character edge resolution getType() already applies
        // internally (bond.charAt(0)/charAt(2) through convertEdge()), kept raw and
        // per-residue here instead of being combined into the canonicalised BondType string.
        // "?" (bpnet's own "unrecognised edge" placeholder) becomes null, not an invented edge.
        String firstEdgeRaw = convertEdge(bond.charAt(0));
        String secondEdgeRaw = convertEdge(bond.charAt(2));
        String firstEdge = "?".equals(firstEdgeRaw) ? null : firstEdgeRaw;
        String secondEdge = "?".equals(secondEdgeRaw) ? null : secondEdgeRaw;

        String partnerChain = ctx.TEXT().size() > 1 ? ctx.TEXT(1).getText() : null;
        // Same raw TEXT token already used, unmodified, as nucleotide2 below.
        // The "?" insertion code column is not stored (insertionCode stays null).
        ResidueId partnerResidue = new ResidueId.Builder()
            .setAuthAsymId(partnerChain)
            .setAuthSeqId(partnerAuthSeqId)
            .setResidueName(ctx.TEXT().getFirst().getText())
            .build();

        Pair pair = new Pair.Builder()
            .setPos1(currentPosition - 1)
            .setPos2(partnerPosition - 1)
            .setNucleotide1(currentNucleotide)
            .setNucleotide2(ctx.TEXT().getFirst().getText())
            .setType(type)
            .setFirstEdge(firstEdge)
            .setSecondEdge(secondEdge)
            .setResidue1(currentResidue)
            .setResidue2(partnerResidue)
            .build();
        pairs.putIfAbsent(pairKey(pair), pair);
    }

    /**
     * The value of an integer token of the file. A number out of the range of {@code int} rejects the file: the walk
     * ends with a {@link ParseCancellationException} whose cause is a {@link ParseException}, with the message
     * {@code line L:C <description>}.
     */
    private static int integer(TerminalNode node) {
        try {
            return Integer.parseInt(node.getText());
        } catch (NumberFormatException e) {
            Token token = node.getSymbol();
            int column = token.getCharPositionInLine();
            throw new ParseCancellationException(
                new ParseException(
                    "line " + token.getLine() + ":" + column + " the number '" + token.getText() + "' is out of the range of int",
                    column
                )
            );
        }
    }

    /**
     * Key that tells whether two bonds of the file are the same pair: the smaller position, the larger position and
     * the {@link BondType}, whatever the order of the two residues and whatever the nucleotide labels. A bond
     * without a type ({@code null}) has the key {@code "null"} for the type, so that it is still told apart from the
     * bonds with a type and from the other bonds without a type on other residues.
     *
     * @param pair the pair
     * @return the key of the pair
     */
    private static String pairKey(Pair pair) {
        int low = Math.min(pair.getPos1(), pair.getPos2());
        int high = Math.max(pair.getPos1(), pair.getPos2());
        return low + "," + high + "," + (pair.getType() == null ? "null" : pair.getType().name());
    }

    /**
     * Converts a bpnet bond string into an internal {@link BondType}.
     * <p>
     * The bond format is {@code edge1:edge2C} or {@code edge1:edge2T} (cis/trans).
     * Edges are converted using {@link #convertEdge(String)}.
     *
     * @param bond the raw bond string (e.g., "W:WC" or "H:SC")
     * @return the corresponding {@code BondType}
     */
    private BondType getType(String bond) {
        // bond should have at least 4 characters: e.g. "W:WC"
        char edge1Char = bond.charAt(0);
        char edge2Char = bond.charAt(2);
        char orientChar = bond.charAt(3);

        String edge1 = convertEdge(edge1Char);
        String edge2 = convertEdge(edge2Char);
        String orientation = String.valueOf(orientChar).toLowerCase();

        BondType result = BondType.fromString(orientation + edge1 + edge2);
        if (result == null) {
            logger.warn(
                "BondType.fromString returned null for bond={}, orientation={}, edge1={}, edge2={}",
                bond,
                orientation,
                edge1,
                edge2
            );
        }
        return result;
    }

    /**
     * Converts a single‑character edge code from bpnet format to internal format.
     * <p>
     * Ottimizzazione punto 7: uso di mappa statica precalcolata.
     *
     * @param edge a single character edge code (e.g., 'W', 'z', '+')
     * @return the converted edge letter for internal bond representation, or "?" if unknown
     */
    private static String convertEdge(char edge) {
        Character mapped = EDGE_MAP.get(edge);
        if (mapped != null) return String.valueOf(mapped);

        logger.warn("Unrecognised edge code '{}' – using '?'", edge);
        return "?";
    }
}
