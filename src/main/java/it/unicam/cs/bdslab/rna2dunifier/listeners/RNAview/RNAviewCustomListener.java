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

package it.unicam.cs.bdslab.rna2dunifier.listeners.RNAview;

import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import it.unicam.cs.bdslab.rnaview.RNAviewGrammarBaseListener;
import it.unicam.cs.bdslab.rnaview.RNAviewGrammarParser;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Custom ANTLR listener for parsing RNAview output files.
 *
 * <p>This listener processes RNAview grammar parse events to build an
 * {@link ExtendedRNASecondaryStructure} object. It handles:
 * <ul>
 *   <li>Base pair lines – extracts positions (from assigned numbers) and nucleotide types</li>
 *   <li>Base pair lines – extracts the chain identifier and tool‑reported residue number
 *       for each residue into a {@link ResidueId}, including the raw
 *       (non‑normalised) residue code</li>
 *   <li>Annotation – determines bond type from edge pair and orientation,
 *       or marks stacking interactions</li>
 *   <li>Conversion of RNAview edge notations into internal {@link BondType} format,
 *       handling special cases like ".", "?", "-", "+"</li>
 *   <li>Preserving which raw edge belongs to which residue in {@link Pair#getFirstEdge()}/
 *       {@link Pair#getSecondEdge()}, since {@link BondType}'s canonicalisation alone cannot</li>
 *   <li>Reading the pair's Saenger classification from the optional trailing {@code SAENGER}
 *       token</li>
 * </ul>
 *
 * <p>The actual edge‑pair to bond‑type mapping is delegated to a static inner helper class
 * {@link EdgePairConverter} for better separation of concerns and testability.
 *
 * @author Francesco Palozzi
 * @author Leonardo Castignani
 * @see ExtendedRNASecondaryStructure
 * @see BondType
 */
public class RNAviewCustomListener extends RNAviewGrammarBaseListener {

    private static final Logger logger = LoggerFactory.getLogger(RNAviewCustomListener.class);

    /** Builder for the final RNA secondary structure. */
    private ExtendedRNASecondaryStructure.Builder structureBuilder;

    /** The final built structure. */
    private ExtendedRNASecondaryStructure structure;

    /** Builder for the current base pair being processed. */
    private Pair.Builder pairBuilder;

    /**
     * Returns the parsed RNA secondary structure.
     *
     * @return the built {@link ExtendedRNASecondaryStructure}
     */
    public ExtendedRNASecondaryStructure getStructure() {
        return structure;
    }

    /**
     * Called when entering the root {@code rnaviewFile} rule.
     * Initialises the structure builder.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterRnaviewFile(RNAviewGrammarParser.RnaviewFileContext ctx) {
        this.structureBuilder = new ExtendedRNASecondaryStructure.Builder();
        if (logger.isDebugEnabled()) logger.debug("Starting to parse RNAview file");
    }

    /**
     * Called when exiting the root {@code rnaviewFile} rule.
     * Builds the final structure.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitRnaviewFile(RNAviewGrammarParser.RnaviewFileContext ctx) {
        this.structure = structureBuilder.build();
        if (structure.getSequence() == null || structure.getSequence().isEmpty()) {
            logger.warn("No sequence was set in the RNAview structure (RNAview files do not contain sequence)");
        }
    }

    /**
     * Called when entering a {@code basePairLine} rule.
     * Creates a new {@link Pair.Builder} and populates it with:
     * <ul>
     *   <li>Positions extracted from {@code ASSIGNED_NUMBERS} (format "1_2," → [1,2])</li>
     *   <li>Nucleotides from {@code BASE_PAIR} (format "A-U")</li>
     * </ul>
     * Positions are converted from 1‑based (input) to 0‑based (internal model); a pair with a number below 1 is
     * skipped with a warning. The upper limit is not checked here: the file has no sequence.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterBasePairLine(RNAviewGrammarParser.BasePairLineContext ctx) {
        this.pairBuilder = new Pair.Builder();

        if (ctx.ASSIGNED_NUMBERS() == null || ctx.BASE_PAIR() == null) {
            // a row without these tokens is skipped instead of crashing (the tree has no syntax error here: the
            // first one rejects the input before the walk)
            logger.warn("Missing ASSIGNED_NUMBERS or BASE_PAIR in basePairLine: {}", ctx.getText());
            this.pairBuilder = null;
            return;
        }

        // Parse assigned numbers (e.g., "2_54,")
        String positionsString = ctx.ASSIGNED_NUMBERS().getText().replaceAll(",", "");
        String[] posParts = positionsString.split("_");
        if (posParts.length != 2) {
            logger.warn(
                "Unexpected ASSIGNED_NUMBERS format: '{}' - expected two numbers separated by '_'",
                positionsString
            );
            pairBuilder = null;
            return;
        }

        try {
            int pos1 = Integer.parseInt(posParts[0]) - 1;
            int pos2 = Integer.parseInt(posParts[1]) - 1;
            if (pos1 < 0 || pos2 < 0) {
                logger.warn("Skipping pair: residue number out of range in '{}' - the numbers start at 1", positionsString);
                pairBuilder = null;
                return;
            }
            pairBuilder.setPos1(pos1).setPos2(pos2);
        } catch (NumberFormatException e) {
            logger.warn("Failed to parse positions from '{}'", positionsString, e);
            pairBuilder = null;
            return;
        }

        // Parse base pair (e.g., "G-U")
        String basePair = ctx.BASE_PAIR().getText();
        String[] bases = basePair.split("-");
        if (bases.length != 2) {
            logger.warn("Unexpected BASE_PAIR format: '{}' - expected two bases separated by '-'", basePair);
            pairBuilder = null;
            return;
        }
        pairBuilder.setNucleotide1(normalizeResidue(bases[0])).setNucleotide2(normalizeResidue(bases[1]));

        // Chain identifier + tool-reported residue number, from the two CHAIN/NUMBER
        // token pairs bracketing BASE_PAIR ("<chain1>: <num1> base1-base2 <num2> <chain2>:").
        // ctx.CHAIN(0)/ctx.NUMBER(0) precede BASE_PAIR and describe bases[0]; ctx.CHAIN(1)/
        // ctx.NUMBER(1) follow it and describe bases[1] — the grammar rule is a strict sequential
        // list, so this is the only consistent token-to-residue assignment.
        if (ctx.CHAIN() != null && ctx.CHAIN().size() == 2 && ctx.NUMBER() != null && ctx.NUMBER().size() == 2) {
            // residueName carries the raw base code (bases[0]/bases[1]), not the
            // "N"-normalised value used for nucleotide1/nucleotide2 above — normalizeResidue()'s
            // forced-N behaviour is preserved unchanged for BpseqExporter's compact sequence.
            pairBuilder
                .setResidue1(
                    new ResidueId.Builder()
                        .setAuthAsymId(stripChainColon(ctx.CHAIN(0).getText()))
                        .setAuthSeqId(parseNumberSafely(ctx.NUMBER(0).getText()))
                        .setResidueName(bases[0])
                        .build()
                )
                .setResidue2(
                    new ResidueId.Builder()
                        .setAuthAsymId(stripChainColon(ctx.CHAIN(1).getText()))
                        .setAuthSeqId(parseNumberSafely(ctx.NUMBER(1).getText()))
                        .setResidueName(bases[1])
                        .build()
                );
        } else {
            logger.warn("Unexpected number of CHAIN/NUMBER tokens in basePairLine: {}", ctx.getText());
        }

        // Saenger classification, e.g. "XIX", or the bifurcated/other notation
        // "!(b_s)" - kept exactly as reported, no reformatting. RNAview's own "n/a" marker
        // means "not applicable", so it is treated the same as the field being absent (null),
        // not stored as the literal string "n/a". Not present on "stacked" lines (no Saenger
        // concept for stacking) and sometimes absent even for a classified pair.
        if (ctx.SAENGER() != null) {
            String rawSaenger = ctx.SAENGER().getText();
            pairBuilder.setSaengerClassification("n/a".equals(rawSaenger) ? null : rawSaenger);
        }

        if (logger.isDebugEnabled()) {
            logger.debug("Base pair line: {}-{} ({}-{})", positionsString, basePair, bases[0], bases[1]);
        }
    }

    private String stripChainColon(String chainToken) {
        return chainToken != null && chainToken.endsWith(":") ? chainToken.substring(0, chainToken.length() - 1) : chainToken;
    }

    private Integer parseNumberSafely(String text) {
        try {
            return Integer.parseInt(text);
        } catch (NumberFormatException e) {
            logger.warn("Failed to parse residue number from '{}'", text, e);
            return null;
        }
    }

    private String normalizeResidue(String residue) {
        if (residue == null || residue.isEmpty()) return "N";
        char first = residue.charAt(0);
        return Character.isLowerCase(first) ? "N" : residue;
    }

    /**
     * Called when exiting a {@code basePairLine} rule.
     * Adds the completed pair to the structure builder.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitBasePairLine(RNAviewGrammarParser.BasePairLineContext ctx) {
        if (pairBuilder != null) {
            structureBuilder.addPair(pairBuilder.build());
        }
    }

    /**
     * Called when entering an {@code annotation} rule.
     * Determines the bond type:
     * <ul>
     *   <li>If the annotation is "stacked" → uses {@code BondType.fromString("stacking")}</li>
     *   <li>Otherwise → calls {@link #getType(String, String)} to convert edge pair and orientation</li>
     * </ul>
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterAnnotation(RNAviewGrammarParser.AnnotationContext ctx) {
        if (pairBuilder == null) {
            logger.warn("Annotation encountered but no valid pair builder - skipping");
            return;
        }
        if (ctx.STACKED() != null) {
            pairBuilder.setType(BondType.STACKING);
            if (logger.isTraceEnabled()) logger.trace("Annotation: stacking interaction");
        } else {
            String edgePair = ctx.EDGE_PAIR().getText();
            String orientation = ctx.ORIENTATION().getText();
            EdgePairConverter.EdgeConversion conversion = EdgePairConverter.convert(edgePair, orientation);
            pairBuilder
                .setType(conversion.type())
                .setCisTransOrientation(orientationOf(orientation))
                .setFirstEdge(conversion.firstEdge())
                .setSecondEdge(conversion.secondEdge());
            if (logger.isTraceEnabled()) {
                logger.trace(
                    "Annotation: edgePair={}, orientation={} -> BondType={}",
                    edgePair,
                    orientation,
                    conversion.type()
                );
            }
        }
    }

    /** RNAview writes {@code cis} and {@code tran}: {@code "cis"}, {@code "trans"}, or {@code null} for any other text. */
    private static String orientationOf(String orientation) {
        return switch (orientation) {
            case "cis" -> "cis";
            case "tran" -> "trans";
            default -> null;
        };
    }

    /**
     * Helper class that converts an RNAview edge pair (e.g., "W/W", "S/H", "-/-")
     * and orientation ("cis"/"trans") into the corresponding {@link BondType}.
     *
     * <p>This class is stateless and thread‑safe; its static mapping tables are built once.
     * The conversion rules are:
     * <ul>
     *   <li>If either edge is '.' or '?' → {@code BondType.UNKNOWN}; the other edge, if it is W, H or S, is kept.</li>
     *   <li>If both edges are identical and are '-' or '+' → canonical pair (cWW or tWW).</li>
     *   <li>Otherwise, the result is constructed as {@code prefix + edge1 + edge2},
     *       where prefix is 'c' for cis and 't' for trans.</li>
     * </ul>
     */
    private static final class EdgePairConverter {

        // No instantiation
        private EdgePairConverter() {
            throw new UnsupportedOperationException("Utility class");
        }

        /**
         * The result of converting an RNAview edge pair: the resolved (canonicalised)
         * {@link BondType} family, plus the raw, position‑faithful edge letters — which
         * residue (first vs second, i.e. {@code pos1} vs {@code pos2}) had which edge before
         * that canonicalisation.
         *
         * @param type       the resolved {@link BondType}, a symmetric family that does not keep the order of the edges
         * @param firstEdge  the raw edge for the first residue ("W"/"H"/"S"), or {@code null}
         * @param secondEdge the raw edge for the second residue ("W"/"H"/"S"), or {@code null}
         */
        record EdgeConversion(BondType type, String firstEdge, String secondEdge) {}

        /**
         * Converts an RNAview edge pair and orientation to a BondType, preserving the raw
         * per‑residue edges alongside it.
         *
         * @param edgePair    the edge pair string (e.g., "W/W", "-/-", "S/H")
         * @param orientation the orientation ("cis" or "trans")
         * @return the conversion result; {@link EdgeConversion#type()} is
         *         {@code BondType.UNKNOWN} if the edge pair is malformed or not recognised
         */
        static EdgeConversion convert(String edgePair, String orientation) {
            String prefix = "cis".equals(orientation) ? "c" : "t";
            if (edgePair == null || edgePair.length() < 3 || edgePair.charAt(1) != '/') {
                logger.warn("Malformed EDGE_PAIR string: '{}' - expected format X/Y", edgePair);
                return new EdgeConversion(BondType.UNKNOWN, null, null);
            }
            char edge1 = edgePair.charAt(0);
            char edge2 = edgePair.charAt(2);

            // Unknown edge characters
            if (edge1 == '.' || edge2 == '.' || edge1 == '?' || edge2 == '?') {
                logger.warn("Unknown edge character(s) in '{}' - setting bond type to UNKNOWN", edgePair);
                return new EdgeConversion(BondType.UNKNOWN, BondType.edgeLetterOrNull(edge1), BondType.edgeLetterOrNull(edge2));
            }

            // Special case: '-' or '+' indicate canonical Watson-Crick pairs (WW) - both edges
            // are Watson-Crick by definition, same interpretation BondType.fromString already
            // applies below, just made explicit here for the raw edges too.
            if (edge1 == edge2 && (edge1 == '-' || edge1 == '+')) {
                return new EdgeConversion(BondType.fromString(prefix + "WW"), "W", "W");
            }

            // Default: combine prefix and edges
            BondType type = BondType.fromString(prefix + edge1 + edge2);
            return new EdgeConversion(type, BondType.edgeLetterOrNull(edge1), BondType.edgeLetterOrNull(edge2));
        }
    }
}
