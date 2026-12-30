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

package it.unicam.cs.bdslab.rna2dunifier.listeners.x3dna;

import it.unicam.cs.bdslab.JSON.JSONBaseListener;
import it.unicam.cs.bdslab.JSON.JSONParser;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import java.util.*;
import java.util.regex.Matcher;
import java.util.regex.Pattern;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Custom ANTLR listener for parsing x3dna JSON output files.
 *
 * <p>This listener processes JSON grammar parse events (from x3dna output)
 * to build an {@link ExtendedRNASecondaryStructure} object. It handles:
 * <ul>
 *   <li>Extracting base‑pair information only from the top‑level {@code "pairs"} array,
 *       ignoring nested arrays with the same name (e.g., inside {@code "helices"} or {@code "stems"}).</li>
 *   <li>Parsing nucleotide identifiers in formats like {@code "A.G2"}, {@code "A.GTP1"}, {@code "A.A23/76"} or
 *       {@code "A.C190^A"} into a nucleotide letter (or {@code "N"} for non‑standard residues), a PDB position
 *       number and, from the {@code ^X} suffix, an insertion code.</li>
 *   <li>Extracting the chain prefix (e.g. {@code "A"} in {@code "A.G2"}) into a {@link ResidueId}
 *       per residue.</li>
 *   <li>Keeping the raw, non‑"N"-normalised residue code (e.g. {@code "GTP"}) in that same
 *       {@link ResidueId}, while {@code nt1}/{@code nt2} stay normalised on
 *       {@link Pair#getNucleotide1()}/{@link Pair#getNucleotide2()} for compatibility.</li>
 *   <li>Converting x3dna bond type annotations (e.g., {@code "cWW"}, {@code "tSH"}) into internal {@link BondType},
 *       and keeping the cis/trans orientation also when an edge is unknown (e.g. {@code "c.W"}).</li>
 *   <li>Building a zero‑based position map from the residues, identified by PDB number and insertion code, to
 *       ensure consistent indexing: the residues are ordered by number and, with the same number, the one without a
 *       code comes first, then the others in the order of their codes.</li>
 *   <li>Skipping, with a warning, a pair of which one of the two residues cannot be read, or that has no bond
 *       type ({@code "LW"} absent or {@code null}).</li>
 *   <li>Declaring that the insertion codes are reported
 *       ({@link ExtendedRNASecondaryStructure#reportsInsertionCodes()}).</li>
 *   <li>Reading the top‑level {@code "program"} field (DSSR's own version string) into the
 *       structure's header info under the key {@code "Tool Version"}.</li>
 *   <li>Reading {@code metadata.str_id} (only present in the "full" JSON variant) into the
 *       structure's header info under the key {@code "PDB ID"}.</li>
 *   <li>Reading each pair's {@code "Saenger"} field (e.g. {@code "19-XIX"}).</li>
 * </ul>
 *
 * @author Francesco Palozzi
 * @author Leonardo Castignani
 * @see ExtendedRNASecondaryStructure
 * @see BondType
 */
public class JSONX3dnaListener extends JSONBaseListener {

    private static final Logger logger = LoggerFactory.getLogger(JSONX3dnaListener.class);

    /** Builder for the final RNA secondary structure. */
    private ExtendedRNASecondaryStructure.Builder structureBuilder;

    /** The final built structure. */
    private ExtendedRNASecondaryStructure structure;

    /** Builder for the current base pair being processed. */
    private Pair.Builder currentPairBuilder;

    /** Maps residues (PDB number and insertion code) to zero‑based indices. */
    private final Map<ResidueKey, Integer> positionMap = new HashMap<>();

    /** Identifier read from {@code "nt1"} of the current pair, as written in the file; for the warnings. */
    private String currentNt1;

    /** Identifier read from {@code "nt2"} of the current pair, as written in the file; for the warnings. */
    private String currentNt2;

    /** Flag indicating whether we are inside the top‑level {@code "pairs"} array. */
    private boolean inPairs = false;

    /**
     * Flag indicating whether we are inside the top‑level {@code "metadata"} object
     * (holds DSSR's {@code "str_id"}, e.g. {@code "1YMO"}).
     */
    private boolean inMetadata = false;

    /** Helper for parsing residue identifiers. */
    private ResidueParser residueParser;

    /** Current nesting depth of JSON objects (used to detect top‑level members). */
    private int depth = 0;

    /**
     * Returns the parsed RNA secondary structure.
     *
     * @return the built {@link ExtendedRNASecondaryStructure}
     */
    public ExtendedRNASecondaryStructure getStructure() {
        return structure;
    }

    /**
     * Called when entering the root {@code json} rule.
     * Initialises the structure builder and the residue parser.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterJson(JSONParser.JsonContext ctx) {
        // DSSR writes the insertion code in the identifiers: a residue without it has none
        structureBuilder = new ExtendedRNASecondaryStructure.Builder().setReportsInsertionCodes(true);
        residueParser = new ResidueParser(positionMap);
        if (logger.isDebugEnabled()) logger.debug("Started parsing x3dna JSON file");
    }

    /**
     * Called when exiting the root {@code json} rule.
     * Builds the final structure.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitJson(JSONParser.JsonContext ctx) {
        structure = structureBuilder.build();
        logger.info("Finished x3dna parsing: pairs={}", structure.getPairs().size());
    }

    /**
     * Called when entering an {@code object} rule.
     * If inside the top‑level {@code "pairs"} array, creates a new {@link Pair.Builder}
     * for the upcoming pair object.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterObject(JSONParser.ObjectContext ctx) {
        if (inPairs) {
            currentPairBuilder = new Pair.Builder();
            currentNt1 = null;
            currentNt2 = null;
        }
    }

    /**
     * Called when exiting an {@code object} rule.
     * If inside the top‑level {@code "pairs"} array, builds the pair and adds it
     * to the structure builder, only if both its residues have been read and it has a bond type; otherwise the
     * pair is skipped with a warning.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitObject(JSONParser.ObjectContext ctx) {
        if (inPairs && currentPairBuilder != null) {
            Pair p = currentPairBuilder.build();
            // A residue that cannot be read leaves its side of the pair without a ResidueId. The positions
            // cannot tell it: the builder starts them from 0, which is a valid position.
            boolean read1 = p.getResidue1() != null;
            boolean read2 = p.getResidue2() != null;
            if (read1 && read2) {
                // only "LW" sets the type: without it the pair has none
                if (p.getType() != null) {
                    structureBuilder.addPair(p);
                } else {
                    logger.warn(
                        "Skipping pair: the bond type could not be read (LW is missing, nt1='{}', nt2='{}')",
                        currentNt1,
                        currentNt2
                    );
                }
            } else if (!read1 && !read2) {
                logger.warn("Skipping pair: neither residue could be read (nt1='{}', nt2='{}')", currentNt1, currentNt2);
            } else {
                logger.warn(
                    "Skipping pair: the residue of {} could not be read ('{}')",
                    read1 ? "nt2" : "nt1",
                    read1 ? currentNt2 : currentNt1
                );
            }
        }
        currentPairBuilder = null;
    }

    /**
     * Called when entering a {@code member} rule (a key‑value pair in a JSON object).
     * Processes the member based on its name and current nesting depth.
     * <ul>
     *   <li>If the member is {@code "pairs"} at depth 1 (top‑level object), activates
     *       the {@code inPairs} flag and builds the position map.</li>
     *   <li>If inside {@code inPairs} and a pair builder exists, processes fields
     *       {@code nt1}, {@code nt2}, and {@code LW} by delegating to the residue parser
     *       or setting the bond type.</li>
     * </ul>
     *
     * @param ctx the parse tree context
     */
    @Override
    public void enterMember(JSONParser.MemberContext ctx) {
        String key = stripQuotes(ctx.STRING().getText());
        depth++;

        if (depth == 1 && key.equals("pairs")) {
            inPairs = true;
            buildPositionMap(ctx);
        } else if (depth == 1 && key.equals("program")) {
            // Top-level DSSR "program" field, e.g. "DSSR v2.8.1-2026mar12 by xiangjun@x3dna.org".
            String val = getStringValue(ctx.value());
            if (val != null) structureBuilder.addHeaderInfo("Tool Version", val);
        } else if (depth == 1 && key.equals("metadata")) {
            // Only the "full" DSSR JSON (as opposed to the pair-only variant) has this object.
            inMetadata = true;
        } else if (inMetadata && depth == 2 && key.equals("str_id")) {
            // DSSR's own "structure identifier, derived from inpfile with extension
            // removed" (per its "notes"), e.g. "1YMO" — a genuine tool-reported field, not
            // something we derive ourselves from a file name.
            String val = getStringValue(ctx.value());
            if (val != null) structureBuilder.addHeaderInfo("PDB ID", val);
        } else if (inPairs && currentPairBuilder != null) {
            String val = getStringValue(ctx.value());
            if (val == null) return;

            switch (key) {
                case "nt1":
                    currentNt1 = val;
                    residueParser.setResidue(currentPairBuilder, val, true);
                    break;
                case "nt2":
                    currentNt2 = val;
                    residueParser.setResidue(currentPairBuilder, val, false);
                    break;
                case "LW":
                    currentPairBuilder.setType(BondType.fromString(val));
                    // DSSR reports "LW" already prefixed with cis/trans and in
                    // position-faithful order (nt1's edge, then nt2's edge) - real examples in
                    // the test samples include non-canonical-order codes like "cHW"/"cSW",
                    // which BondType.fromString's canonicalisation alone would collapse.
                    String[] edges = BondType.extractRawEdges(val);
                    currentPairBuilder.setFirstEdge(edges[0]).setSecondEdge(edges[1]).setCisTransOrientation(orientationOf(val));
                    break;
                case "Saenger":
                    // DSSR's own "not applicable" marker is "--"; treated as
                    // absent (null) rather than stored as that literal string, same rule
                    // applied to RNAview's "n/a". Kept exactly as reported otherwise (e.g.
                    // "19-XIX"), no reformatting.
                    currentPairBuilder.setSaengerClassification("--".equals(val) ? null : val);
                    break;
            }
        }
    }

    /**
     * Reads the orientation from the first character of DSSR's {@code "LW"}: {@code 'c'} or {@code 't'}.
     *
     * @param lw the raw code, e.g. {@code "cWW"}, {@code "t.S"}, {@code ".WW"} or {@code "--"}
     * @return {@code "cis"}, {@code "trans"}, or {@code null} for any other character
     */
    private static String orientationOf(String lw) {
        if (lw.startsWith("c")) return "cis";
        if (lw.startsWith("t")) return "trans";
        return null;
    }

    /**
     * Called when exiting a {@code member} rule.
     * Decrements the depth counter and, if the member is the top‑level {@code "pairs"},
     * disables the {@code inPairs} flag.
     *
     * @param ctx the parse tree context
     */
    @Override
    public void exitMember(JSONParser.MemberContext ctx) {
        depth--;
        String key = stripQuotes(ctx.STRING().getText());
        if (logger.isDebugEnabled()) logger.debug("Exited pairs");
        if (key.equals("pairs")) {
            inPairs = false;
        }
        if (key.equals("metadata")) {
            inMetadata = false;
        }
    }

    /**
     * Builds the position map by scanning the top‑level {@code "pairs"} array.
     * Collects all unique residues (PDB number and insertion code) from the {@code nt1} and
     * {@code nt2} fields, sorts them (see {@link ResidueKey}), and assigns a zero‑based index to each.
     *
     * @param ctx the member context of the {@code "pairs"} key
     */
    private void buildPositionMap(JSONParser.MemberContext ctx) {
        SortedSet<ResidueKey> residues = new TreeSet<>();
        JSONParser.ArrayContext array = ctx.value().array();
        if (array == null) return;

        for (JSONParser.ValueContext val : array.value()) {
            JSONParser.ObjectContext obj = val.object();
            if (obj == null) continue;
            for (JSONParser.MemberContext member : obj.member()) {
                String key = stripQuotes(member.STRING().getText());
                if (key.equals("nt1") || key.equals("nt2")) {
                    String full = getStringValue(member.value());
                    if (full != null) {
                        ResidueKey residue = residueParser.extractKey(full);
                        if (residue != null) residues.add(residue);
                    }
                }
            }
        }

        positionMap.clear();
        int index = 0;
        for (ResidueKey residue : residues) {
            positionMap.put(residue, index++);
        }
        if (logger.isDebugEnabled()) logger.debug("Position map built with {} entries", positionMap.size());
    }

    // ----------------------------------------------------------------------
    // Utility methods
    // ----------------------------------------------------------------------

    /**
     * Removes leading and trailing double quotes from a string.
     *
     * @param s the input string
     * @return the unquoted string
     */
    private static String stripQuotes(String s) {
        return s.replaceAll("^\"|\"$", "");
    }

    /**
     * Extracts the string value from a JSON value context.
     * Handles both quoted strings and numbers.
     *
     * @param valueCtx the value context
     * @return the extracted string, or {@code null} if not a string or number
     */
    private String getStringValue(JSONParser.ValueContext valueCtx) {
        if (valueCtx.STRING() != null) {
            return stripQuotes(valueCtx.STRING().getText());
        }
        if (valueCtx.NUMBER() != null) {
            return valueCtx.NUMBER().getText();
        }
        return null;
    }

    // ----------------------------------------------------------------------
    // Key of a residue
    // ----------------------------------------------------------------------

    /**
     * Identifies a residue within the chain of the file by its PDB number and its insertion code ({@code null} when
     * there is none). The natural order is by number; with the same number the residue without a code comes first,
     * then the codes in the order of {@link String#compareTo(String)}.
     */
    private record ResidueKey(int number, String insertionCode) implements Comparable<ResidueKey> {
        private static final Comparator<ResidueKey> ORDER = Comparator
            .comparingInt(ResidueKey::number)
            .thenComparing(ResidueKey::insertionCode, Comparator.nullsFirst(Comparator.naturalOrder()));

        @Override
        public int compareTo(ResidueKey other) {
            return ORDER.compare(this, other);
        }
    }

    // ----------------------------------------------------------------------
    // Helper class for residue parsing
    // ----------------------------------------------------------------------

    /**
     * Helper class for parsing x3dna residue identifiers.
     * <p>
     * Recognised formats (the residue part, after the chain prefix):
     * <ul>
     *   <li>Name followed by the PDB number: the number is the trailing digits and the name is
     *       everything before them, so the name may start with a digit or contain digits:
     *       {@code "G2"} → name {@code "G"}, position {@code 2}; {@code "GTP1"} → {@code "GTP"} / {@code 1};
     *       {@code "2MG966"} → {@code "2MG"} / {@code 966}; {@code "G7M527"} → {@code "G7M"} / {@code 527};
     *       {@code "PSU516"} → {@code "PSU"} / {@code 516}.</li>
     *   <li>Slash format: the name is the part before the separator and the position is the digits
     *       after it: {@code "A23/76"} → {@code "A23"} / {@code 76}; {@code "MA6/1519"} → {@code "MA6"} / {@code 1519}.
     *       A backslash (also doubled, because JSON strings are not unescaped here) is treated as a slash.</li>
     *   <li>Insertion code: either format may end with {@code ^X}, where {@code X} is the insertion code, as in
     *       {@code "C190^A"} → {@code "C"} / {@code 190} / code {@code A}, or {@code "A23/76^A"} → {@code "A23"} /
     *       {@code 76} / code {@code A}. Without the suffix the code is {@code null}; a {@code ^} without a code
     *       (e.g. {@code "G190^"}) is not a valid identifier.</li>
     * </ul>
     * A residue is placed by its number and its insertion code ({@link ResidueKey}), so that {@code 190},
     * {@code 190^A} and {@code 190^B} are three residues, in this order.
     * The raw residue name is kept as-is in {@link ResidueId#getResidueName()}. The one-letter
     * nucleotide is derived from the letters of the name only: one letter is used as is; with
     * several letters, the last one is used if it is A, C, G or U (e.g. {@code "2MG"} → {@code "G"},
     * {@code "MA6"} → {@code "A"}, {@code "PSU"} → {@code "U"}), otherwise {@code "N"}
     * (e.g. {@code "GTP"}). This is a heuristic: some names (e.g. {@code "G7M"}) end up as {@code "N"}.
     * All identifiers are expected to be prefixed by a chain identifier and a dot,
     * e.g., {@code "A.G2"}. The dot and chain part are stripped before parsing.
     */
    private static final class ResidueParser {

        // "name/number" (a backslash is accepted too, also doubled): name before, digits after.
        private static final Pattern SLASH_PATTERN = Pattern.compile("^(.+?)[/\\\\]+([0-9]+)$");
        // "namenumber": the number is the trailing digits, the name is everything before them
        // (it may start with a digit or contain digits, e.g. "2MG966", "G7M527").
        private static final Pattern TRAILING_NUMBER_PATTERN = Pattern.compile("^(.*[A-Za-z])([0-9]+)$");
        // "...^code": the insertion code is what follows the caret, it cannot be empty nor contain another caret.
        private static final Pattern INSERTION_CODE_PATTERN = Pattern.compile("^(.+)\\^([^\\^]+)$");

        private final Map<ResidueKey, Integer> positionMap;

        /**
         * Creates a new residue parser with the given position mapping.
         *
         * @param positionMap mapping from residues (PDB number and insertion code) to zero‑based indices
         */
        ResidueParser(Map<ResidueKey, Integer> positionMap) {
            this.positionMap = positionMap;
        }

        /**
         * Extracts and sets residue information (position and nucleotide) into a {@link Pair.Builder}.
         *
         * @param builder        the {@code Pair.Builder} to update
         * @param fullIdentifier the full string (e.g., {@code "A.G2"})
         * @param isFirst        {@code true} for {@code nt1}, {@code false} for {@code nt2}
         */
        void setResidue(Pair.Builder builder, String fullIdentifier, boolean isFirst) {
            String residuePart = extractIdentifier(fullIdentifier);
            if (residuePart == null) return;

            String[] parsed = parse(residuePart);
            if (parsed == null) return;

            String base = parsed[0];
            int pdbPos;
            try {
                pdbPos = Integer.parseInt(parsed[1]);
            } catch (NumberFormatException e) {
                logger.warn("Invalid position in '{}'", residuePart);
                return;
            }

            String insertionCode = parsed[3];
            Integer idx = positionMap.get(new ResidueKey(pdbPos, insertionCode));
            if (idx == null) {
                logger.warn("Residue '{}' not in map", residuePart);
                return;
            }

            // The chain prefix (e.g. "A" in "A.G2") is kept in the ResidueId.
            // rawBase (parsed[2]) keeps the pre-"N"-normalisation code (e.g. "GTP"),
            // while nucleotide1/nucleotide2 above stay normalised for BpseqExporter compatibility.
            ResidueId residueId = new ResidueId.Builder()
                .setAuthAsymId(extractChain(fullIdentifier))
                .setAuthSeqId(pdbPos)
                .setInsertionCode(insertionCode)
                .setResidueName(parsed[2])
                .build();

            if (isFirst) {
                builder.setPos1(idx).setNucleotide1(base).setResidue1(residueId);
            } else {
                builder.setPos2(idx).setNucleotide2(base).setResidue2(residueId);
            }
        }

        /**
         * Extracts just the key (PDB number and insertion code) of the residue of a full identifier.
         *
         * @param fullIdentifier the full string (e.g., {@code "A.G2"} or {@code "A.C190^A"})
         * @return the key of the residue, or {@code null} if extraction fails
         */
        ResidueKey extractKey(String fullIdentifier) {
            String residuePart = extractIdentifier(fullIdentifier);
            if (residuePart == null) return null;
            String[] parsed = parse(residuePart);
            if (parsed == null) return null;
            try {
                return new ResidueKey(Integer.parseInt(parsed[1]), parsed[3]);
            } catch (NumberFormatException e) {
                return null;
            }
        }

        /**
         * Extracts the residue part (everything after the first dot) from a full identifier.
         *
         * @param full the full identifier (e.g., {@code "A.G2"})
         * @return the residue part (e.g., {@code "G2"}) or {@code null} if input is invalid
         */
        private String extractIdentifier(String full) {
            if (full == null || full.isEmpty()) return null;
            String[] parts = full.split("\\.");
            if (parts.length < 2) {
                logger.warn("No dot in '{}', using as is (may cause issues)", full);
                return full;
            }
            // In case of multiple dots, take everything after the first dot
            return full.substring(full.indexOf('.') + 1);
        }

        /**
         * Extracts the chain identifier (everything before the first dot) from a full
         * identifier, e.g. {@code "A.G2"} → {@code "A"}.
         *
         * @param full the full identifier (e.g., {@code "A.G2"})
         * @return the chain identifier, or {@code null} if there is no dot to split on
         */
        private String extractChain(String full) {
            if (full == null || full.isEmpty()) return null;
            int dotIndex = full.indexOf('.');
            if (dotIndex < 0) return null;
            return full.substring(0, dotIndex);
        }

        /**
         * Parses a residue string into an array of [base, position, rawBase, insertionCode].
         * Handles formats such as {@code "G2"}, {@code "GTP1"}, {@code "2MG966"}, {@code "G7M527"},
         * {@code "A23/76"} and {@code "MA6/1519"}, each optionally followed by {@code ^X}
         * (see the class Javadoc for the rules).
         *
         * @param residue the residue string (without chain prefix)
         * @return a four‑element array: [base (or "N" for non‑standard), position as string,
         *         raw base code before "N"-normalisation, insertion code or {@code null}], or
         *         {@code null} if parsing fails
         */
        private String[] parse(String residue) {
            String rawBase;
            String posStr;

            // the insertion code, if any, is taken off before looking for the name and the number
            String nameAndNumber = residue;
            String insertionCode = null;
            Matcher insertionMatcher = INSERTION_CODE_PATTERN.matcher(residue);
            if (insertionMatcher.matches()) {
                nameAndNumber = insertionMatcher.group(1);
                insertionCode = insertionMatcher.group(2);
            }

            Matcher slashMatcher = SLASH_PATTERN.matcher(nameAndNumber);
            Matcher trailingMatcher = TRAILING_NUMBER_PATTERN.matcher(nameAndNumber);
            if (slashMatcher.matches()) {
                rawBase = slashMatcher.group(1);
                posStr = slashMatcher.group(2);
            } else if (trailingMatcher.matches()) {
                rawBase = trailingMatcher.group(1);
                posStr = trailingMatcher.group(2);
            } else {
                logger.warn("No name and position number found in '{}'", residue);
                return null;
            }

            // The nucleotide letter is derived from the letters of the name only.
            String letters = rawBase.replaceAll("[^A-Za-z]", "");
            if (letters.isEmpty()) {
                logger.warn("No alphabetic base found in '{}'", residue);
                return null;
            }
            String base;
            if (letters.length() == 1) {
                base = letters;
            } else {
                String last = letters.substring(letters.length() - 1);
                if ("ACGU".contains(last)) {
                    base = last;
                    if (logger.isDebugEnabled()) logger.debug("Modified residue '{}' - nucleotide '{}' deduced from its last letter", rawBase, base);
                } else {
                    logger.warn("Uncommon residue '{}' (original part '{}') - normalising to 'N'", rawBase, residue);
                    base = "N";
                }
            }

            return new String[] { base, posStr, rawBase, insertionCode };
        }
    }
}
