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

package it.unicam.cs.bdslab.rna2dunifier.listeners.fr3d;

import it.unicam.cs.bdslab.fr3dtext.Fr3dTextGrammarBaseListener;
import it.unicam.cs.bdslab.fr3dtext.Fr3dTextGrammarParser;
import it.unicam.cs.bdslab.rna2dunifier.models.BondType;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.models.Pair;
import it.unicam.cs.bdslab.rna2dunifier.models.ResidueId;
import java.text.ParseException;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.regex.Pattern;
import java.util.stream.Collectors;
import java.util.stream.Stream;
import org.antlr.v4.runtime.Token;
import org.antlr.v4.runtime.misc.ParseCancellationException;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * ANTLR listener for the text output of FR3D ({@code *_basepair.txt}), which builds an
 * {@link ExtendedRNASecondaryStructure}. It must walk a tree without syntax errors.
 *
 * <ul>
 *   <li>A file must have a single chain and a single model, because the residues are identified by number and
 *       insertion code only. Both unit ids of every line are checked, in the lines of the discarded families too,
 *       and an empty chain field counts as a chain of its own. A file with more than one chain or model is rejected:
 *       the walk ends with a {@link ParseCancellationException} whose cause is a {@link ParseException}, and no
 *       structure is built. The message is {@code line L:C <description>}, where {@code L:C} is the position of the
 *       first unit id that brings a second chain or model, and lists the models and the chains of the file.</li>
 *   <li>Only the 12 Leontis-Westhof families are read ({@code c} or {@code t} followed by two edges among
 *       {@code W}, {@code H}, {@code S}). The lines of any other family are discarded, with one {@code WARN} per
 *       family that gives their number.</li>
 *   <li>FR3D writes every interaction in both directions. Each line is turned so that the first residue is the one
 *       with the lower key (residue number, then no insertion code before the codes, then the codes in the order of
 *       {@link String#compareTo}); turning a line swaps the two edge letters of its family. Each pair of residues is
 *       then kept once; if it is given with different families, the first one is kept and a {@code WARN} is
 *       logged.</li>
 *   <li>The positions are zero-based indices: the dense rank, in the order above, of the residues of the pairs that
 *       are kept.</li>
 *   <li>The {@link ResidueId}s carry what the unit id says: author chain, residue number, insertion code, residue
 *       name and model. The structure declares that the format reports the insertion codes
 *       ({@link ExtendedRNASecondaryStructure#reportsInsertionCodes()}).</li>
 *   <li>The format gives no sequence and no header information; the crossing column is not read.</li>
 * </ul>
 *
 * @author Leonardo Castignani
 * @see JSONFr3dListener
 */
public class Fr3dTextListener extends Fr3dTextGrammarBaseListener {

    private static final Logger logger = LoggerFactory.getLogger(Fr3dTextListener.class);

    private static final Pattern LEONTIS_WESTHOF_FAMILY = Pattern.compile("[ct][WHS][WHS]");

    /** What identifies a residue and orders the residues: the number, then the insertion code ({@code null} first). */
    private record ResidueKey(int number, String insertionCode) implements Comparable<ResidueKey> {
        private static final Comparator<ResidueKey> ORDER = Comparator.comparingInt(ResidueKey::number).thenComparing(
            ResidueKey::insertionCode,
            Comparator.nullsFirst(Comparator.naturalOrder())
        );

        @Override
        public int compareTo(ResidueKey other) {
            return ORDER.compare(this, other);
        }

        @Override
        public String toString() {
            return insertionCode == null ? String.valueOf(number) : number + "^" + insertionCode;
        }
    }

    /** One unit id of a line. */
    private record Unit(ResidueKey key, int model, String chain, String name) {}

    /** The model and the chain of a unit id; the chain is {@code null} if its field is empty. */
    private record Origin(int model, String chain) {}

    /** The two residues of a pair, the lower one first. */
    private record PairKey(ResidueKey first, ResidueKey second) {}

    /** A line turned so that its first residue is the lower one. */
    private record Interaction(Unit first, Unit second, String family) {}

    /** The pairs that are kept, in the order of their first line. */
    private final Map<PairKey, Interaction> interactions = new LinkedHashMap<>();

    /** The number of discarded lines of every family that is not read. */
    private final Map<String, Integer> discardedFamilies = new LinkedHashMap<>();

    /** The conflicts already logged: the second direction of a conflicting line is not logged again. */
    private final Set<String> loggedConflicts = new HashSet<>();

    /** The models and chains of the unit ids of all the lines, in the order in which they appear. */
    private final Set<Origin> origins = new LinkedHashSet<>();

    /** The start of the first unit id that brings a second chain or model, {@code null} if there is none. */
    private Token secondOrigin;

    private ExtendedRNASecondaryStructure structure;

    /**
     * Returns the parsed RNA secondary structure.
     *
     * @return the built {@link ExtendedRNASecondaryStructure}, or {@code null} before the walk of the tree and if
     *         the file is rejected
     */
    public ExtendedRNASecondaryStructure getStructure() {
        return structure;
    }

    @Override
    public void enterInteraction(Fr3dTextGrammarParser.InteractionContext ctx) {
        // before the filter on the family: every line counts
        collectOrigin(ctx.left);
        collectOrigin(ctx.right);

        String family = ctx.kind.getText();
        if (!LEONTIS_WESTHOF_FAMILY.matcher(family).matches()) {
            discardedFamilies.merge(family, 1, Integer::sum);
            return;
        }
        Unit first = unit(ctx.left);
        Unit second = unit(ctx.right);
        if (second.key().compareTo(first.key()) < 0) {
            Unit swapped = first;
            first = second;
            second = swapped;
            family = "" + family.charAt(0) + family.charAt(2) + family.charAt(1);
        }
        PairKey pair = new PairKey(first.key(), second.key());
        Interaction kept = interactions.putIfAbsent(pair, new Interaction(first, second, family));
        if (kept != null && !kept.family().equals(family) && loggedConflicts.add(pair + family)) {
            logger.warn(
                "FR3D text: residues {} and {} are given both as {} and as {}: the first one, {}, is kept",
                pair.first(),
                pair.second(),
                kept.family(),
                family,
                kept.family()
            );
        }
    }

    @Override
    public void exitFr3dFile(Fr3dTextGrammarParser.Fr3dFileContext ctx) {
        requireSingleChainAndModel();

        discardedFamilies.forEach((family, lines) ->
            logger.warn(
                "FR3D text: interaction family '{}' is not one of the 12 Leontis-Westhof families: {} line(s) discarded",
                family,
                lines
            )
        );

        Map<ResidueKey, Integer> positions = new TreeMap<>();
        for (PairKey pair : interactions.keySet()) {
            positions.put(pair.first(), 0);
            positions.put(pair.second(), 0);
        }
        int next = 0;
        for (Map.Entry<ResidueKey, Integer> entry : positions.entrySet()) {
            entry.setValue(next++);
        }

        ExtendedRNASecondaryStructure.Builder builder = new ExtendedRNASecondaryStructure.Builder()
            // a unit id without an insertion code means that the residue has none
            .setReportsInsertionCodes(true);
        for (Interaction interaction : interactions.values()) {
            builder.addPair(pair(interaction, positions));
        }
        structure = builder.build();
        logger.info("Finished FR3D text parsing: residues={}, pairs={}", positions.size(), structure.getPairs().size());
    }

    private void collectOrigin(Fr3dTextGrammarParser.UnitContext ctx) {
        if (origins.add(new Origin(model(ctx), chain(ctx))) && origins.size() == 2) {
            secondOrigin = ctx.getStart();
        }
    }

    /** The residues are identified by number and insertion code only: pairs of two chains or models would merge. */
    private void requireSingleChainAndModel() {
        if (secondOrigin == null) {
            return;
        }
        int column = secondOrigin.getCharPositionInLine();
        String message =
            "line " + secondOrigin.getLine() + ":" + column +
            " a text file must have a single chain and a single model; found models: " +
            listed(origins.stream().map(o -> String.valueOf(o.model()))) +
            "; chains: " +
            listed(origins.stream().map(o -> o.chain() == null ? "(empty)" : o.chain()));
        throw new ParseCancellationException(new ParseException(message, column));
    }

    private static String listed(Stream<String> values) {
        return values.distinct().collect(Collectors.joining(", "));
    }

    private static int model(Fr3dTextGrammarParser.UnitContext ctx) {
        return integer(ctx.model);
    }

    /** The value of an integer token. A number out of the range of {@code int} rejects the file, at the token. */
    private static int integer(Token token) {
        try {
            return Integer.parseInt(token.getText());
        } catch (NumberFormatException e) {
            int column = token.getCharPositionInLine();
            String message = "line " + token.getLine() + ":" + column + " the number '" + token.getText() + "' is out of the range of int";
            throw new ParseCancellationException(new ParseException(message, column));
        }
    }

    private static String chain(Fr3dTextGrammarParser.UnitContext ctx) {
        return ctx.chain == null ? null : ctx.chain.getText();
    }

    private static Unit unit(Fr3dTextGrammarParser.UnitContext ctx) {
        return new Unit(
            new ResidueKey(integer(ctx.number), ctx.insertion == null ? null : ctx.insertion.getText()),
            model(ctx),
            chain(ctx),
            ctx.base.getText()
        );
    }

    private static Pair pair(Interaction interaction, Map<ResidueKey, Integer> positions) {
        String[] edges = BondType.extractRawEdges(interaction.family());
        return new Pair.Builder()
            .setPos1(positions.get(interaction.first().key()))
            .setPos2(positions.get(interaction.second().key()))
            .setType(BondType.fromString(interaction.family()))
            .setFirstEdge(edges[0])
            .setSecondEdge(edges[1])
            .setNucleotide1(sanitizeNucleotide(interaction.first().name()))
            .setNucleotide2(sanitizeNucleotide(interaction.second().name()))
            .setResidue1(residueId(interaction.first()))
            .setResidue2(residueId(interaction.second()))
            .build();
    }

    private static ResidueId residueId(Unit unit) {
        return new ResidueId.Builder()
            .setAuthAsymId(unit.chain())
            .setAuthSeqId(unit.key().number())
            .setInsertionCode(unit.key().insertionCode())
            .setResidueName(unit.name())
            .setModelId(unit.model())
            .build();
    }

    /** As for the JSON format: a residue name of more than one character becomes {@code N} in the pair. */
    private static String sanitizeNucleotide(String name) {
        if (name.length() > 1) {
            logger.warn("Uncommon residue '{}' – transforming to 'N'", name);
            return "N";
        }
        return name;
    }
}
