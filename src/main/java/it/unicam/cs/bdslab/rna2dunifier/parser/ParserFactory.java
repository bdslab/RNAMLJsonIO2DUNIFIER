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

package it.unicam.cs.bdslab.rna2dunifier.parser;

import it.unicam.cs.bdslab.rna2dunifier.parser.impl.*;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.util.regex.Pattern;

/**
 * Factory class for obtaining RNA structure parsers based on the tool type.
 *
 * <p>This factory provides a convenient way to instantiate the appropriate
 * parser implementation for a given output format (e.g., FR3D, RNAview, RNApolis,
 * mc‑annotate, Barnaba, bpnet, x3dna).
 *
 * @author Francesco Palozzi
 * @see RnaStructureParser
 * @see ToolType
 */
public class ParserFactory {

    /**
     * The start of a line of the FR3D text format: a unit id, that is five or more fields separated by {@code |} with
     * an integer (the residue number) in the fifth one, followed by a TAB.
     */
    private static final Pattern FR3D_TEXT_LINE = Pattern.compile("[^|\\t]*(?:\\|[^|\\t]*){3}\\|-?\\d+(?:\\|[^|\\t]*)*\\t");

    /** The character that a UTF-8 byte order mark decodes to. */
    private static final String BYTE_ORDER_MARK = "\uFEFF";

    /** The start of a line of the residue map of a Barnaba output on a compacted PDB file. */
    private static final Pattern BARNABA_MAP_LINE = Pattern.compile("^# residue-map ", Pattern.MULTILINE);

    /**
     * Returns a parser instance for the specified tool type.
     *
     * @param type the tool type (format) for which a parser is requested
     * @return an implementation of {@link RnaStructureParser} capable of parsing
     *         files produced by the given tool
     */
    public static RnaStructureParser getParser(ToolType type) {
        return switch (type) {
            case FR3D -> new Fr3dParser();
            case RNAVIEW -> new RnaviewParser();
            case RNAPOLIS -> new RnapolisParser();
            case MCANNOTATE -> new McAnnotateParser();
            case BARNABA -> new BarnabaParser();
            case BPNET -> new BpnetParser();
            case X3DNA -> new X3dnaParser();
        };
    }

    /**
     * Automatically detects the tool type by scanning the first kilobytes
     * of the input stream for format-specific signatures. An initial UTF-8 byte order mark is ignored, as the
     * parsers ignore it.
     *
     * <p>The detection heuristics, derived from the ANTLR grammars, are:
     * <ol>
     *   <li><b>RNAview</b>  – contains the literal {@code BEGIN_base-pair}</li>
     *   <li><b>McAnnotate</b> – contains {@code Residue conformations}</li>
     *   <li><b>RNApolis</b>  – contains a FASTA-style header ({@code >…}) followed by {@code seq}</li>
     *   <li><b>Barnaba</b>   – contains the sequence header line {@code # sequence }, or a line that starts with
     *       {@code # residue-map } (a long map pushes the sequence line beyond the inspected bytes)</li>
     *   <li><b>FR3D</b>      – JSON containing the key {@code "annotations"}</li>
     *   <li><b>X3DNA</b>     – JSON containing the key {@code "pairs"}</li>
     *   <li><b>Bpnet</b>     – lines containing a {@code ?} separator and a bond token like {@code W:WC}</li>
     *   <li><b>FR3D</b>      – text format: the first line that is not blank starts with a unit id (five or more
     *       fields separated by {@code |}, the fifth one an integer) followed by a TAB</li>
     * </ol>
     *
     * <p><b>Important:</b> the stream must support {@link InputStream#mark(int)} /
     * {@link InputStream#reset()} (wrap it in a {@link java.io.BufferedInputStream}
     * if it does not). The stream position is restored before returning so the
     * caller can still parse normally.
     *
     * @param inputStream the stream to inspect (must support mark/reset)
     * @return the detected {@link ToolType}
     * @throws IOException                if reading fails
     * @throws IllegalArgumentException   if the format cannot be recognised
     */
    public static ToolType detectTool(InputStream inputStream) throws IOException {
        final int PEEK_SIZE = 4096;
        inputStream.mark(PEEK_SIZE);
        byte[] buf = inputStream.readNBytes(PEEK_SIZE);
        inputStream.reset();

        String preview = new String(buf, StandardCharsets.UTF_8);
        // the rules for JSON look at the first character after trim(), which does not remove the mark
        if (preview.startsWith(BYTE_ORDER_MARK)) preview = preview.substring(1);

        if (preview.contains("BEGIN_base-pair")) return ToolType.RNAVIEW;
        if (preview.contains("Residue conformations")) return ToolType.MCANNOTATE;
        if (preview.contains(">") && preview.contains("seq ")) return ToolType.RNAPOLIS;

        // Barnaba: sequence header line, or residue map
        if (preview.contains("# sequence ") || BARNABA_MAP_LINE.matcher(preview).find()) return ToolType.BARNABA;

        // JSON formats: distinguish by dominant key
        if (preview.trim().startsWith("{") || preview.trim().startsWith("[")) {
            if (preview.contains("\"annotations\"")) return ToolType.FR3D;
            if (preview.contains("\"pairs\"")) return ToolType.X3DNA;
        }

        // Bpnet: lines with '?' separator and W:W bond notation
        if (
            preview.contains("?") && preview.matches("(?s).*\\d+\\s+\\d+\\s+\\w+\\s+\\?.*[WSHE]:[WSHE][CT].*")
        ) return ToolType.BPNET;

        // FR3D text format. Checked last: it can only recognise inputs that none of the rules above recognises
        if (isFr3dText(preview)) return ToolType.FR3D;

        throw new IllegalArgumentException("Unable to detect the tool type from the provided input.");
    }

    private static boolean isFr3dText(String preview) {
        return preview
            .lines()
            .filter(line -> !line.isBlank())
            .findFirst()
            .map(line -> FR3D_TEXT_LINE.matcher(line).lookingAt())
            .orElse(false);
    }
}
