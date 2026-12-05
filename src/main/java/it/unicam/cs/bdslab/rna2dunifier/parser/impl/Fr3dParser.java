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

package it.unicam.cs.bdslab.rna2dunifier.parser.impl;

import it.unicam.cs.bdslab.JSON.JSONLexer;
import it.unicam.cs.bdslab.JSON.JSONParser;
import it.unicam.cs.bdslab.fr3dtext.Fr3dTextGrammarLexer;
import it.unicam.cs.bdslab.fr3dtext.Fr3dTextGrammarParser;
import it.unicam.cs.bdslab.rna2dunifier.listeners.fr3d.Fr3dTextListener;
import it.unicam.cs.bdslab.rna2dunifier.listeners.fr3d.JSONFr3dListener;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import java.io.ByteArrayInputStream;
import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.text.ParseException;
import org.antlr.v4.runtime.BaseErrorListener;
import org.antlr.v4.runtime.CharStream;
import org.antlr.v4.runtime.CharStreams;
import org.antlr.v4.runtime.CommonTokenStream;
import org.antlr.v4.runtime.RecognitionException;
import org.antlr.v4.runtime.Recognizer;
import org.antlr.v4.runtime.misc.ParseCancellationException;
import org.antlr.v4.runtime.tree.ParseTree;
import org.antlr.v4.runtime.tree.ParseTreeWalker;

/**
 * Parser implementation for FR3D output files, in the two formats of the tool.
 *
 * <ul>
 *   <li><b>JSON</b>: an input whose first character that is not blank is <code>{</code> or {@code [} (and also an
 *       empty or blank input). It is read with the ANTLR-generated lexer and parser for the JSON grammar and a
 *       {@link JSONFr3dListener}.</li>
 *   <li><b>Text</b> ({@code *_basepair.txt}): every other input. It is read with the grammar
 *       {@code Fr3dTextGrammar} and a {@link Fr3dTextListener}. A syntax error is never skipped: the parsing fails
 *       with a {@link ParseException} and no partial result. A text file must also have a single chain and a single
 *       model (see {@link Fr3dTextListener}): otherwise the parsing fails in the same way.</li>
 * </ul>
 *
 * <p>The format is chosen from the content; both build an {@link ExtendedRNASecondaryStructure} object.
 *
 * @author Francesco Palozzi
 * @author Leonardo Castignani
 * @see RnaStructureParser
 * @see JSONFr3dListener
 * @see Fr3dTextListener
 */
public class Fr3dParser implements RnaStructureParser {

    /**
     * Parses an FR3D output file, JSON or text, from the given input stream.
     *
     * @param inputStream the input stream containing the FR3D output
     * @return an {@link ExtendedRNASecondaryStructure} representing the parsed data
     * @throws IOException    if an I/O error occurs while reading the stream
     * @throws ParseException if a text input has a syntax error, or has more than one chain or model; the message
     *                        is {@code line L:C <description>} and the error offset is the column {@code C}
     */
    @Override
    public ExtendedRNASecondaryStructure parse(InputStream inputStream) throws IOException, ParseException {
        byte[] content = inputStream.readAllBytes();
        CharStream charStream = CharStreams.fromStream(new ByteArrayInputStream(content));
        return isJson(content) ? parseJson(charStream) : parseText(charStream);
    }

    /** A JSON document starts with a brace or a bracket; an empty or blank input is also left to the JSON path. */
    private static boolean isJson(byte[] content) {
        String text = new String(content, StandardCharsets.UTF_8);
        // a byte order mark is not part of the content
        int i = text.startsWith("\uFEFF") ? 1 : 0;
        while (i < text.length() && Character.isWhitespace(text.charAt(i))) {
            i++;
        }
        return i == text.length() || text.charAt(i) == '{' || text.charAt(i) == '[';
    }

    private static ExtendedRNASecondaryStructure parseJson(CharStream charStream) {
        // Lexer and parser from ANTLR
        JSONLexer lexer = new JSONLexer(charStream);
        CommonTokenStream tokens = new CommonTokenStream(lexer);
        JSONParser parser = new JSONParser(tokens);

        // Parsing
        ParseTree tree = parser.json();

        // Listener builds the structure
        JSONFr3dListener listener = new JSONFr3dListener();
        ParseTreeWalker.DEFAULT.walk(listener, tree);

        // Return secondary structure
        return listener.getStructure();
    }

    private static ExtendedRNASecondaryStructure parseText(CharStream charStream) throws ParseException {
        FirstSyntaxError error = new FirstSyntaxError();

        Fr3dTextGrammarLexer lexer = new Fr3dTextGrammarLexer(charStream);
        lexer.removeErrorListeners();
        lexer.addErrorListener(error);
        Fr3dTextGrammarParser parser = new Fr3dTextGrammarParser(new CommonTokenStream(lexer));
        parser.removeErrorListeners();
        parser.addErrorListener(error);

        ParseTree tree = parser.fr3dFile();
        // ANTLR recovers from errors: the tree of an input with errors is not walked
        if (error.message != null) {
            throw new ParseException(error.message, error.column);
        }

        Fr3dTextListener listener = new Fr3dTextListener();
        try {
            ParseTreeWalker.DEFAULT.walk(listener, tree);
        } catch (ParseCancellationException e) {
            // the listener rejects the file and builds no structure
            if (e.getCause() instanceof ParseException rejection) {
                throw rejection;
            }
            throw e;
        }
        return listener.getStructure();
    }

    /** Records the first syntax error reported by the lexer or the parser. */
    private static final class FirstSyntaxError extends BaseErrorListener {

        private String message;
        private int column;

        @Override
        public void syntaxError(
            Recognizer<?, ?> recognizer,
            Object offendingSymbol,
            int line,
            int charPositionInLine,
            String msg,
            RecognitionException e
        ) {
            if (message == null) {
                message = "line " + line + ":" + charPositionInLine + " " + msg;
                column = charPositionInLine;
            }
        }
    }
}
