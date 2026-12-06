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
import java.io.IOException;
import java.io.InputStream;
import java.text.ParseException;
import org.antlr.v4.runtime.CharStream;
import org.antlr.v4.runtime.CharStreams;
import org.antlr.v4.runtime.CommonTokenStream;
import org.antlr.v4.runtime.tree.ParseTree;

/**
 * Parser implementation for FR3D output files, in the two formats of the tool.
 *
 * <ul>
 *   <li><b>JSON</b>: an input whose first character that is not blank is <code>{</code> or {@code [}. It is read with
 *       the ANTLR-generated lexer and parser for the JSON grammar and a {@link JSONFr3dListener}. A syntax error is
 *       never skipped: the parsing fails with a {@link ParseException} and no partial result.</li>
 *   <li><b>Text</b> ({@code *_basepair.txt}): every other input. It is read with the grammar
 *       {@code Fr3dTextGrammar} and a {@link Fr3dTextListener}. A syntax error is never skipped: the parsing fails
 *       with a {@link ParseException} and no partial result. A text file must also have a single chain and a single
 *       model (see {@link Fr3dTextListener}): otherwise the parsing fails in the same way.</li>
 * </ul>
 *
 * <p>The format is chosen from the content; both build an {@link ExtendedRNASecondaryStructure} object.
 *
 * <p>The input is read as UTF-8, and an initial byte order mark is ignored. An input that is empty or has only blank
 * characters is rejected, and so is an input with a lexical or syntax error: the parsing fails with a {@link ParseException}
 * whose message is {@code line L:C <description>} and whose error offset is the column {@code C}, and no partial result is
 * built. A line that does not belong to the format, or a character that the grammar does not allow, never gives an
 * empty or reduced structure without a report: the parser does not recover from an error by itself.
 *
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
     * @throws ParseException if the input is empty or has only blank characters, has a lexical or syntax error (JSON or
     *                        text), or a text input has more than one chain or model; the message is
     *                        {@code line L:C <description>} and the error offset is the column {@code C}
     */
    @Override
    public ExtendedRNASecondaryStructure parse(InputStream inputStream) throws IOException, ParseException {
        String text = ParserSupport.readText(inputStream);
        CharStream charStream = CharStreams.fromString(text);
        return isJson(text) ? parseJson(charStream) : parseText(charStream);
    }

    /** The text has a character that is not blank (see {@link ParserSupport#readText(InputStream)}). */
    private static boolean isJson(String text) {
        int i = 0;
        while (Character.isWhitespace(text.charAt(i))) {
            i++;
        }
        return text.charAt(i) == '{' || text.charAt(i) == '[';
    }

    private static ExtendedRNASecondaryStructure parseJson(CharStream charStream) throws ParseException {
        JSONLexer lexer = new JSONLexer(charStream);
        CommonTokenStream tokens = new CommonTokenStream(lexer);
        JSONParser parser = new JSONParser(tokens);
        ParserSupport.FirstSyntaxError errors = ParserSupport.listen(lexer, parser);

        ParseTree tree = parser.json();
        errors.throwIfAny();

        JSONFr3dListener listener = new JSONFr3dListener();
        ParserSupport.walk(listener, tree);

        return listener.getStructure();
    }

    private static ExtendedRNASecondaryStructure parseText(CharStream charStream) throws ParseException {
        Fr3dTextGrammarLexer lexer = new Fr3dTextGrammarLexer(charStream);
        Fr3dTextGrammarParser parser = new Fr3dTextGrammarParser(new CommonTokenStream(lexer));
        ParserSupport.FirstSyntaxError errors = ParserSupport.listen(lexer, parser);

        ParseTree tree = parser.fr3dFile();
        errors.throwIfAny();

        Fr3dTextListener listener = new Fr3dTextListener();
        ParserSupport.walk(listener, tree);
        return listener.getStructure();
    }
}
