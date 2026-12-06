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

import it.unicam.cs.bdslab.rna2dunifier.listeners.RNAview.RNAviewCustomListener;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rnaview.RNAviewGrammarLexer;
import it.unicam.cs.bdslab.rnaview.RNAviewGrammarParser;
import java.io.IOException;
import java.io.InputStream;
import java.text.ParseException;
import org.antlr.v4.runtime.CharStream;
import org.antlr.v4.runtime.CharStreams;
import org.antlr.v4.runtime.CommonTokenStream;
import org.antlr.v4.runtime.tree.ParseTree;

/**
 * Parser implementation for RNAview output files.
 *
 * <p>This parser uses the ANTLR-generated lexer and parser for the RNAview grammar.
 * It reads an input stream, walks the parse tree with a {@link RNAviewCustomListener},
 * and builds an {@link ExtendedRNASecondaryStructure} object.
 *
 * <p>The input is read as UTF-8, and an initial byte order mark is ignored. An input that is empty or has only blank
 * characters is rejected, and so is an input with a lexical or syntax error: the parsing fails with a {@link ParseException}
 * whose message is {@code line L:C <description>} and whose error offset is the column {@code C}, and no partial result is
 * built. A line that does not belong to the format, or a character that the grammar does not allow, never gives an
 * empty or reduced structure without a report: the parser does not recover from an error by itself.
 *
 * @author Francesco Palozzi
 * @author Leonardo Castignani
 * @see RnaStructureParser
 * @see RNAviewCustomListener
 */
public class RnaviewParser implements RnaStructureParser {

    /**
     * Parses an RNAview output file from the given input stream.
     *
     * @param inputStream the input stream containing the RNAview file content
     * @return an {@link ExtendedRNASecondaryStructure} representing the parsed data
     * @throws IOException    if an I/O error occurs while reading the stream
     * @throws ParseException if the input is empty or has only blank characters, or has a lexical or syntax error;
     *                        the message is {@code line L:C <description>} and the error offset is the column {@code C}
     */
    @Override
    public ExtendedRNASecondaryStructure parse(InputStream inputStream) throws IOException, ParseException {
        // Create ANTLR stream
        CharStream charStream = CharStreams.fromString(ParserSupport.readText(inputStream));

        // Lexer and parser from ANTLR
        RNAviewGrammarLexer lexer = new RNAviewGrammarLexer(charStream);
        CommonTokenStream tokens = new CommonTokenStream(lexer);
        RNAviewGrammarParser parser = new RNAviewGrammarParser(tokens);
        ParserSupport.FirstSyntaxError errors = ParserSupport.listen(lexer, parser);

        // Parsing
        ParseTree tree = parser.rnaviewFile();
        errors.throwIfAny();

        // Listener builds the structure
        RNAviewCustomListener listener = new RNAviewCustomListener();
        ParserSupport.walk(listener, tree);

        // Return secondary structure
        return listener.getStructure();
    }
}
