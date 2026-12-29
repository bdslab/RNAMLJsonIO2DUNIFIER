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

import it.unicam.cs.bdslab.rna2dunifier.listeners.RNApolis.RNApolisCustomListener;
import it.unicam.cs.bdslab.rna2dunifier.models.ExtendedRNASecondaryStructure;
import it.unicam.cs.bdslab.rna2dunifier.parser.RnaStructureParser;
import it.unicam.cs.bdslab.rnapolis.RNApolisGrammarLexer;
import it.unicam.cs.bdslab.rnapolis.RNApolisGrammarParser;
import java.io.IOException;
import java.io.InputStream;
import java.text.ParseException;
import java.util.List;
import java.util.stream.Collectors;
import org.antlr.v4.runtime.CharStream;
import org.antlr.v4.runtime.CharStreams;
import org.antlr.v4.runtime.CommonTokenStream;
import org.antlr.v4.runtime.tree.ParseTree;
import org.slf4j.Logger;
import org.slf4j.LoggerFactory;

/**
 * Parser implementation for RNApolis output files.
 *
 * <p>This parser uses the ANTLR-generated lexer and parser for the RNApolis grammar.
 * It reads an input stream, walks the parse tree with a {@link RNApolisCustomListener},
 * and builds a list of {@link ExtendedRNASecondaryStructure} objects (one per strand).
 * The method {@link #parse(InputStream)} returns the first structure in the list. If the file has more than one
 * strand, the others are ignored and one warning is logged, with the number of strands, the name of the one that is
 * read and the names of the ignored ones.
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
 * @see RNApolisCustomListener
 */
public class RnapolisParser implements RnaStructureParser {

    private static final Logger logger = LoggerFactory.getLogger(RnapolisParser.class);

    /**
     * Parses an RNApolis file from the given input stream and returns the first
     * secondary structure (i.e., the first strand section). The other strands, if any, are ignored and named in
     * one warning.
     *
     * @param inputStream the input stream containing the RNApolis file content
     * @return an {@link ExtendedRNASecondaryStructure} representing the first strand
     * @throws IOException    if an I/O error occurs while reading the stream
     * @throws ParseException if the input is empty or has only blank characters, or has a lexical or syntax error;
     *                        the message is {@code line L:C <description>} and the error offset is the column {@code C}
     */
    @Override
    public ExtendedRNASecondaryStructure parse(InputStream inputStream) throws IOException, ParseException {
        // Create ANTLR stream
        CharStream charStream = CharStreams.fromString(ParserSupport.readText(inputStream));

        // Lexer and parser from ANTLR
        RNApolisGrammarLexer lexer = new RNApolisGrammarLexer(charStream);
        CommonTokenStream tokens = new CommonTokenStream(lexer);
        RNApolisGrammarParser parser = new RNApolisGrammarParser(tokens);
        ParserSupport.FirstSyntaxError errors = ParserSupport.listen(lexer, parser);

        // Parsing
        ParseTree tree = parser.rnapolisFile();
        errors.throwIfAny();

        // Listener builds the structure
        RNApolisCustomListener listener = new RNApolisCustomListener();
        ParserSupport.walk(listener, tree);

        // Return secondary structure (first strand)
        List<ExtendedRNASecondaryStructure> strands = listener.getStructures();
        if (strands.size() > 1) {
            logger.warn(
                "The RNApolis file has {} strands. Only the first one is read: {}; ignored: {}",
                strands.size(),
                strandName(strands.getFirst()),
                strands.stream().skip(1).map(RnapolisParser::strandName).collect(Collectors.joining(", "))
            );
        }
        return strands.getFirst();
    }

    private static String strandName(ExtendedRNASecondaryStructure strand) {
        return strand.getHeaderInfo().get("strand_name");
    }
}
