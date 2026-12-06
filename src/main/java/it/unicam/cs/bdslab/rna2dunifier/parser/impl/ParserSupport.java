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

package it.unicam.cs.bdslab.rna2dunifier.parser.impl;

import java.io.IOException;
import java.io.InputStream;
import java.nio.charset.StandardCharsets;
import java.text.ParseException;
import org.antlr.v4.runtime.BaseErrorListener;
import org.antlr.v4.runtime.Lexer;
import org.antlr.v4.runtime.Parser;
import org.antlr.v4.runtime.RecognitionException;
import org.antlr.v4.runtime.Recognizer;
import org.antlr.v4.runtime.misc.ParseCancellationException;
import org.antlr.v4.runtime.tree.ParseTree;
import org.antlr.v4.runtime.tree.ParseTreeListener;
import org.antlr.v4.runtime.tree.ParseTreeWalker;

/**
 * What the seven parsers have in common when they read an input: how the text is read, how a syntax error is
 * reported and how a rejection of a listener comes out.
 *
 * <ul>
 *   <li>{@link #readText(InputStream)}: the input is read as UTF-8 and an initial byte order mark is dropped; an
 *       input that is empty, or has only blank characters, is rejected.</li>
 *   <li>{@link #listen(Lexer, Parser)}: the first lexical or syntax error of ANTLR is recorded, and the default
 *       listeners of ANTLR (which print on the standard error and let ANTLR recover) are removed.</li>
 *   <li>{@link FirstSyntaxError#throwIfAny()}: called when the root rule has been read and before the listener walks
 *       the tree, so that a partial tree never builds a structure.</li>
 *   <li>{@link #walk(ParseTreeListener, ParseTree)}: a listener that rejects the input ends the walk with a
 *       {@link ParseCancellationException} whose cause is a {@link ParseException}, which comes out as that
 *       {@link ParseException}.</li>
 * </ul>
 *
 * Every {@link ParseException} has the message {@code line L:C <description>} and, as error offset, the column
 * {@code C}.
 */
final class ParserSupport {

    /** The longest description kept in a message: the text that ANTLR could not recognise can be the rest of the file. */
    private static final int MAX_DESCRIPTION = 200;

    /** A UTF-8 byte order mark is not part of the content of the input. */
    private static final String BYTE_ORDER_MARK = "\uFEFF";

    private ParserSupport() {
        throw new UnsupportedOperationException("Utility class");
    }

    /**
     * Reads the whole input as UTF-8, without an initial byte order mark.
     *
     * @param inputStream the input
     * @return the text, which has at least one character that is not blank
     * @throws IOException    if an I/O error occurs while reading the stream
     * @throws ParseException {@code line 1:0 ...}, with error offset 0, if the input is empty or has only blank
     *                        characters (also after the byte order mark)
     */
    static String readText(InputStream inputStream) throws IOException, ParseException {
        String text = new String(inputStream.readAllBytes(), StandardCharsets.UTF_8);
        if (text.startsWith(BYTE_ORDER_MARK)) {
            text = text.substring(1);
        }
        if (text.isBlank()) {
            throw new ParseException("line 1:0 the input is empty or has only blank characters", 0);
        }
        return text;
    }

    /**
     * Makes the lexer and the parser record their first error, in place of the default listeners of ANTLR.
     *
     * @param lexer  the lexer
     * @param parser the parser
     * @return the recorder; its {@link FirstSyntaxError#throwIfAny()} reports the error
     */
    static FirstSyntaxError listen(Lexer lexer, Parser parser) {
        FirstSyntaxError errors = new FirstSyntaxError();
        lexer.removeErrorListeners();
        lexer.addErrorListener(errors);
        parser.removeErrorListeners();
        parser.addErrorListener(errors);
        return errors;
    }

    /**
     * Walks the tree with a listener. A rejection of the listener comes out as its {@link ParseException}.
     *
     * @param listener the listener
     * @param tree     the tree
     * @throws ParseException if the listener rejects the input
     */
    static void walk(ParseTreeListener listener, ParseTree tree) throws ParseException {
        try {
            ParseTreeWalker.DEFAULT.walk(listener, tree);
        } catch (ParseCancellationException e) {
            if (e.getCause() instanceof ParseException rejection) {
                throw rejection;
            }
            throw e;
        }
    }

    /** Records the first lexical or syntax error: ANTLR goes on after it, the parser then reports only this one. */
    static final class FirstSyntaxError extends BaseErrorListener {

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
                String description = msg.length() > MAX_DESCRIPTION ? msg.substring(0, MAX_DESCRIPTION) + "..." : msg;
                message = "line " + line + ":" + charPositionInLine + " " + description;
                column = charPositionInLine;
            }
        }

        /**
         * Throws the recorded error, if there is one.
         *
         * @throws ParseException {@code line L:C <description>}, with the column {@code C} as error offset
         */
        void throwIfAny() throws ParseException {
            if (message != null) {
                throw new ParseException(message, column);
            }
        }
    }
}
